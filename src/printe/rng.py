"""Random streams for every PrinTE simulator step.

One step seed (an integer from PrinTE.sh) feeds many independent streams, one per
purpose and, where draws happen per chromosome, per chromosome name:

    stream_seed(step_seed, purpose, key) = mix64(step_seed ^ fnv1a64(purpose + "\\x1f" + key))

fnv1a64 is 64-bit FNV-1a over the UTF-8 bytes; mix64 is the SplitMix64 finalizer (a
bijection on 64-bit integers). ltr_mutator.cpp implements the same three functions
(its -selftest prints the golden values tested in tests/unit/test_rng.py), so a stream
named here is the same stream in C++.

Simulator code never draws from the global ``random`` or ``numpy.random`` state; it
asks for a stream here and passes it to the functions that draw.
"""

import random

_MASK64 = (1 << 64) - 1

# Purpose names. Per-chromosome streams pass the chromosome name as the key.
INSERT_COUNT = "insert.count"
INSERT_FAMILY = "insert.family"
INSERT_BIRTHS = "insert.births"
INSERT_DEBT = "insert.debt"
INSERT_ASSIGN = "insert.assign"
INSERT_PLACE = "insert.place"              # key: chromosome
EXCISE_GENE_WEIGHTS = "excise.gene_weights"
EXCISE_COUNT = "excise.count"
EXCISE_SELECT = "excise.select"
EXCISE_SOLO = "excise.solo"                # key: chromosome
LIBRARY_KDE = "library.kde"
BURNIN_INSERT = "burnin.insert"            # key: chromosome; step seed = master seed
MUTATE = "mutate"                          # C++ only; key: chromosome
PARTIAL = "partial"                        # C++ only; key: chromosome

# np_rng mixes this into the stream seed (64-bit golden ratio, as in SplitMix64)
NP_SALT = 0x9E3779B97F4A7C15


def fnv1a64(data: bytes) -> int:
    """64-bit FNV-1a hash of ``data``."""
    h = 0xCBF29CE484222325
    for byte in data:
        h ^= byte
        h = (h * 0x100000001B3) & _MASK64
    return h


def mix64(z: int) -> int:
    """SplitMix64 finalizer: a bijection on 64-bit integers (mix64(0) == 0)."""
    z &= _MASK64
    z = ((z ^ (z >> 30)) * 0xBF58476D1CE4E5B9) & _MASK64
    z = ((z ^ (z >> 27)) * 0x94D049BB133111EB) & _MASK64
    return z ^ (z >> 31)


def stream_seed(step_seed: int, purpose: str, key: str = "") -> int:
    """64-bit seed of the stream named (purpose, key) within one step."""
    return mix64((step_seed & _MASK64) ^ fnv1a64((purpose + "\x1f" + key).encode("utf-8")))


def py_rng(step_seed: int, purpose: str, key: str = "") -> random.Random:
    """A ``random.Random`` for one stream."""
    return random.Random(stream_seed(step_seed, purpose, key))


def np_rng(step_seed: int, purpose: str, key: str = ""):
    """A ``numpy.random.RandomState`` for one stream.

    Its seed is the stream seed mixed with NP_SALT, mix64(stream_seed ^ NP_SALT), given as
    both 32-bit halves: py_rng seeds the same generator (MT19937) from the stream seed's two
    halves, so without the salt the two streams of one (purpose, key) would draw the same
    numbers. RandomState (not default_rng) because its streams are frozen across numpy
    releases.
    """
    import numpy as np

    s = mix64(stream_seed(step_seed, purpose, key) ^ NP_SALT)
    return np.random.RandomState([s & 0xFFFFFFFF, s >> 32])


if __name__ == "__main__":
    # Golden table, the same rows ltr_mutator -selftest prints.
    for data in (b"", b"a", b"foobar"):
        print(f"fnv1a64\t{data.decode()}\t{fnv1a64(data)}")
    for z in (0, 1, 11400714819323198485, _MASK64):
        print(f"mix64\t{z}\t{mix64(z)}")
    for step, purpose, key in ((1, MUTATE, "chr1"), (1, PARTIAL, "chr1"),
                               (42, MUTATE, "chr11"), (42, MUTATE, "chr20"),
                               (42, MUTATE, "Chr01"), (42, MUTATE, "Chr10"),
                               (_MASK64, MUTATE, "")):
        print(f"stream_seed\t{step}\t{purpose}\t{key}\t{stream_seed(step, purpose, key)}")
