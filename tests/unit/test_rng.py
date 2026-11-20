"""Seeds and random streams (printe.rng): golden values shared with ltr_mutator -selftest."""

import random
import re
from pathlib import Path

import numpy as np
import pytest

from printe import rng

SRC = Path(__file__).resolve().parents[2] / "src" / "printe"

# first draws of np_rng(1, "mutate", "chr1"); RandomState streams are frozen across releases
NP_FIRST_DRAW = 0.12407582416460716
NP_POISSON = [2, 3, 3, 2]

# The mutator's -selftest prints the same table; the two must agree bit for bit.
GOLDEN_FNV = [
    (b"", 14695981039346656037),
    (b"a", 12638187200555641996),
    (b"foobar", 9625390261332436968),
]
GOLDEN_MIX = [
    (0, 0),
    (1, 6238072747940578789),
    (11400714819323198485, 16294208416658607535),
    (18446744073709551615, 13029008266876403067),
]
GOLDEN_STREAM = [
    (1, "mutate", "chr1", 557736910509830284),
    (1, "partial", "chr1", 15938382885386610752),
    (42, "mutate", "chr11", 13917817599895656917),
    (42, "mutate", "chr20", 9908319313357642770),
    (42, "mutate", "Chr01", 3812590186981532343),
    (42, "mutate", "Chr10", 10965892063992521675),
    (18446744073709551615, "mutate", "", 16434542958581066715),
]


@pytest.mark.parametrize("data,expected", GOLDEN_FNV)
def test_fnv1a64_golden(data, expected):
    assert rng.fnv1a64(data) == expected


@pytest.mark.parametrize("z,expected", GOLDEN_MIX)
def test_mix64_golden(z, expected):
    assert rng.mix64(z) == expected


@pytest.mark.parametrize("step,purpose,key,expected", GOLDEN_STREAM)
def test_stream_seed_golden(step, purpose, key, expected):
    assert rng.stream_seed(step, purpose, key) == expected


def test_mix64_is_a_bijection_on_a_sample():
    r = random.Random(3)
    zs = list({r.getrandbits(64) for _ in range(20000)} | {0, 1, 2**64 - 1})
    out = {rng.mix64(z) for z in zs}
    assert len(out) == len(zs)
    assert all(0 <= v < 2**64 for v in out)


def test_stream_seed_separates_purpose_from_key():
    # the 0x1f separator keeps ("ab", "c") and ("a", "bc") apart
    assert rng.stream_seed(7, "ab", "c") != rng.stream_seed(7, "a", "bc")
    assert rng.stream_seed(7, "excise.solo", "") != rng.stream_seed(7, "excise.solo", "chr1")


def test_purpose_constants():
    assert rng.INSERT_COUNT == "insert.count"
    assert rng.INSERT_FAMILY == "insert.family"
    assert rng.INSERT_BIRTHS == "insert.births"
    assert rng.INSERT_DEBT == "insert.debt"
    assert rng.INSERT_ASSIGN == "insert.assign"
    assert rng.INSERT_PLACE == "insert.place"
    assert rng.EXCISE_GENE_WEIGHTS == "excise.gene_weights"
    assert rng.EXCISE_COUNT == "excise.count"
    assert rng.EXCISE_SELECT == "excise.select"
    assert rng.EXCISE_SOLO == "excise.solo"
    assert rng.LIBRARY_KDE == "library.kde"
    assert rng.BURNIN_INSERT == "burnin.insert"
    assert rng.MUTATE == "mutate"
    assert rng.PARTIAL == "partial"


def test_py_rng_is_seeded_by_the_stream_seed():
    a = rng.py_rng(5, rng.EXCISE_SELECT)
    b = random.Random(rng.stream_seed(5, rng.EXCISE_SELECT))
    assert [a.random() for _ in range(5)] == [b.random() for _ in range(5)]
    assert rng.py_rng(5, rng.EXCISE_SOLO, "chr1").random() != rng.py_rng(5, rng.EXCISE_SOLO, "chr2").random()


def test_np_rng_is_a_randomstate_seeded_with_the_salted_stream_seed():
    s = rng.mix64(rng.stream_seed(9, rng.LIBRARY_KDE) ^ rng.NP_SALT)
    r = rng.np_rng(9, rng.LIBRARY_KDE)
    assert isinstance(r, np.random.RandomState)
    ref = np.random.RandomState([s & 0xFFFFFFFF, s >> 32])
    assert np.array_equal(r.randint(0, 1000, 10), ref.randint(0, 1000, 10))


@pytest.mark.parametrize("purpose,key", [(rng.EXCISE_COUNT, ""), (rng.LIBRARY_KDE, ""),
                                         (rng.EXCISE_SOLO, "chr1"), (rng.INSERT_PLACE, "chr2")])
def test_py_rng_and_np_rng_of_one_stream_are_different_generators(purpose, key):
    # both seed MT19937 from a 64-bit key; np_rng salts its key so the two never share draws
    for step in (1, 42, 2**31 - 1):
        a = np.array([x.random() for x in [rng.py_rng(step, purpose, key)] for _ in range(4000)])
        b = rng.np_rng(step, purpose, key).random_sample(4000)
        assert not np.isin(a[:20], b).any()
        assert abs(np.corrcoef(a, b)[0, 1]) < 0.1


def test_np_rng_stream_is_frozen():
    # RandomState streams do not change across numpy versions; pin the first draws.
    r = rng.np_rng(1, "mutate", "chr1")
    assert r.random_sample() == NP_FIRST_DRAW
    assert rng.np_rng(1, "mutate", "chr1").poisson(3.5, 4).tolist() == NP_POISSON


def _step_seeds(base, k):
    r = random.Random(base)
    seen, out = set(), []
    while len(out) < k:
        v = r.randrange(1, 2**31 - 1)
        if v not in seen:
            seen.add(v)
            out.append(v)
    return out


@pytest.mark.parametrize("a,b", [("chr11", "chr20"), ("chr12", "chr21"), ("Chr01", "Chr10")])
def test_letter_sum_twins_get_distinct_streams_for_every_step(a, b):
    seeds = _step_seeds(42, 100_000)
    for purpose in (rng.INSERT_PLACE, rng.EXCISE_SOLO):
        got = {rng.stream_seed(s, purpose, c) for s in seeds for c in (a, b)}
        assert len(got) == 2 * len(seeds)


SIMULATOR_MODULES = [
    "rng.py", "te_classify.py", "TE_exciser.py", "extract_intact_TEs.py",
    "extract_intact_LTR.py", "estimate_genome_size.py", "nest_inserter.py",
    "shared_ltr_inserter.py", "synthetic_genome.py", "cutpaste_common.py",
]


@pytest.mark.parametrize("name", SIMULATOR_MODULES)
def test_no_global_random_state(name):
    text = (SRC / name).read_text()
    code = "\n".join(line.split("#", 1)[0] for line in text.splitlines())
    assert not re.search(r"\brandom\.seed\(", code), name
    assert not re.search(r"\bnp\.random\.(?!RandomState\b)", code), name
    assert not re.search(r"(?<![\w.])random\.(random|randint|choice|choices|uniform|shuffle|"
                         r"sample|gauss|lognormvariate|randrange)\(", code), name
