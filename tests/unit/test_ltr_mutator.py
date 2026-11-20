"""ltr_mutator: per-sequence random streams, mutation timing modes and reports.

Each test runs the binary built from this checkout's source on tiny synthetic genomes.
PrinTE BED rows are 0-based half-open, so row [start, end) covers seq[start:end]; column 7
is the element ID e<G>.<K> (G = generation of the step that inserted it, K = its insertion
order on the chromosome in that step; burn-in elements have G = 0).
"""

import fcntl
import math
import os
import random
import re
import shutil
import subprocess
from pathlib import Path

import pytest

from tests.conftest import usable_cpus

REPO = Path(__file__).resolve().parents[2]
MASK = (1 << 64) - 1


@pytest.fixture(scope="session")
def mutator():
    """The binary built from this checkout (make rebuilds it when the source is newer)."""
    if shutil.which("make") is None:
        pytest.skip("needs make and a C++17 compiler with OpenMP")
    bindir = REPO / "bin"
    bindir.mkdir(exist_ok=True)
    with open(bindir / ".ltr_mutator.lock", "w") as lock:  # parallel workers build in turn
        fcntl.flock(lock, fcntl.LOCK_EX)
        p = subprocess.run(["make", "-C", str(REPO), "ltr-mutator", f"PREFIX={REPO}"],
                           capture_output=True, text=True)
    assert p.returncode == 0, p.stdout + p.stderr
    return str(bindir / "ltr_mutator")


# ---------------------------------------------------------------- helpers

def rnd(rng, n):
    return "".join(rng.choices("ACGT", k=n))


def write_fa(path, recs, width=60):
    with open(path, "w") as f:
        for h, s in recs:
            f.write(f">{h}\n")
            for i in range(0, len(s), width):
                f.write(s[i:i + width] + "\n")


def read_fa(path):
    recs, h, buf = [], None, []
    for line in open(path):
        line = line.rstrip("\n")
        if line.startswith(">"):
            if h is not None:
                recs.append((h, "".join(buf)))
            h, buf = line[1:], []
        else:
            buf.append(line)
    if h is not None:
        recs.append((h, "".join(buf)))
    return recs


def write_bed(path, rows):
    with open(path, "w") as f:
        for r in rows:
            f.write("\t".join(map(str, r)) + "\n")


def run(mut, fa, prefix, *, rate, G, mode, seed, threads=1, bed=None, new_gen=None, omp=None,
        check=True):
    cmd = [mut, "-fasta", str(fa), "-rate", str(rate), "-generations", str(G),
           "-mode", str(mode), "-threads", str(threads), "-seed", str(seed),
           "-out_prefix", str(prefix)]
    if bed is not None:
        cmd += ["-bed", str(bed)]
    if new_gen is not None:
        cmd += ["-new_gen", str(new_gen)]
    env = dict(os.environ)
    env["OMP_NUM_THREADS"] = str(omp if omp is not None else threads)
    p = subprocess.run(cmd, capture_output=True, text=True, env=env)
    if check:
        assert p.returncode == 0, p.stdout + p.stderr
    return p


def diff_positions(a, b):
    assert len(a) == len(b)
    return {i for i, (x, y) in enumerate(zip(a, b)) if x != y}


def report_fields(path):
    out = {}
    for line in Path(path).read_text().splitlines():
        if ":" in line and not line.startswith("#"):
            k, v = line.split(":", 1)
            out[k.strip()] = v.strip()
    return out


def newte_table(path):
    """Rows of the per-TE table in a mode-4 report: (chrom, TE, generations, pieces, bases, mutations)."""
    lines = Path(path).read_text().splitlines()
    head = lines.index("#chrom\tTE\tpartial_generations\tpieces\tbases\tmutations")
    rows = []
    for line in lines[head + 1:]:
        c, te, g, pieces, bases, muts = line.split("\t")
        rows.append((c, int(te), int(g), int(pieces), int(bases), int(muts)))
    return rows


# Python mirror of printe.rng: stream_seed = mix64(step_seed ^ fnv1a64(purpose + "\x1f" + key))
def fnv1a64(b):
    h = 0xCBF29CE484222325
    for x in b:
        h ^= x
        h = (h * 0x100000001B3) & MASK
    return h


def mix64(z):
    z &= MASK
    z = ((z ^ (z >> 30)) * 0xBF58476D1CE4E5B9) & MASK
    z = ((z ^ (z >> 27)) * 0x94D049BB133111EB) & MASK
    return z ^ (z >> 31)


def stream_seed(step_seed, purpose, key=""):
    return mix64(step_seed ^ fnv1a64((purpose + "\x1f" + key).encode()))


# ---------------------------------------------------------------- streams and threads

def toy_genome(path, order=(0, 1, 2)):
    rng = random.Random(1)
    recs = [("chr1", rnd(rng, 50_000)), ("chr2 second chromosome", rnd(rng, 30_000)),
            ("chr3", rnd(rng, 10_000))]
    write_fa(path, [recs[i] for i in order])
    return recs


def test_same_seed_gives_the_same_genome_at_any_thread_count(mutator, tmp_path):
    recs = toy_genome(tmp_path / "toy.fa")
    outs = {}
    for threads, omp in ((1, 1), (2, 2), (3, 3), (3, 1)):
        d = tmp_path / f"t{threads}_omp{omp}"
        d.mkdir()
        p = run(mutator, tmp_path / "toy.fa", d / "gen100_mut", rate=1e-4, G=100, mode=0,
                seed=7, threads=threads, omp=omp)
        outs[(threads, omp)] = ((d / "gen100_mut.fa").read_bytes(),
                                (d / "gen100_mut.txt").read_bytes(), p.stdout)
    first = outs[(1, 1)]
    for key, out in outs.items():
        assert out[:2] == first[:2], f"-threads {key[0]} OMP_NUM_THREADS={key[1]} differs"
    # -threads is used as given: OMP_NUM_THREADS=1 does not lower it, the CPUs here may
    used = min(3, usable_cpus())
    assert f"Threads: {used}\n" in outs[(3, 3)][2] and f"Threads: {used}\n" in outs[(3, 1)][2]
    # it did mutate: ~1e-2 per bp
    mutated = read_fa(tmp_path / "t1_omp1" / "gen100_mut.fa")
    n = sum(len(diff_positions(a[1], b[1])) for a, b in zip(recs, mutated))
    assert 0.8 * 900 < n < 1.2 * 900


def test_threads_are_capped_at_the_cpus_this_process_may_use(mutator, tmp_path):
    toy_genome(tmp_path / "toy.fa")
    cpus = usable_cpus()
    p = run(mutator, tmp_path / "toy.fa", tmp_path / "gen1_mut", rate=1e-4, G=1, mode=0,
            seed=7, threads=cpus + 1, omp=cpus + 1)
    assert f"Threads: {cpus}\n" in p.stdout
    assert f"Requested {cpus + 1} threads, but only {cpus} available. Using {cpus}." in p.stderr


def test_input_order_changes_only_the_record_order(mutator, tmp_path):
    toy_genome(tmp_path / "abc.fa")
    toy_genome(tmp_path / "cab.fa", order=(2, 0, 1))
    abc, cab = read_fa(tmp_path / "abc.fa"), read_fa(tmp_path / "cab.fa")
    run(mutator, tmp_path / "abc.fa", tmp_path / "out_abc", rate=1e-4, G=100, mode=0, seed=7,
        threads=2)
    run(mutator, tmp_path / "cab.fa", tmp_path / "out_cab", rate=1e-4, G=100, mode=0, seed=7,
        threads=2)
    out_abc, out_cab = read_fa(tmp_path / "out_abc.fa"), read_fa(tmp_path / "out_cab.fa")
    assert [h for h, _ in out_cab] == [h for h, _ in cab]
    assert dict(out_abc) == dict(out_cab)
    assert dict(out_abc) != dict(abc)


def test_streams_differ_across_names_and_step_seeds(mutator, tmp_path):
    # Identical sequences under names whose letters sum alike (chr11/chr20, Chr01/Chr10),
    # mutated under two step seeds: no two (seed, name) pairs may share mutation positions.
    seq = rnd(random.Random(5), 20_000)
    names = ["chr11", "chr20", "Chr01", "Chr10"]
    write_fa(tmp_path / "twins.fa", [(n, seq) for n in names])
    hits = {}
    for seed in (42, 49):
        run(mutator, tmp_path / "twins.fa", tmp_path / f"s{seed}", rate=1e-4, G=100, mode=0,
            seed=seed, threads=2)
        for name, s in read_fa(tmp_path / f"s{seed}.fa"):
            hits[(seed, name)] = diff_positions(seq, s)
    keys = sorted(hits)
    for i, a in enumerate(keys):
        assert len(hits[a]) > 100
        for b in keys[i + 1:]:
            shared = len(hits[a] & hits[b]) / len(hits[a] | hits[b])
            assert shared < 0.05, f"{a} and {b} share {shared:.0%} of their mutated positions"


def test_seed_is_a_64_bit_unsigned_integer(mutator, tmp_path):
    write_fa(tmp_path / "g.fa", [("chr1", rnd(random.Random(2), 5_000))])
    run(mutator, tmp_path / "g.fa", tmp_path / "big", rate=1e-4, G=100, mode=0, seed=MASK)
    for bad in ("-1", "1.5", str(MASK + 1), "12abc"):
        p = run(mutator, tmp_path / "g.fa", tmp_path / "bad", rate=1e-4, G=100, mode=0,
                seed=bad, check=False)
        assert p.returncode == 1, (bad, p.stdout, p.stderr)
        assert "-seed" in p.stderr and "terminate" not in p.stderr, (bad, p.stderr)


def test_duplicate_sequence_names_are_refused(mutator, tmp_path):
    rng = random.Random(3)
    write_fa(tmp_path / "dup.fa", [("chr1 copy a", rnd(rng, 1000)), ("chr1 copy b", rnd(rng, 1000))])
    p = run(mutator, tmp_path / "dup.fa", tmp_path / "dup", rate=1e-4, G=100, mode=0, seed=1,
            check=False)
    assert p.returncode == 1 and "chr1" in p.stderr and "unique" in p.stderr, p.stderr


# ---------------------------------------------------------------- -version and -selftest

def test_version_prints_api_3(mutator):
    p = subprocess.run([mutator, "-version"], capture_output=True, text=True)
    assert p.returncode == 0 and p.stdout == "ltr_mutator api 3\n", p.stdout + p.stderr


def selftest_rows(mutator):
    p = subprocess.run([mutator, "-selftest"], capture_output=True, text=True)
    assert p.returncode == 0, p.stdout + p.stderr
    return [line.split("\t") for line in p.stdout.splitlines()]


def test_selftest_matches_the_stream_seed_formula(mutator):
    rows = selftest_rows(mutator)
    kinds = {r[0] for r in rows}
    assert kinds == {"fnv1a64", "mix64", "stream_seed"}, kinds
    for r in rows:
        if r[0] == "fnv1a64":
            assert int(r[2]) == fnv1a64(r[1].encode()), r
        elif r[0] == "mix64":
            assert int(r[2]) == mix64(int(r[1])), r
        else:
            assert int(r[4]) == stream_seed(int(r[1]), r[2], r[3]), r
    # published FNV-1a 64 vectors, and the SplitMix64 finalizer applied to its golden gamma
    fnv = {r[1]: int(r[2]) for r in rows if r[0] == "fnv1a64"}
    assert fnv[""] == 0xCBF29CE484222325 and fnv["a"] == 0xAF63DC4C8601EC8C
    assert fnv["foobar"] == 0x85944171F73967E8
    mix = {int(r[1]): int(r[2]) for r in rows if r[0] == "mix64"}
    assert mix[0] == 0 and mix[0x9E3779B97F4A7C15] == 0xE220A8397B1DCDAF
    covered = {(r[2], r[3]) for r in rows if r[0] == "stream_seed"}
    for purpose in ("mutate", "partial"):
        for key in ("chr11", "chr20", "Chr01", "Chr10"):
            assert (purpose, key) in covered


def test_selftest_matches_printe_rng(mutator):
    rng = pytest.importorskip("printe.rng")
    for r in selftest_rows(mutator):
        if r[0] == "fnv1a64":
            assert int(r[2]) == rng.fnv1a64(r[1].encode()), r
        elif r[0] == "mix64":
            assert int(r[2]) == rng.mix64(int(r[1])), r
        else:
            assert int(r[4]) == rng.stream_seed(int(r[1]), r[2], r[3]), r


def test_bare_call_prints_usage_that_the_driver_probe_accepts(mutator):
    # PrinTE.sh rebuilds the binary when its no-argument output looks like a loader error.
    p = subprocess.run([mutator], capture_output=True, text=True, stdin=subprocess.DEVNULL)
    assert p.returncode == 1 and "Usage" in p.stderr
    probe = r"not found|cannot execute|exec format|no such file|illegal instruction|GLIBC|version.*required"
    assert not re.search(probe, p.stdout + p.stderr, re.IGNORECASE), p.stderr


# ---------------------------------------------------------------- modes 2 and 3

def gene_te_genome(tmp_path):
    """chr1: 20 genes then 20 TEs (5 kb each after a 1-kb spacer), every row with its eid."""
    rng = random.Random(4)
    rows, pos, seq = [], 0, []
    names = ([f"gene{i}" for i in range(17)] +
             [f"gene{i};CUT_BY:Os1#DNA/hAT" for i in range(17, 20)] +
             [f"eugene_AC200048_{i}#LTR/Gypsy~LTRlen:300" for i in range(20)])
    for k, name in enumerate(names):
        seq.append(rnd(rng, 1000))  # unannotated spacer
        pos += 1000
        seq.append(rnd(rng, 5000))
        rows.append(("chr1", pos, pos + 5000, name, "NA", "+", f"e0.{k}"))
        pos += 5000
    genome = "".join(seq)
    write_fa(tmp_path / "g.fa", [("chr1", genome)])
    write_bed(tmp_path / "g.bed", rows)
    return genome, rows


def is_gene_name(name):
    return "#" not in name.split(";")[0]


def mutations_in(hit, rows, sel):
    return sum(1 for p in hit for r in rows if sel(r[3]) and r[1] <= p < r[2])


def test_mode2_gives_genes_the_full_step_and_tes_a_decay_sample(mutator, tmp_path):
    genome, rows = gene_te_genome(tmp_path)
    run(mutator, tmp_path / "g.fa", tmp_path / "m2", rate=1e-5, G=1000, mode=2, seed=3,
        bed=tmp_path / "g.bed")
    hit = diff_positions(genome, read_fa(tmp_path / "m2.fa")[0][1])
    full = 1e-5 * 1000 * 20 * 5000  # 1000 expected at the full step
    genes = mutations_in(hit, rows, is_gene_name)
    tes = mutations_in(hit, rows, lambda n: not is_gene_name(n))
    assert 0.85 * full < genes < 1.15 * full, genes
    assert tes < 0.75 * full, tes


def test_mode3_takes_an_eid_for_no_new_te_flag(mutator, tmp_path):
    genome, rows = gene_te_genome(tmp_path)
    run(mutator, tmp_path / "g.fa", tmp_path / "m3", rate=1e-5, G=1000, mode=3, seed=3,
        bed=tmp_path / "g.bed")
    hit = diff_positions(genome, read_fa(tmp_path / "m3.fa")[0][1])
    full = 1e-5 * 1000 * 20 * 5000
    for sel in (is_gene_name, lambda n: not is_gene_name(n)):
        assert 0.85 * full < mutations_in(hit, rows, sel) < 1.15 * full


def test_mode3_flags_a_row_only_when_column_7_is_new_te(mutator, tmp_path):
    genome, rows = gene_te_genome(tmp_path)
    tes = [r for r in rows if not is_gene_name(r[3])]
    flagged, other = tes[:10], tes[10:]
    out = []
    for r in rows:
        if r in flagged:
            out.append((*r[:6], "new_TE"))
        elif r in other:
            out.append((*r[:7], "new_TE"))          # new_TE in column 8 is no flag
        else:
            out.append(r)
    write_bed(tmp_path / "g.bed", out)
    run(mutator, tmp_path / "g.fa", tmp_path / "m3", rate=1e-5, G=1000, mode=3, seed=3,
        bed=tmp_path / "g.bed")
    hit = diff_positions(genome, read_fa(tmp_path / "m3.fa")[0][1])

    def mutations(subset):
        return sum(1 for p in hit for r in subset if r[1] <= p < r[2])
    full = 1e-5 * 1000 * 10 * 5000       # 500 expected for ten rows at the full step
    assert mutations(flagged) < 0.9 * full, mutations(flagged)       # decay-sampled: about half
    assert 0.85 * full < mutations(other) < 1.15 * full, mutations(other)


# ---------------------------------------------------------------- mode 4 (new TEs only)

def split_te_genome(tmp_path, n_te=10, piece=10_000):
    """An eid BED as the inserter leaves it at the end of step 100. chr1: n_te burn-in TEs
    O (e0.<k>), each hit in step 100 by a new TE N (e100.<2k>) that a later insertion of the
    same step, M (e100.<2k+1>), split into two pieces. chr2: a burn-in gene, an element from
    step 50 and one new TE. Returns (genome dict, BED rows)."""
    rng = random.Random(6)
    parts, rows, pos = [], [], 0

    def add(n, row=None):
        nonlocal pos
        parts.append(rnd(rng, n))
        if row is not None:
            rows.append(("chr1", pos, pos + n, *row))
        pos += n
    for k in range(n_te):
        old = (f"O{k}#DNA/hAT", "AAT", "-", f"e0.{k}")
        new = (f"N{k}#LTR/Copia~LTRlen:400", "ACGTA", "+", f"e100.{2 * k}")
        add(2000)
        add(1000, old)
        add(piece, new)
        add(3000, (f"M{k}#DNA/hAT", "AT", "-", f"e100.{2 * k + 1}"))
        add(piece, new)
        add(1000, old)
    add(2000)
    chr1 = "".join(parts)
    chr2 = rnd(random.Random(7), 30_000)
    rows += [("chr2", 1000, 6000, "gene1", "NA", "+", "e0.0"),
             ("chr2", 7000, 9000, "P0#LTR/Gypsy~LTRlen:300", "TTTTT", "+", "e50.0"),
             ("chr2", 10_000, 20_000, "Q0#LTR/Gypsy~LTRlen:300", "TTTTT", "+", "e100.0")]
    return {"chr1": chr1, "chr2": chr2}, rows


def test_mode4_mutates_only_the_rows_inserted_in_the_step(mutator, tmp_path):
    genome, rows = split_te_genome(tmp_path)
    write_fa(tmp_path / "g.fa", genome.items())
    write_bed(tmp_path / "g.bed", rows)
    run(mutator, tmp_path / "g.fa", tmp_path / "gen100_newte", rate=2e-5, G=1000, mode=4,
        seed=9, bed=tmp_path / "g.bed", new_gen=100)
    out = dict(read_fa(tmp_path / "gen100_newte.fa"))
    new = {c: [(r[1], r[2]) for r in rows if r[0] == c and r[6].startswith("e100.")]
           for c in genome}
    n_hit = 0
    for c, seq in genome.items():
        for p in diff_positions(seq, out[c]):
            assert any(s <= p < e for s, e in new[c]), f"{c}:{p} is not in a TE of step 100"
            n_hit += 1
    assert n_hit > 100


def test_mode4_pieces_of_one_te_share_its_partial_and_older_tes_get_more(mutator, tmp_path):
    genome, rows = split_te_genome(tmp_path)
    write_fa(tmp_path / "g.fa", genome.items())
    write_bed(tmp_path / "g.bed", rows)
    mu, G = 2e-5, 1000
    run(mutator, tmp_path / "g.fa", tmp_path / "gen100_newte", rate=mu, G=G, mode=4, seed=9,
        bed=tmp_path / "g.bed", new_gen=100)
    out = dict(read_fa(tmp_path / "gen100_newte.fa"))
    table = newte_table(tmp_path / "gen100_newte.txt")
    chr1 = [t for t in table if t[0] == "chr1"]
    assert [t[1] for t in chr1] == list(range(20))
    assert all(t[3:5] == ((2, 20_000) if t[1] % 2 == 0 else (1, 3000)) for t in chr1)
    gs = [t[2] for t in chr1]
    assert gs == sorted(gs, reverse=True) and all(0 <= g <= G for g in gs)
    assert [(t[1], t[3], t[4]) for t in table if t[0] == "chr2"] == [(0, 1, 10_000)]
    hit = diff_positions(genome["chr1"], out["chr1"])
    for k in range(0, 20, 2):  # the split TEs N
        a, b = [sum(1 for p in hit if r[1] <= p < r[2]) for r in rows
                if r[0] == "chr1" and r[6] == f"e100.{k}"]
        expected = gs[k] * mu * 10_000
        for n in (a, b):  # each piece mutates at its TE's partial, not a draw of its own
            assert abs(n - expected) <= 4 * math.sqrt(expected) + 3, (k, gs[k], a, b)
    fields = report_fields(tmp_path / "gen100_newte.txt")
    assert int(fields["New TEs"]) == 21 and int(fields["New TE pieces"]) == 31
    assert int(fields["Total mutations"]) == sum(t[5] for t in table)


def test_mode4_bare_new_te_flag_makes_each_row_its_own_te(mutator, tmp_path):
    # A BED from an earlier PrinTE flags the TEs of its last step with a bare new_TE.
    rng = random.Random(8)
    seq = rnd(rng, 30_000)
    rows = [("chr1", 1000, 5000, "A#LTR/Copia", "ACGTA", "+", "new_TE"),
            ("chr1", 8000, 9000, "gene1", "NA", "+"),
            ("chr1", 10_000, 14_000, "B#LTR/Copia", "ACGTA", "+", "new_TE"),
            ("chr1", 20_000, 24_000, "C#DNA/hAT", "AT", "-", "new_TE")]
    # the BED names the sequence by its header's first word
    write_fa(tmp_path / "g.fa", [("chr1 assembled 2024", seq)])
    write_bed(tmp_path / "g.bed", rows)
    run(mutator, tmp_path / "g.fa", tmp_path / "legacy", rate=1e-4, G=1000, mode=4, seed=2,
        bed=tmp_path / "g.bed", new_gen=300)
    table = newte_table(tmp_path / "legacy.txt")
    assert [(t[1], t[3], t[4]) for t in table] == [(0, 1, 4000), (1, 1, 4000), (2, 1, 4000)]
    (header, out), = read_fa(tmp_path / "legacy.fa")
    assert header == "chr1 assembled 2024"
    hit = diff_positions(seq, out)
    assert hit and all(any(r[1] <= p < r[2] for r in rows if len(r) > 6) for p in hit)


def test_mode4_numbers_bare_new_te_rows_after_the_largest_k(mutator, tmp_path):
    write_fa(tmp_path / "g.fa", [("chr1", rnd(random.Random(8), 30_000))])
    write_bed(tmp_path / "g.bed", [
        ("chr1", 1000, 5000, "A#LTR/Copia", "ACGTA", "+", "new_TE"),
        ("chr1", 6000, 8000, "N#LTR/Copia", "ACGTA", "+", "e100.1"),
        ("chr1", 10_000, 14_000, "B#LTR/Copia", "ACGTA", "+", "new_TE"),
        ("chr1", 15_000, 17_000, "M#LTR/Copia", "ACGTA", "+", "e100.0"),
        ("chr1", 18_000, 19_000, "M#LTR/Copia", "ACGTA", "+", "e100.0")])
    run(mutator, tmp_path / "g.fa", tmp_path / "mixed", rate=1e-4, G=1000, mode=4, seed=2,
        bed=tmp_path / "g.bed", new_gen=100)
    table = newte_table(tmp_path / "mixed.txt")
    assert [(t[1], t[3], t[4]) for t in table] == [(0, 2, 3000), (1, 1, 2000), (2, 1, 4000),
                                                   (3, 1, 4000)]
    assert table[0][2] >= table[1][2]


def test_mode4_leaves_rows_without_an_eid_of_the_step_alone(mutator, tmp_path):
    seq = rnd(random.Random(1), 20_000)
    write_fa(tmp_path / "g.fa", [("chr1", seq)])
    others = ["e50.0", "e1000.0", "e100.03", "e0100.1", "E100.1", "e100", "e100.1.2",
              "new_TE:0", "eid"]
    rows = [("chr1", 100 + 2000 * i, 1100 + 2000 * i, f"T{i}#LTR/Copia", "ACGTA", "+", c)
            for i, c in enumerate(others)]
    rows.append(("chr1", 19_000, 20_000, "N#LTR/Copia", "ACGTA", "+", "e100.0"))
    write_bed(tmp_path / "g.bed", rows)
    run(mutator, tmp_path / "g.fa", tmp_path / "only", rate=1e-3, G=1000, mode=4, seed=1,
        bed=tmp_path / "g.bed", new_gen=100)
    hit = diff_positions(seq, read_fa(tmp_path / "only.fa")[0][1])
    assert hit and all(19_000 <= p < 20_000 for p in hit)
    assert [(t[1], t[3]) for t in newte_table(tmp_path / "only.txt")] == [(0, 1)]


def test_mode4_needs_the_step_generation(mutator, tmp_path):
    write_fa(tmp_path / "g.fa", [("chr1", rnd(random.Random(1), 5000))])
    write_bed(tmp_path / "g.bed", [("chr1", 100, 900, "A#LTR/Copia", "ACGTA", "+", "e100.0")])
    for new_gen in (None, "-1", "1e2", "x"):
        p = run(mutator, tmp_path / "g.fa", tmp_path / "bad", rate=1e-4, G=100, mode=4, seed=1,
                bed=tmp_path / "g.bed", new_gen=new_gen, check=False)
        assert p.returncode == 1 and "-new_gen" in p.stderr, (new_gen, p.stderr)


def test_mode4_report_is_separate_from_the_step_report(mutator, tmp_path):
    (tmp_path / "gen100_mut.txt").write_text("Mutations / site:    0.001\n")
    write_fa(tmp_path / "g.fa", [("chr1", rnd(random.Random(1), 5000))])
    write_bed(tmp_path / "g.bed", [("chr1", 100, 900, "A#LTR/Copia", "ACGTA", "+", "e200.0")])
    run(mutator, tmp_path / "g.fa", tmp_path / "gen200_newte", rate=1e-4, G=100, mode=4, seed=1,
        bed=tmp_path / "g.bed", new_gen=200)
    text = (tmp_path / "gen200_newte.txt").read_text()
    assert "Accumulated" not in text and "Mutations / site:" not in text
    assert (tmp_path / "gen100_mut.txt").read_text() == "Mutations / site:    0.001\n"
    assert not (tmp_path / "gen200_mut.txt").exists()


def test_new_te_cohorts_carry_their_partial_plus_every_later_step(mutator, tmp_path):
    """Planted multi-step series run as the driver will: per step, mode 0 on the whole
    genome, then insert new TEs (eid e<g>.<k>, g = the step's generation, k = insertion
    order on the chromosome), then mode 4 -new_gen g. The cohort inserted at step j of N
    should carry mu * (G * (N - j) + G / 2) substitutions per site; the last is above 0."""
    steps, G, mu, per_chrom, te_len = 4, 100, 2e-4, 50, 1000
    rng = random.Random(11)
    genome = {"chr1": rnd(rng, 40_000), "chr2": rnd(rng, 40_000)}
    tes = {c: [] for c in genome}  # [start, end, cohort, inserted sequence, eid]
    fa = tmp_path / "cur.fa"
    for step in range(1, steps + 1):
        seed = 1000 + step
        write_fa(fa, genome.items())
        run(mutator, fa, tmp_path / f"gen{step * G}_mut", rate=mu, G=G, mode=0, seed=seed, threads=2)
        genome = dict(read_fa(tmp_path / f"gen{step * G}_mut.fa"))
        bed = []
        for c in genome:
            for k in range(per_chrom):
                while True:  # an insertion point outside every TE
                    p = rng.randrange(len(genome[c]) + 1)
                    if not any(t[0] < p < t[1] for t in tes[c]):
                        break
                te = rnd(rng, te_len)
                genome[c] = genome[c][:p] + te + genome[c][p:]
                for t in tes[c]:
                    if t[0] >= p:
                        t[0] += te_len
                        t[1] += te_len
                tes[c].append([p, p + te_len, step, te, f"e{step * G}.{k}"])
            for t in sorted(tes[c], key=lambda t: t[0]):
                bed.append([c, t[0], t[1], f"T{t[2]}#LTR/Copia", "ACGTA", "+", t[4]])
        write_fa(fa, genome.items())
        write_bed(tmp_path / "nest.bed", bed)
        run(mutator, fa, tmp_path / f"gen{step * G}_newte", rate=mu, G=G, mode=4, seed=seed,
            threads=2, bed=tmp_path / "nest.bed", new_gen=step * G)
        genome = dict(read_fa(tmp_path / f"gen{step * G}_newte.fa"))
    for j in range(1, steps + 1):
        subs = sites = 0
        for c in genome:
            for t in tes[c]:
                if t[2] == j:
                    subs += len(diff_positions(t[3], genome[c][t[0]:t[1]]))
                    sites += te_len
        expected = mu * (G * (steps - j) + G / 2)
        observed = subs / sites
        assert observed > 0
        assert abs(observed - expected) <= 0.25 * expected, (j, observed, expected)


# ---------------------------------------------------------------- step reports

def test_accumulated_distance_sums_only_earlier_generations(mutator, tmp_path):
    (tmp_path / "gen100_mut.txt").write_text("Mutions / site:    0.001\n")       # older spelling
    (tmp_path / "gen150_mut.txt").write_text("Mutations / site:    0.002\n")
    (tmp_path / "gen300_mut.txt").write_text("Mutions / site:    0.5\n")          # a stale later step
    (tmp_path / "gen200_newte.txt").write_text("Mutations / site:    0.25\n")     # another report
    write_fa(tmp_path / "g.fa", [("chr1", rnd(random.Random(1), 5000))])
    run(mutator, tmp_path / "g.fa", tmp_path / "gen200_mut", rate=0, G=100, mode=0, seed=1)
    fields = report_fields(tmp_path / "gen200_mut.txt")
    assert float(fields["Accumulated Mutations / site"]) == pytest.approx(0.003)


def test_step_report_spells_mutations(mutator, tmp_path):
    write_fa(tmp_path / "g.fa", [("chr1", rnd(random.Random(1), 5000))])
    run(mutator, tmp_path / "g.fa", tmp_path / "gen100_mut", rate=1e-4, G=100, mode=0, seed=1)
    text = (tmp_path / "gen100_mut.txt").read_text()
    assert "Mutions" not in text
    fields = report_fields(tmp_path / "gen100_mut.txt")
    assert int(fields["Genome size"]) == 5000
    assert float(fields["Mutations / site"]) == pytest.approx(int(fields["Total mutations"]) / 5000)
    assert float(fields["Accumulated Mutations / site"]) == pytest.approx(
        float(fields["Mutations / site"]))


# ---------------------------------------------------------------- input and output checks

def test_mode4_refuses_new_te_numbers_with_a_gap(mutator, tmp_path):
    # Numbered from 1 (K = 1, 1, 2): no TE 0, so the largest draw would go unused.
    write_fa(tmp_path / "g.fa", [("chr1", rnd(random.Random(1), 20_000))])
    rows = [("chr1", 1000, 3000, "A#LTR/Copia", "ACGTA", "+", "e100.1"),
            ("chr1", 3500, 5000, "X#DNA/hAT;NESTED_IN:A", "AT", "-", "e0.0"),
            ("chr1", 5000, 7000, "A#LTR/Copia", "ACGTA", "+", "e100.1"),
            ("chr1", 9000, 11000, "B#LTR/Copia", "ACGTA", "+", "e100.2"),
            ("chr1", 12000, 13000, "C#LTR/Copia", "ACGTA", "+", "e50.7")]
    write_bed(tmp_path / "g.bed", rows)
    p = run(mutator, tmp_path / "g.fa", tmp_path / "gap", rate=1e-4, G=100, mode=4, seed=1,
            bed=tmp_path / "g.bed", new_gen=100, check=False)
    assert p.returncode == 1, p.stdout + p.stderr
    assert "g.bed:4:" in p.stderr and "e100.0" in p.stderr, p.stderr
    # numbered from 0 (B inserted first, then A, which a later insertion split): accepted;
    # the eids of other steps (e0.0, e50.7) do not count
    renumber = {"e100.2": "e100.0"}
    write_bed(tmp_path / "g.bed", [r[:6] + (renumber.get(r[6], r[6]),) for r in rows])
    run(mutator, tmp_path / "g.fa", tmp_path / "ok", rate=1e-4, G=100, mode=4, seed=1,
        bed=tmp_path / "g.bed", new_gen=100)
    assert [(t[1], t[3]) for t in newte_table(tmp_path / "ok.txt")] == [(0, 1), (1, 2)]


@pytest.mark.skipif(not os.path.exists("/dev/full"), reason="needs /dev/full")
@pytest.mark.parametrize("full", ["out.fa", "out.txt"])
def test_a_full_disk_is_an_error(mutator, tmp_path, full):
    write_fa(tmp_path / "g.fa", [("chr1", rnd(random.Random(1), 50_000))])
    (tmp_path / full).symlink_to("/dev/full")  # every write fails with ENOSPC
    p = run(mutator, tmp_path / "g.fa", tmp_path / "out", rate=1e-4, G=100, mode=0, seed=1,
            check=False)
    assert p.returncode == 1, p.stdout + p.stderr
    assert full in p.stderr, p.stderr


def test_an_output_in_a_missing_directory_is_an_error(mutator, tmp_path):
    write_fa(tmp_path / "g.fa", [("chr1", rnd(random.Random(1), 5000))])
    p = run(mutator, tmp_path / "g.fa", tmp_path / "no_such_dir" / "out", rate=1e-4, G=100,
            mode=0, seed=1, check=False)
    assert p.returncode == 1 and "no_such_dir" in p.stderr, p.stdout + p.stderr


def test_a_malformed_bed_row_is_refused_with_its_line(mutator, tmp_path):
    write_fa(tmp_path / "g.fa", [("chr1", rnd(random.Random(1), 5000))])
    for row in ("chr1\t900\t100\tA#LTR/Copia\tACGTA\t+",     # start after end
                "chr1 100 900 A#LTR/Copia ACGTA +",         # not tab-separated
                "chr1\t100\t900\tA#LTR/Copia\tACGTA",       # five columns
                "chr1\tx\t900\tA#LTR/Copia\tACGTA\t+"):     # coordinate not an integer
        (tmp_path / "g.bed").write_text("# comment\nchr1\t10\t20\tgene1\tNA\t+\n" + row + "\n")
        p = run(mutator, tmp_path / "g.fa", tmp_path / "bad", rate=1e-4, G=100, mode=3, seed=1,
                bed=tmp_path / "g.bed", check=False)
        assert p.returncode == 1 and "g.bed:3:" in p.stderr, (row, p.stderr)


def test_bed_rows_off_the_genome_are_reported_and_ignored_or_clipped(mutator, tmp_path):
    seq = rnd(random.Random(2), 5000)
    write_fa(tmp_path / "g.fa", [("chr1", seq)])
    write_bed(tmp_path / "g.bed", [("chr1", 100, 900, "A#LTR/Copia", "ACGTA", "+", "e100.0"),
                                   ("chr1", 4000, 6000, "B#LTR/Copia", "ACGTA", "+", "e100.1"),
                                   ("chrX", 100, 900, "C#LTR/Copia", "ACGTA", "+", "e100.0")])
    p = run(mutator, tmp_path / "g.fa", tmp_path / "off", rate=1e-3, G=1000, mode=4, seed=1,
            bed=tmp_path / "g.bed", new_gen=100)
    assert "1 BED rows name sequences that are not in" in p.stderr, p.stderr
    assert "1 BED rows end past their sequence" in p.stderr, p.stderr
    assert [(t[0], t[1], t[4]) for t in newte_table(tmp_path / "off.txt")] == [
        ("chr1", 0, 800), ("chr1", 1, 1000)]
    assert len(read_fa(tmp_path / "off.fa")[0][1]) == 5000


@pytest.mark.parametrize("mode", [2, 4])
def test_rows_that_start_past_the_end_are_ignored_not_called_clipped(mutator, tmp_path, mode):
    """A row that overhangs the sequence end is clipped to it; a row that starts at or past
    the end has nothing left and is ignored. The warnings count the two separately."""
    seq = rnd(random.Random(2), 5000)
    write_fa(tmp_path / "g.fa", [("chr1", seq)])
    write_bed(tmp_path / "g.bed", [("chr1", 100, 900, "A#LTR/Copia", "ACGTA", "+", "e100.0"),
                                   ("chr1", 4000, 6000, "B#LTR/Copia", "ACGTA", "+", "e100.1"),
                                   ("chr1", 5000, 5100, "C#LTR/Copia", "ACGTA", "+", "e100.2"),
                                   ("chr1", 6000, 7000, "D#LTR/Copia", "ACGTA", "+", "e100.3")])
    p = run(mutator, tmp_path / "g.fa", tmp_path / "off", rate=1e-3, G=1000, mode=mode, seed=1,
            bed=tmp_path / "g.bed", new_gen=100 if mode == 4 else None)
    assert "Warning: 1 BED rows end past their sequence; they are clipped to it" in p.stderr, p.stderr
    assert ("Warning: 2 BED rows start at or past the end of their sequence; they are ignored"
            in p.stderr), p.stderr
    assert len(read_fa(tmp_path / "off.fa")[0][1]) == 5000


def test_mode4_gives_the_same_genome_at_any_thread_count(mutator, tmp_path):
    genome, rows = split_te_genome(tmp_path)
    genome["chr3"] = rnd(random.Random(3), 8000)
    rows.append(("chr3", 2000, 6000, "M3#LTR/Gypsy~LTRlen:300", "TTTTT", "+", "e100.0"))
    write_fa(tmp_path / "g.fa", genome.items())
    write_bed(tmp_path / "g.bed", rows)
    outs = []
    for threads in (1, 3):
        d = tmp_path / f"t{threads}"
        d.mkdir()
        run(mutator, tmp_path / "g.fa", d / "gen100_newte", rate=2e-5, G=1000, mode=4, seed=9,
            threads=threads, bed=tmp_path / "g.bed", new_gen=100)
        outs.append(((d / "gen100_newte.fa").read_bytes(), (d / "gen100_newte.txt").read_bytes()))
    assert outs[0] == outs[1]


def test_recurrent_hits_are_counted_and_n_and_case_are_kept(mutator, tmp_path):
    # One-base sequences at 10 substitutions per site: each A/C/G/T site is hit, so the
    # unique sites are exactly 5 and every further hit is recurrent; N/n never mutate.
    recs = [("sA", "A"), ("sC", "C"), ("sG", "G"), ("sT", "T"), ("sa", "a"), ("sN", "N"),
            ("sn", "n")]
    write_fa(tmp_path / "one_in.fa", recs)
    p = run(mutator, tmp_path / "one_in.fa", tmp_path / "one", rate=0.1, G=100, mode=0, seed=3)
    f = report_fields(tmp_path / "one.txt")
    total = int(f["Total mutations"])
    assert total > 20 and int(f["Recurrent mutations"]) == total - 5
    assert float(f["Non-recurrent Mutations / site"]) == pytest.approx(5 / 7)
    assert "Unique sites hit:      5\n" in p.stdout and f"Ts + Tv = {total} " in p.stdout
    out = dict(read_fa(tmp_path / "one.fa"))
    assert out["sN"] == "N" and out["sn"] == "n" and out["sa"] in "acgt"
    assert all(out[n] in "ACGT" for n in ("sA", "sC", "sG", "sT"))
    # a long mixed sequence: N stays N, every base keeps its case
    mixed = "".join(random.Random(12).choices("ACGTacgtNN", k=20_000))
    write_fa(tmp_path / "mixed_in.fa", [("chr1", mixed)])
    run(mutator, tmp_path / "mixed_in.fa", tmp_path / "mixed", rate=1e-3, G=100, mode=0, seed=3)
    out = read_fa(tmp_path / "mixed.fa")[0][1]
    hit = diff_positions(mixed, out)
    assert len(hit) > 1000
    assert all(mixed[i] not in "Nn" and mixed[i].isupper() == out[i].isupper() for i in hit)


def test_crlf_fasta_is_read_without_carriage_returns(mutator, tmp_path):
    seq = rnd(random.Random(9), 1000)
    lines = [">chr1 assembled 2024"] + [seq[i:i + 60] for i in range(0, len(seq), 60)]
    (tmp_path / "crlf.fa").write_bytes(("\r\n".join(lines) + "\r\n").encode())
    run(mutator, tmp_path / "crlf.fa", tmp_path / "out", rate=0, G=100, mode=0, seed=1)
    data = (tmp_path / "out.fa").read_bytes()
    assert b"\r" not in data
    assert read_fa(tmp_path / "out.fa") == [("chr1 assembled 2024", seq)]
    assert int(report_fields(tmp_path / "out.txt")["Genome size"]) == 1000
