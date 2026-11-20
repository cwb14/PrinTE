"""TE births in printe.nest_inserter: horizontally acquired TEs from the original library.

Methods: lambda = birth rate x TE composition surveyed before the simulation (N0) x
generations; the number of births is Poisson(lambda) on its own stream; families follow
the TE_ratio weights and sequences come from the birth library."""

import math
import random
import re
from collections import Counter

from tests.unit.insert_helpers import (
    check_step,
    logged_insertions,
    random_seq,
    run_inserter,
    tiny_world,
    write_bed,
    write_fasta,
)

BORN = re.compile(r"^Number of born TEs to insert: (\d+) \(lambda ([0-9.e+-]+)", re.M)


def setup(d, seed=1):
    genome, rows, lib = tiny_world(seed)
    fa = write_fasta(d / "g.fa", genome)
    bed = write_bed(d / "g.bed", rows)
    write_fasta(d / "lib.fa", lib)
    (d / "r.tsv").write_text("DNA\tHelitron\t0.5\t0.5\tcopypaste\nLTR\tCopia\t0.5\t0.5\tcopypaste\n"
                             "MITE\tDTA\t0\t0\tcutpaste\n")
    return fa, bed, lib


def births(d, fa, bed, seed, *extra, rate="1e-12"):
    return run_inserter(d, "--genome", fa, "--TE", "lib.fa", "--bed", bed, "--output", "o",
                        "--seed", seed, "--rate", rate, "--generations", 10,
                        "--TE_ratio", "r.tsv", *extra)


def test_births_are_poisson_with_the_logged_lambda(tmp_path):
    # lambda = 0.004 x 10 TEs x 10 generations = 0.4: a rounded count would be 0 every step
    fa, bed, _ = setup(tmp_path)
    (tmp_path / "burnin.stat").write_text(
        "The burn-in genome is 6000bp in length with 6 genes (20.00%) and 10 TEs (4.00%).\n")
    got = []
    for seed in range(1, 41):
        p = births(tmp_path, fa, bed, seed, "-b", "0.004", "-bf", "burnin.stat")
        m = BORN.search(p.stdout)
        assert m, p.stdout[-1500:]
        assert math.isclose(float(m.group(2)), 0.4)
        n = int(m.group(1))
        got.append(n)
        heads = [e["header"] for evs in logged_insertions(p.stdout).values() for e in evs]
        assert len(heads) == n
    assert 6 <= sum(got) <= 30, got          # Poisson(16) over 40 steps
    assert max(got) >= 1


def test_birth_count_n0_and_the_birth_library(tmp_path):
    # the evolved library lost every Helitron; births still copy them from --birth_lib
    fa, bed, lib = setup(tmp_path)
    write_fasta(tmp_path / "lib.fa", {k: v for k, v in lib.items() if "Helitron" not in k})
    write_fasta(tmp_path / "clean.fa", {k: v for k, v in lib.items()
                                        if "Helitron" in k or k.startswith("MitZ")})
    p = births(tmp_path, fa, bed, 3, "-b", "0.05", "--birth_count", 40,
               "--birth_lib", "clean.fa")
    m = BORN.search(p.stdout)
    assert m and math.isclose(float(m.group(2)), 0.05 * 40 * 10)
    heads = Counter(e["header"] for evs in logged_insertions(p.stdout).values() for e in evs)
    assert sum(heads.values()) == int(m.group(1)) > 5
    # Copia has no member in clean.fa and MITE/DTA has weight 0: only Helitrons are born
    assert set(heads) <= {"HelA#DNA/Helitron", "HelB#DNA/Helitron"}, heads
    bad, _ = check_step(fa, bed, tmp_path / "o.fasta", tmp_path / "o.bed", tmp_path / "lib.fa", p.stdout,
                        birth_lib=tmp_path / "clean.fa")
    assert bad == []


def test_birth_families_follow_the_ratio_weights(tmp_path):
    fa, bed, lib = setup(tmp_path)
    (tmp_path / "r.tsv").write_text("DNA\tHelitron\t0.8\t0.8\tcopypaste\nLTR\tCopia\t0.2\t0.2\tcopypaste\n")
    heads = Counter()
    for seed in (1, 2, 3):
        p = births(tmp_path, fa, bed, seed, "-b", "0.2", "--birth_count", 50, "--birth_lib", "lib.fa")
        heads.update(e["header"].split("#")[1] for evs in logged_insertions(p.stdout).values() for e in evs)
    n = sum(heads.values())
    assert n > 200
    sd = math.sqrt(n * 0.8 * 0.2)
    assert abs(heads["DNA/Helitron"] - 0.8 * n) < 4 * sd, heads


def test_births_are_for_rate_mode_only(tmp_path):
    fa, bed, _ = setup(tmp_path)
    p = run_inserter(tmp_path, "--genome", fa, "--TE", "lib.fa", "--bed", bed, "--output", "o",
                     "--seed", 1, "--fix_in", "1e-12", "--TE_ratio", "r.tsv", "-b", "1",
                     "--birth_count", 100, "--birth_lib", "lib.fa")
    assert "Number of born TEs" not in p.stdout
    assert not logged_insertions(p.stdout)


def test_a_birth_file_still_works_and_says_what_it_counts(tmp_path):
    fa, bed, _ = setup(tmp_path)
    (tmp_path / "burnin.stat").write_text(
        "The burn-in genome is 6000bp in length with 6 genes (20.00%) and 25 TEs (4.00%).\n")
    p = births(tmp_path, fa, bed, 1, "-b", "0.01", "-bf", "burnin.stat")
    m = BORN.search(p.stdout)
    assert m and math.isclose(float(m.group(2)), 0.01 * 25 * 10)
    assert re.search(r"25 TEs.*burnin\.stat", p.stdout + p.stderr)
    assert "--birth_count" in p.stdout + p.stderr


def test_births_without_a_birth_library_copy_from_the_te_library(tmp_path):
    fa, bed, _ = setup(tmp_path)
    p = births(tmp_path, fa, bed, 2, "-b", "0.05", "--birth_count", 40)
    m = BORN.search(p.stdout)
    assert m and int(m.group(1)) > 0
    assert "--birth_lib" in p.stdout + p.stderr


def test_birth_count_must_be_a_whole_number(tmp_path):
    fa, bed, _ = setup(tmp_path)
    for bad in ("-3", "2.5", "many"):
        p = run_inserter(tmp_path, "--genome", fa, "--TE", "lib.fa", "--bed", bed, "--output", "o",
                         "--birth_count", bad, check=False)
        assert p.returncode != 0 and "birth_count" in p.stderr


def test_births_use_their_own_stream(tmp_path):
    # switching births on leaves the count, families and donors of the regular insertions as
    # they were (their positions change, since births share the chromosomes)
    fa, bed, _ = setup(tmp_path)
    rnd = random.Random(0)
    write_fasta(tmp_path / "born.fa", {"Zz1#DNA/Helitron": random_seq(70, rnd)})
    a = births(tmp_path, fa, bed, 9, rate="0.5")
    b = births(tmp_path, fa, bed, 9, "-b", "0.05", "--birth_count", 30, "--birth_lib", "born.fa", rate="0.5")
    la = [e for evs in logged_insertions(a.stdout).values() for e in evs]
    lb = [e for evs in logged_insertions(b.stdout).values() for e in evs if not e["header"].startswith("Zz1")]
    assert len(la) > 10
    assert Counter(e["header"] for e in la) == Counter(e["header"] for e in lb)
