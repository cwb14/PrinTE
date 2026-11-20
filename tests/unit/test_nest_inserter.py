"""printe.nest_inserter: one insertion step (counts, families, placement, names, element IDs,
streams)."""

import math
import random
import re
from collections import Counter
from pathlib import Path

import pytest

from printe import te_classify as tc
from tests.unit.insert_helpers import (
    check_step,
    fasta_names,
    logged_insertions,
    random_seq,
    read_fasta,
    read_rows,
    revcomp,
    run_inserter,
    tiny_world,
    true_pieces,
    with_eids,
    write_bed,
    write_fasta,
)

SRC = Path(__file__).resolve().parents[2] / "src"
C = tc.Category
COPIA = "CopX#LTR/Copia~LTRlen:30"


def world(d, seed=1, **kw):
    genome, rows, lib = tiny_world(seed, **kw)
    return (write_fasta(d / "g.fa", genome), write_bed(d / "g.bed", rows),
            write_fasta(d / "lib.fa", lib), genome, rows, lib)


def ratios(d, text="DNA\tHelitron\t0.3\t0.3\tcopypaste\nLTR\tCopia\t0.3\t0.3\tcopypaste\n"
                   "LTR\tGypsy\t0.2\t0.2\tcopypaste\nMITE\tDTA\t0.2\t0.2\tcutpaste\n"):
    p = d / "r.tsv"
    p.write_text(text)
    return p


def fixed(d, fa, bed, lib, out="o", seed=7, fix="2e-3", extra=(), gen=1):
    return run_inserter(d, "--genome", fa, "--TE", lib, "--bed", bed, "--output", out,
                        "--seed", seed, "--fix_in", fix, "--generations", 1,
                        "--TE_ratio", ratios(d), "--generation", gen, *extra)


# --------------------------------------------------------------------------------------
# Bookkeeping: the BED describes the FASTA after every step
# --------------------------------------------------------------------------------------

def test_a_step_keeps_the_bed_describing_the_fasta(tmp_path):
    # three steps, each reading the 7-column BED the step before wrote
    fa, bed, lib, *_ = world(tmp_path)
    for step in range(3):
        gen = 100 * (step + 1)
        p = fixed(tmp_path, fa, bed, lib, out=f"s{step}", seed=11 + step, fix="3e-3", gen=gen)
        bad, origin = check_step(fa, bed, tmp_path / f"s{step}.fasta", tmp_path / f"s{step}.bed",
                                 lib, p.stdout, generation=gen)
        assert bad == [], bad[:10]
        assert sum(len(v) for v in logged_insertions(p.stdout).values()) > 5
        fa, bed = tmp_path / f"s{step}.fasta", tmp_path / f"s{step}.bed"


def test_new_tes_get_the_step_generation_and_their_insertion_order(tmp_path):
    # e<g>.<k>: k numbers the insertions of each chromosome from 0 with no gap, and the pieces
    # of a new TE that a later insertion splits share its ID; every row has exactly 7 columns
    fa, bed, lib, *_ = world(tmp_path, length=2500)
    p = fixed(tmp_path, fa, bed, lib, fix="2e-2", gen=7)
    rows = read_rows(tmp_path / "o.bed")
    assert all(r["eid"] and not r["extra"] for r in rows)
    log = logged_insertions(p.stdout)
    split_new = 0
    for c, evs in log.items():
        ks = [int(r["eid"].split(".")[1]) for r in rows if r["chrom"] == c and r["eid"].startswith("e7.")]
        assert set(ks) == set(range(len(evs))), (c, sorted(set(ks)), len(evs))
        split_new += sum(1 for n in Counter(ks).values() if n > 1)
    assert split_new > 0, "no new TE was split later in the step; raise the rate"
    bad, _ = check_step(fa, bed, tmp_path / "o.fasta", tmp_path / "o.bed", lib, p.stdout, generation=7)
    assert bad == [], bad[:5]


def test_input_element_ids_are_kept_and_split_hosts_share_them(tmp_path):
    fa, bed, lib, genome, rows, _ = world(tmp_path, length=2500)
    fixed(tmp_path, fa, bed, lib, fix="2e-2", gen=3)
    before = {(r[0], r[6]): r[3] for r in rows}        # element IDs are unique per chromosome
    after = [r for r in read_rows(tmp_path / "o.bed") if not r["eid"].startswith("e3.")]
    assert {(r["chrom"], r["eid"]) for r in after} == set(before)
    for r in after:
        assert r["name"].split(";")[0] == before[(r["chrom"], r["eid"])].split(";")[0]
    assert max(Counter((r["chrom"], r["eid"]) for r in after).values()) > 1, "no host was split"


@pytest.mark.parametrize("value", [None, "abc", "-1", "1.5", "", "0"])
def test_generation_is_required_and_must_be_a_whole_number(tmp_path, value):
    from tests.unit.insert_helpers import run_module

    fa, bed, lib, *_ = world(tmp_path)
    args = ["--genome", fa, "--TE", lib, "--bed", bed, "--output", "o", "--seed", 1,
            "--fix_in", "1e-3", "--TE_ratio", ratios(tmp_path)]
    if value is not None:
        args += ["--generation", value]
    p = run_module("printe.nest_inserter", tmp_path, *args, check=False)
    assert p.returncode != 0
    lines = [ln for ln in p.stderr.splitlines() if ln.strip()]
    assert len(lines) == 1 and "--generation" in lines[0], p.stderr
    assert not (tmp_path / "o.bed").exists()


def test_generation_0_is_reserved_for_the_starting_genome(tmp_path):
    # the input holds no element of generation 0, yet --generation 0 is refused
    fa, bed, lib, genome, rows, _ = world(tmp_path)
    write_bed(bed, [r[:6] + (r[6].replace("e0.", "e5."),) for r in rows])
    args = ("--genome", fa, "--TE", lib, "--bed", bed, "--output", "o", "--seed", 1,
            "--fix_in", "1e-3", "--TE_ratio", ratios(tmp_path))
    p = run_inserter(tmp_path, *args, "--generation", 0, check=False)
    lines = [ln for ln in p.stderr.splitlines() if ln.strip()]
    assert p.returncode != 0 and len(lines) == 1 and ">= 1" in lines[0], p.stderr
    run_inserter(tmp_path, *args, "--generation", 1)


def test_options_are_never_abbreviated(tmp_path):
    # --generation (element IDs) and --generations (the step's length) are never confused, and
    # no prefix of any option is taken for it
    fa, bed, lib, *_ = world(tmp_path)
    base = ("--genome", fa, "--TE", lib, "--bed", bed, "--output", "o", "--seed", 1,
            "--TE_ratio", ratios(tmp_path))
    for args in (("--fix_in", "1e-3", "--gen", 5), ("--fix_in", "1e-3", "--generation", 5, "--generat", 3),
                 ("--rate", "1", "--generation", 5, "--euch_het_bi", 2, "--euch_het_buffer", 100)):
        p = run_inserter(tmp_path, *base, *args, check=False)
        assert p.returncode != 0 and "unrecognized arguments" in p.stderr, (args, p.stderr[-300:])
    p = run_inserter(tmp_path, *base, "--rate", "1", "--generations", 3, "--generation", 7)
    assert "Generations: 3" in p.stdout
    new = [r["eid"] for r in read_rows(tmp_path / "o.bed") if not r["eid"].startswith("e0.")]
    assert new and all(e.startswith("e7.") for e in new)


def test_bare_new_te_flags_are_counted_in_one_warning(tmp_path):
    fa, bed, lib, genome, rows, _ = world(tmp_path)
    write_bed(bed, [r[:6] + (("new_TE",) if k % 3 == 0 else ()) for k, r in enumerate(rows)])
    flags = sum(1 for k in range(len(rows)) if k % 3 == 0)
    p = fixed(tmp_path, fa, bed, lib, fix="3e-3", gen=2)
    warn = [ln for ln in p.stderr.splitlines() if "new_TE" in ln]
    assert len(warn) == 1 and f" {flags} " in warn[0] and "warning" in warn[0].lower(), p.stderr
    assert all(r["eid"] and not r["extra"] for r in read_rows(tmp_path / "o.bed"))


def test_an_input_that_already_holds_the_step_generation_is_refused(tmp_path):
    fa, bed, lib, genome, rows, _ = world(tmp_path)
    rows = [r[:6] + ("e5.0",) if k == 2 else r for k, r in enumerate(rows)]
    write_bed(bed, rows)
    p = run_inserter(tmp_path, "--genome", fa, "--TE", lib, "--bed", bed, "--output", "o",
                     "--seed", 1, "--fix_in", "1e-3", "--TE_ratio", ratios(tmp_path),
                     "--generation", 5, check=False)
    assert p.returncode != 0
    lines = [ln for ln in p.stderr.splitlines() if ln.strip()]
    assert len(lines) == 1 and "e5.0" in lines[0], p.stderr
    assert not (tmp_path / "o.bed").exists()
    run_inserter(tmp_path, "--genome", fa, "--TE", lib, "--bed", bed, "--output", "o",
                 "--seed", 1, "--fix_in", "1e-3", "--TE_ratio", ratios(tmp_path), "--generation", 6)


@pytest.mark.parametrize("legacy", ["six columns", "bare new_TE"])
def test_a_legacy_bed_gets_element_ids_and_the_step_completes(tmp_path, legacy):
    from tests.unit.insert_helpers import run_module

    fa, bed, lib, genome, rows, _ = world(tmp_path)
    rows = [r[:6] + (("new_TE",) if legacy == "bare new_TE" and k % 2 else ()) for k, r in enumerate(rows)]
    write_bed(bed, rows)
    p = fixed(tmp_path, fa, bed, lib, fix="3e-3", gen=2)
    assert "BED without element IDs: element IDs assigned from names." in p.stdout
    run_module("printe.te_classify", tmp_path, "assign-ids", "--bed", bed, "--out", "conv.bed")
    bad, _ = check_step(fa, tmp_path / "conv.bed", tmp_path / "o.fasta", tmp_path / "o.bed", lib,
                        p.stdout, generation=2)
    assert bad == [], bad[:5]
    assert all(r["eid"] and not r["extra"] for r in read_rows(tmp_path / "o.bed"))


# --------------------------------------------------------------------------------------
# Random streams
# --------------------------------------------------------------------------------------

def test_chromosomes_whose_letters_sum_alike_get_their_own_insertions(tmp_path):
    rnd = random.Random(3)
    seq = random_seq(20000, rnd)
    fa = write_fasta(tmp_path / "g.fa", {"chr11": seq, "chr20": seq})
    bed = write_bed(tmp_path / "g.bed", [(c, 100, 300, "gene1" if c == "chr11" else "gene2", "NA", "+")
                                         for c in ("chr11", "chr20")])
    ltr = random_seq(30, rnd)
    lib = write_fasta(tmp_path / "lib.fa", {COPIA: ltr + random_seq(60, rnd) + ltr})
    (tmp_path / "r.tsv").write_text("LTR\tCopia\t1\t1\n")
    run = run_inserter(tmp_path, "--genome", fa, "--TE", lib, "--bed", bed, "--output", "o",
                       "--seed", 5, "--fix_in", "1e-3", "--TE_ratio", tmp_path / "r.tsv")
    log = logged_insertions(run.stdout)
    a = [e["pos"] for e in log["chr11"]]
    b = [e["pos"] for e in log["chr20"]]
    n = min(len(a), len(b))
    assert n >= 5
    assert a[:n] != b[:n]


def _shuffled_world(d):
    rnd = random.Random(8)
    genome = {c: random_seq(2500 + 300 * i, rnd) for i, c in enumerate(["chr2", "chr10", "chr1", "scaf_9"])}
    rows = []
    for c in genome:
        rows += [(c, 200, 450, f"gene_{c}", "NA", "+"),
                 (c, 900, 1030, COPIA, "ACGTA", "-"),
                 (c, 1500, 1620, "HelA#DNA/Helitron", "NA", "+")]
    _, _, lib = tiny_world(8)
    return genome, rows, lib


def test_same_output_for_any_m_hash_seed_and_fasta_order(tmp_path):
    genome, rows, lib = _shuffled_world(tmp_path)
    ratios(tmp_path)
    write_fasta(tmp_path / "lib.fa", lib)
    write_bed(tmp_path / "g.bed", rows)
    order = list(genome)
    outs = []
    for k, (m, hs, rev) in enumerate([(1, "0", False), (2, "1", False), (3, "0", True), (1, "1", True)]):
        names = order[::-1] if rev else order
        fa = write_fasta(tmp_path / f"g{k}.fa", [(c, genome[c]) for c in names])
        p = run_inserter(tmp_path, "--genome", fa, "--TE", "lib.fa", "--bed", "g.bed",
                         "--output", f"o{k}", "--seed", 99, "--rate", "0.5", "--generations", 10,
                         "--TE_ratio", "r.tsv", "--euch_het_buffer", 200, "--euch_het_bias", 3,
                         "-m", m, env={"PYTHONHASHSEED": hs})
        assert fasta_names(tmp_path / f"o{k}.fasta") == names
        stdout = re.sub(r"g\d\.fa|o\d\.(fasta|bed)", "X", p.stdout).replace(f"up to {m} processes", "")
        outs.append((read_fasta(tmp_path / f"o{k}.fasta"), (tmp_path / f"o{k}.bed").read_text(), stdout))
    assert sum(len(v) for v in logged_insertions(outs[0][2]).values()) > 10
    for o in outs[1:]:
        assert o[0] == outs[0][0]
        assert o[1] == outs[0][1]
        assert o[2] == outs[0][2]


def test_no_global_random_state_in_the_insertion_modules():
    for name in ("nest_inserter.py", "shared_ltr_inserter.py", "synthetic_genome.py", "cutpaste_common.py"):
        code = "\n".join(line.split("#", 1)[0] for line in (SRC / "printe" / name).read_text().splitlines())
        assert not re.search(r"\brandom\.seed\(", code), name
        assert not re.search(r"\bnp\.random\.(?!RandomState\b)", code), name
        assert not re.search(r"(?<![\w.])random\.(random|randint|choice|choices|uniform|shuffle|"
                             r"sample|gauss|randrange)\(", code), name
        assert not re.search(r"ord\(c\) for c in", code), name


# --------------------------------------------------------------------------------------
# Classifier: gene test and intact count
# --------------------------------------------------------------------------------------

def test_a_te_whose_name_contains_gene_is_a_te(tmp_path):
    rnd = random.Random(4)
    fa = write_fasta(tmp_path / "g.fa", {"chr1": random_seq(5000, rnd)})
    eugene = "eugene_AC200048_6717#LTR/Gypsy~LTRlen:40"
    bed = write_bed(tmp_path / "g.bed", [("chr1", 1000, 1500, eugene, "ACGTA", "+")])
    _, _, lib = tiny_world(4)
    write_fasta(tmp_path / "lib.fa", lib)
    p = run_inserter(tmp_path, "--genome", fa, "--TE", "lib.fa", "--bed", bed, "--output", "o",
                     "--seed", 3, "--rate", "1", "--generations", 3, "--TE_ratio", ratios(tmp_path))
    assert "Total number of intact TEs from BED: 1" in p.stdout
    assert "LTR/Gypsy: 1" in p.stdout


def _helitron_rows():
    # complete Helitrons (TSD NA) nested in same-named hosts, as nest_inserter names them
    hel, host = "HelA#DNA/Helitron", COPIA
    rows = []
    for at, tsd in ((100, "ACGTA"), (400, "TTGCA"), (700, "GGATC")):
        rows += [("chr1", at, at + 50, f"{host};CUT_BY:{hel}", tsd, "+"),
                 ("chr1", at + 50, at + 90, f"{hel};NESTED_IN:{host}", "NA", "-"),
                 ("chr1", at + 90, at + 150, f"{host};CUT_BY:{hel}", tsd, "+")]
    return rows


def test_intact_count_comes_from_te_classify(tmp_path):
    rnd = random.Random(5)
    fa = write_fasta(tmp_path / "g.fa", {"chr1": random_seq(3000, rnd)})
    rows = _helitron_rows()
    bed = write_bed(tmp_path / "g.bed", rows)
    _, _, lib = tiny_world(5)
    write_fasta(tmp_path / "lib.fa", lib)
    p = run_inserter(tmp_path, "--genome", fa, "--TE", "lib.fa", "--bed", bed, "--output", "o",
                     "--seed", 3, "--rate", "1e-9", "--TE_ratio", ratios(tmp_path))
    survey = tc.survey(tc.read_bed(bed))
    assert survey.n_intact == 3
    assert f"Total number of intact TEs from BED: {survey.n_intact}" in p.stdout


def test_disable_genes_and_bias_windows_use_the_gene_test(tmp_path):
    # with --disable_genes no insertion lands strictly inside gene1, but the TE named
    # eugene_... takes insertions like any TE
    rnd = random.Random(6)
    fa = write_fasta(tmp_path / "g.fa", {"chr1": random_seq(4000, rnd)})
    rows = [("chr1", 0, 2000, "gene1", "NA", "+"),
            ("chr1", 2000, 4000, "eugene_AC1_1#LTR/Gypsy~LTRlen:40", "ACGTA", "+")]
    bed = write_bed(tmp_path / "g.bed", rows)
    _, _, lib = tiny_world(6)
    write_fasta(tmp_path / "lib.fa", lib)
    p = fixed(tmp_path, fa, bed, "lib.fa", fix="5e-3", extra=("--disable_genes",))
    pos = [e["pos"] for e in logged_insertions(p.stdout)["chr1"]]
    assert len(pos) > 5
    out = read_rows(tmp_path / "o.bed")
    assert [r["name"] for r in out if r["name"].startswith("gene1")] == ["gene1"]
    assert any("eugene_AC1_1" in r["name"] and "CUT_BY" in r["name"] for r in out)


# --------------------------------------------------------------------------------------
# Input checks and sequences
# --------------------------------------------------------------------------------------

def test_fasta_records_are_keyed_by_the_first_word_of_the_header(tmp_path):
    fa, bed, lib, genome, rows, libseqs = world(tmp_path)
    write_fasta(fa, [(f"{c} description of {c}", s) for c, s in genome.items()])
    write_fasta(lib, [(f"{h} from somewhere", s) for h, s in libseqs.items()])
    p = fixed(tmp_path, fa, bed, lib)
    out = read_rows(tmp_path / "o.bed")
    assert {r["chrom"] for r in out} == set(genome)
    assert len(out) >= len(rows)
    assert fasta_names(tmp_path / "o.fasta") == list(genome)
    assert all(" " not in r["name"] for r in out)
    assert logged_insertions(p.stdout)


@pytest.mark.parametrize("row,why", [
    ("chr1 10 20 gene1 NA +", "6 tab-separated columns"),
    ("chr1\t10\t20\tgene1", "6 tab-separated columns"),
    ("chr1\t10\tx\tgene1\tNA\t+", "integers"),
    ("chr1\t30\t20\tgene1\tNA\t+", "start < end"),
    ("chr1\t10\t20\tgene1\tNA\t.", "strand"),
    ("chrX\t10\t20\tgene1\tNA\t+", "not in"),
    ("chr1\t10\t99999\tgene1\tNA\t+", "past the chromosome end"),
])
def test_a_malformed_bed_fails_with_file_and_line(tmp_path, row, why):
    fa, bed, lib, *_ = world(tmp_path)
    bed.write_text("chr1\t1\t5\tgene0\tNA\t+\n" + row + "\n")
    p = run_inserter(tmp_path, "--genome", fa, "--TE", lib, "--bed", bed, "--output", "o",
                     "--seed", 1, "--fix_in", "1e-3", "--TE_ratio", ratios(tmp_path), check=False)
    assert p.returncode != 0
    assert "g.bed:2" in p.stderr and why in p.stderr, p.stderr
    assert not (tmp_path / "o.bed").exists()


def test_inserted_tes_are_uppercase_and_iupac_aware_on_the_minus_strand(tmp_path):
    rnd = random.Random(9)
    fa = write_fasta(tmp_path / "g.fa", {"chr1": random_seq(3000, rnd)})
    bed = write_bed(tmp_path / "g.bed", [("chr1", 10, 50, "gene1", "NA", "+")])
    te = "acgtRYKMSWBDHVNacgt" + random_seq(40, rnd, "acgtACGTRYN")
    lib = write_fasta(tmp_path / "lib.fa", {"Odd1#LTR/Copia": te})
    (tmp_path / "r.tsv").write_text("LTR\tCopia\t1\t1\n")
    p = run_inserter(tmp_path, "--genome", fa, "--TE", lib, "--bed", bed, "--output", "o",
                     "--seed", 2, "--fix_in", "1e-2", "--TE_ratio", "r.tsv")
    out = read_fasta(tmp_path / "o.fasta")["chr1"]
    rows = [r for r in read_rows(tmp_path / "o.bed") if r["name"].startswith("Odd1")]
    strands = Counter(r["strand"] for r in rows)
    assert strands["+"] and strands["-"], strands
    for r in rows:
        if ";" in r["name"]:
            continue
        want = te.upper() if r["strand"] == "+" else revcomp(te.upper())
        assert out[r["start"]:r["end"]] == want
    assert logged_insertions(p.stdout)


# --------------------------------------------------------------------------------------
# Chromatin bias: windows follow the genes, chromosomes weighted like positions
# --------------------------------------------------------------------------------------

def _near_gene_record(stdout, lib, genes, buffer, bias, length):
    """For each logged insertion: was it within `buffer` of a gene (in coordinates of the
    moment), and the probability the bias model gives that event."""
    genes = [list(g) for g in genes]
    flags, probs = [], []
    for ev in logged_insertions(stdout)["chr1"]:
        P = ev["pos"]
        win = []
        for s, e in sorted(genes):
            a, c = max(0, s - buffer), min(length + 1, e + buffer + 1)
            if win and a <= win[-1][1]:
                win[-1][1] = max(win[-1][1], c)
            else:
                win.append([a, c])
        E = sum(c - a for a, c in win)
        probs.append(bias * E / (bias * E + (length + 1 - E)))
        flags.append(any(a <= P < c for a, c in win))
        sh = len(lib[ev["header"]]) + (0 if ev["tsd"] == "NA" else len(ev["tsd"]))
        new = []
        for s, e in genes:
            if e <= P:
                new.append([s, e])
            elif s >= P:
                new.append([s + sh, e + sh])
            else:
                new += [[s, P], [P + sh, e + sh]]
        genes = new
        length += sh
    return flags, probs


def test_chromatin_windows_follow_the_genes_as_insertions_move_them(tmp_path):
    rnd = random.Random(10)
    L = 40000
    fa = write_fasta(tmp_path / "g.fa", {"chr1": random_seq(L, rnd)})
    genes = [(2000 + 4000 * i, 2400 + 4000 * i) for i in range(10)]
    rows = [("chr1", s, e, f"gene{i}", "NA", "+") for i, (s, e) in enumerate(genes)]
    rows += [("chr1", s + 1500, s + 1630, COPIA, "ACGTA", "+") for s, _ in genes]
    bed = write_bed(tmp_path / "g.bed", rows)
    _, _, lib = tiny_world(10)
    write_fasta(tmp_path / "lib.fa", lib)
    flags, probs = [], []
    for seed in range(1, 6):
        p = run_inserter(tmp_path, "--genome", fa, "--TE", "lib.fa", "--bed", bed, "--output", "o",
                         "--seed", seed, "--rate", "1", "--generations", 30,
                         "--TE_ratio", ratios(tmp_path), "--euch_het_buffer", 300,
                         "--euch_het_bias", 8)
        f, q = _near_gene_record(p.stdout, lib, genes, 300, 8, L)
        flags += f
        probs += q
    n, expected = len(flags), sum(probs)
    sd = math.sqrt(sum(q * (1 - q) for q in probs))
    assert n > 800
    assert abs(sum(flags) - expected) < 4 * sd, (sum(flags), expected, sd)


def test_the_chromosome_of_an_insertion_follows_the_bias_weights(tmp_path):
    rnd = random.Random(11)
    L = 6000
    fa = write_fasta(tmp_path / "g.fa", {"chr1": random_seq(L, rnd), "chr2": random_seq(L, rnd)})
    rows = [("chr1", 100 + 1000 * i, 300 + 1000 * i, f"gene{i}", "NA", "+") for i in range(6)]
    rows += [("chr2", 2000, 2120, COPIA, "ACGTA", "+")] * 1 + \
            [("chr1", 400 + 1000 * i, 520 + 1000 * i, COPIA, "TTTTA", "+") for i in range(6)]
    bed = write_bed(tmp_path / "g.bed", sorted(rows))
    _, _, lib = tiny_world(11)
    write_fasta(tmp_path / "lib.fa", lib)
    on1 = total = 0
    for seed in range(1, 5):
        p = run_inserter(tmp_path, "--genome", fa, "--TE", "lib.fa", "--bed", bed, "--output", "o",
                         "--seed", seed, "--rate", "2", "--generations", 25,
                         "--TE_ratio", ratios(tmp_path), "--euch_het_buffer", 1000,
                         "--euch_het_bias", 5)
        log = logged_insertions(p.stdout)
        on1 += len(log["chr1"])
        total += len(log["chr1"]) + len(log["chr2"])
    # chr1 is euchromatic end to end (buffer 1000 around genes every 1000 bp), chr2 has no gene
    share = 5 * (L + 1) / (5 * (L + 1) + (L + 1))
    sd = math.sqrt(total * share * (1 - share))
    assert total > 300
    assert abs(on1 - total * share) < 4 * sd, (on1, total, share)


def test_with_bias_one_chromosomes_are_chosen_by_length(tmp_path):
    rnd = random.Random(12)
    fa = write_fasta(tmp_path / "g.fa", {"chr1": random_seq(9000, rnd), "chr2": random_seq(3000, rnd)})
    rows = [("chr1", 100, 300, "gene1", "NA", "+"), ("chr2", 100, 300, "gene2", "NA", "+"),
            ("chr1", 1000, 1120, COPIA, "ACGTA", "+")]
    bed = write_bed(tmp_path / "g.bed", sorted(rows))
    _, _, lib = tiny_world(12)
    write_fasta(tmp_path / "lib.fa", lib)
    on1 = total = 0
    for seed in range(1, 5):
        p = run_inserter(tmp_path, "--genome", fa, "--TE", "lib.fa", "--bed", bed, "--output", "o",
                         "--seed", seed, "--rate", "3", "--generations", 30,
                         "--TE_ratio", ratios(tmp_path), "--euch_het_buffer", 1000,
                         "--euch_het_bias", 1.0)
        log = logged_insertions(p.stdout)
        on1 += len(log["chr1"])
        total += len(log["chr1"]) + len(log["chr2"])
    share = 9001 / 12002
    sd = math.sqrt(total * share * (1 - share))
    assert total > 200
    assert abs(on1 - total * share) < 4 * sd, (on1, total)


# --------------------------------------------------------------------------------------
# Families, donors, ratios and the empty library
# --------------------------------------------------------------------------------------

def test_comment_rows_of_the_ratios_file_are_not_families(tmp_path):
    fa, bed, lib, *_ = world(tmp_path)
    r = tmp_path / "r.tsv"
    r.write_text("# class\tsuperfamily\tintact\tfrag\ttransposition\n"
                 "#LTR\tGypsy\t0.9\t0.9\tcopypaste\n"
                 "LTR\tCopia\t1\t1\tcopypaste\n")
    p = run_inserter(tmp_path, "--genome", fa, "--TE", lib, "--bed", bed, "--output", "o",
                     "--seed", 3, "--fix_in", "2e-3", "--TE_ratio", r)
    heads = {e["header"] for evs in logged_insertions(p.stdout).values() for e in evs}
    assert heads == {COPIA}
    assert "warning" not in p.stderr.lower() and "Warning" not in p.stdout


def test_the_shipped_ratios_file_reads_without_warnings(tmp_path):
    from printe.paths import config_file

    fa, bed, lib, *_ = world(tmp_path)
    p = run_inserter(tmp_path, "--genome", fa, "--TE", lib, "--bed", bed, "--output", "o",
                     "--seed", 3, "--fix_in", "2e-3", "--TE_ratio", config_file("ratios.tsv"))
    assert "unparseable" not in p.stderr
    assert "#/" not in p.stdout


def test_a_ratios_family_missing_from_the_library_warns_once_and_is_renormalized(tmp_path):
    fa, bed, lib, *_ = world(tmp_path)
    r = tmp_path / "r.tsv"
    r.write_text("LTR\tTy3\t0.5\t0.5\tcopypaste\nLTR\tCopia\t0.5\t0.5\tcopypaste\n")
    p = run_inserter(tmp_path, "--genome", fa, "--TE", lib, "--bed", bed, "--output", "o",
                     "--seed", 3, "--fix_in", "3e-3", "--TE_ratio", r)
    heads = [e["header"] for evs in logged_insertions(p.stdout).values() for e in evs]
    assert len(heads) > 10 and set(heads) == {COPIA}
    lines = [ln for ln in (p.stdout + p.stderr).splitlines() if "LTR/Ty3" in ln]
    assert len(lines) == 1, lines


def test_a_family_with_no_donor_falls_back_to_copy_and_paste_members(tmp_path):
    # rate mode: the genome's intact TEs are Gypsy, the library has no Gypsy; the events
    # take a uniform draw over the library's copy-and-paste members, never MITE/DTA
    rnd = random.Random(13)
    fa = write_fasta(tmp_path / "g.fa", {"chr1": random_seq(6000, rnd)})
    rows = [("chr1", 500 * i + 50, 500 * i + 300, "GypY#LTR/Gypsy~LTRlen:40", "ACGTA", "+") for i in range(10)]
    bed = write_bed(tmp_path / "g.bed", rows)
    _, _, lib = tiny_world(13)
    del lib["GypY#LTR/Gypsy~LTRlen:40"]
    write_fasta(tmp_path / "lib.fa", lib)
    p = run_inserter(tmp_path, "--genome", fa, "--TE", "lib.fa", "--bed", bed, "--output", "o",
                     "--seed", 4, "--rate", "1", "--generations", 4, "--TE_ratio", ratios(tmp_path))
    heads = Counter(e["header"] for evs in logged_insertions(p.stdout).values() for e in evs)
    assert sum(heads.values()) > 15
    assert set(heads) == {"HelA#DNA/Helitron", "HelB#DNA/Helitron", COPIA}, heads


def test_an_empty_library_places_no_replicative_insertion_and_exits_0(tmp_path):
    fa, bed, _lib, genome, rows, lib = world(tmp_path)
    (tmp_path / "empty.fa").write_text("")
    birth = write_fasta(tmp_path / "birth.fa", {"HelA#DNA/Helitron": lib["HelA#DNA/Helitron"]})
    debt = tmp_path / "debt.tsv"
    debt.write_text("MITE\tDTA\t3\n")
    p = run_inserter(tmp_path, "--genome", fa, "--TE", "empty.fa", "--bed", bed, "--output", "o",
                     "--seed", 3, "--rate", "1", "--generations", 3, "--TE_ratio", ratios(tmp_path),
                     "--birth_rate", "0.05", "--birth_count", 100, "--birth_lib", birth,
                     "--debt_in", debt)
    m = re.search(r"unplaced \(no donor\): (\d+)", p.stdout)
    assert m and int(m.group(1)) > 0, p.stdout[-2000:]
    heads = Counter(e["header"] for evs in logged_insertions(p.stdout).values() for e in evs)
    assert set(heads) <= {"HelA#DNA/Helitron"} and sum(heads.values()) > 0
    assert re.search(r"dropped 3 \(no member of the family in the library\)", p.stdout)
    assert debt.exists()
    bad, _ = check_step(fa, bed, tmp_path / "o.fasta", tmp_path / "o.bed", tmp_path / "empty.fa",
                        p.stdout, birth_lib=birth)
    assert bad == []


def test_debt_in_is_repaid_from_its_family_and_kept(tmp_path):
    fa, bed, lib, *_ = world(tmp_path)
    debt = tmp_path / "gen100_cutpaste_debt.tsv"
    debt.write_text("MITE\tDTA\t4\n")
    p = run_inserter(tmp_path, "--genome", fa, "--TE", lib, "--bed", bed, "--output", "o",
                     "--seed", 3, "--rate", "1e-12", "--TE_ratio", ratios(tmp_path), "--debt_in", debt)
    heads = Counter(e["header"] for evs in logged_insertions(p.stdout).values() for e in evs)
    assert heads == {"MitZ#MITE/DTA": 4}
    assert debt.read_text() == "MITE\tDTA\t4\n"
    assert "4 excised element(s) -> 4 re-inserted" in p.stdout


def test_the_default_debt_sidecar_is_read_but_not_deleted(tmp_path):
    fa, bed, lib, *_ = world(tmp_path)
    side = tmp_path / "cutpaste_debt.tsv"
    side.write_text("MITE\tDTA\t2\n")
    p = run_inserter(tmp_path, "--genome", fa, "--TE", lib, "--bed", bed, "--output", "o",
                     "--seed", 3, "--rate", "1e-12", "--TE_ratio", ratios(tmp_path))
    heads = Counter(e["header"] for evs in logged_insertions(p.stdout).values() for e in evs)
    assert heads == {"MitZ#MITE/DTA": 2}
    assert side.exists()


def test_three_level_debt_families_are_repaid(tmp_path):
    fa, bed, _lib, genome, rows, lib = world(tmp_path)
    lib["ZM_CACTA_1#DNA/DTC/CACTA"] = random_seq(80, random.Random(1))
    write_fasta(tmp_path / "lib3.fa", lib)
    debt = tmp_path / "d.tsv"
    debt.write_text("DNA\tDTC\t2\n")
    r = ratios(tmp_path, "DNA\tDTC\t0.5\t0.5\tcutpaste\nLTR\tCopia\t0.5\t0.5\tcopypaste\n")
    p = run_inserter(tmp_path, "--genome", fa, "--TE", "lib3.fa", "--bed", bed, "--output", "o",
                     "--seed", 3, "--rate", "1e-12", "--TE_ratio", r, "--debt_in", debt)
    heads = Counter(e["header"] for evs in logged_insertions(p.stdout).values() for e in evs)
    assert heads == {"ZM_CACTA_1#DNA/DTC/CACTA": 2}


# --------------------------------------------------------------------------------------
# The classifier reads the inserter's element IDs; nothing links pieces through names
# --------------------------------------------------------------------------------------

def test_classification_matches_the_insertion_history(tmp_path):
    """Several steps of the real inserter, each reading the 7-column BED the step before
    wrote: heavy nesting, Helitrons (TSD NA). te_classify's categories and siblings equal the
    truth recovered from the logged insertions, and two rows share an element ID exactly when
    they are pieces of one element."""
    checked = Counter()
    bad = []
    for world_seed in (1, 2):
        d = tmp_path / f"w{world_seed}"
        d.mkdir()
        fa, bed, lib, genome, rows, _ = world(d, seed=world_seed, length=2500)
        ident = {}
        pre = Counter()
        for r in read_rows(bed):
            ident[(r["chrom"], pre[r["chrom"]])] = ("start", r["chrom"], r["ln"])
            pre[r["chrom"]] += 1
        for step in range(6):
            out, gen = f"s{step}", 100 * (step + 1)
            p = fixed(d, fa, bed, lib, out=out, seed=100 * world_seed + step, fix="4e-3", gen=gen)
            problems, origin = check_step(fa, bed, d / f"{out}.fasta", d / f"{out}.bed", lib,
                                          p.stdout, generation=gen)
            assert problems == [], problems[:5]
            ident, npieces = true_pieces(origin, ident, step)
            feats = tc.read_bed(d / f"{out}.bed")
            by_chrom = {}
            for f in feats:
                by_chrom.setdefault(f.chrom, []).append(f)
            for c, cf in by_chrom.items():
                cp = tc.ChromParse(cf)
                assert not cp.legacy
                cid = [ident[(c, k)] for k in range(len(cf))]
                for k, f in enumerate(cf):
                    nm = f.parsed
                    pieces = npieces[cid[k]]
                    if nm.is_gene:
                        truth = C.GENE_DISRUPTED if pieces > 1 else C.GENE
                    elif nm.is_frag or pieces > 1:
                        truth = C.FRAGMENT
                    else:
                        truth = C.SOLO if nm.is_solo else C.INTACT
                    checked[truth] += 1
                    sib = {j for j in range(len(cf)) if j != k and cid[j] == cid[k]}
                    checked["pieces"] += pieces > 1
                    if cp.categories[k] is not truth or set(cp.siblings(k)) != sib:
                        bad.append((world_seed, step, c, k, f.name, truth, cp.categories[k]))
                ids_of, eids_of = {}, {}
                for k, f in enumerate(cf):
                    ids_of.setdefault(f.eid, set()).add(cid[k])
                    eids_of.setdefault(cid[k], set()).add(f.eid)
                checked["elements"] += len(eids_of)
                assert all(len(v) == 1 for v in ids_of.values()), "an element ID on two elements"
                assert all(len(v) == 1 for v in eids_of.values()), "an element with two IDs"
            fa, bed = d / f"{out}.fasta", d / f"{out}.bed"
    print(f"classification check: {dict(checked)}; disagreements {len(bad)}")
    assert checked[C.FRAGMENT] > 100 and checked[C.INTACT] > 100 and checked["pieces"] > 100
    assert bad == [], bad[:5]


def test_the_inserters_link_no_pieces_through_names():
    # the names' CUT_BY and NESTED_IN tags are written, never read back to link rows: pieces
    # and categories come from te_classify (element IDs)
    for name in ("nest_inserter.py", "shared_ltr_inserter.py"):
        code = (SRC / "printe" / name).read_text()
        for used in (".nested_in", ".cut_by", ".cap", ".hostkey", ".ident", "nest_groups(",
                     "siblings(", "ChromParse(", "merge_name(", "remove_cut(", "strip_own_cuts("):
            assert used not in code, (name, used)


def test_intact_counts_follow_element_ids_not_names(tmp_path):
    # rows 1 and 3 read like two pieces of one Copia cut by row 2, but carry their own element
    # IDs: two intact Copias. Rows 4 and 5 have plain names but share one ID: a fragment.
    rnd = random.Random(16)
    fa = write_fasta(tmp_path / "g.fa", {"chr1": random_seq(6000, rnd)})
    cut = "Y#LTR/Gypsy~LTRlen:40"
    rows = [("chr1", 100, 200, f"{COPIA};CUT_BY:{cut}", "ACGTA", "+", "e0.0"),
            ("chr1", 200, 400, f"{cut};NESTED_IN:{COPIA}", "TTTTT", "+", "e0.1"),
            ("chr1", 405, 500, f"{COPIA};CUT_BY:{cut}", "ACGTA", "+", "e0.2"),
            ("chr1", 1000, 1100, COPIA, "GGGGG", "+", "e0.3"),
            ("chr1", 2000, 2100, COPIA, "GGGGG", "+", "e0.3")]
    bed = write_bed(tmp_path / "g.bed", rows)
    _, _, lib = tiny_world(16)
    write_fasta(tmp_path / "lib.fa", lib)
    p = run_inserter(tmp_path, "--genome", fa, "--TE", "lib.fa", "--bed", bed, "--output", "o",
                     "--seed", 3, "--rate", "1e-9", "--TE_ratio", ratios(tmp_path))
    assert "Total number of intact TEs from BED: 3" in p.stdout
    assert "LTR/Copia: 2" in p.stdout and "LTR/Gypsy: 1" in p.stdout


# --------------------------------------------------------------------------------------
# Donors: one candidate per library record; births copy the birth library
# --------------------------------------------------------------------------------------

def _shared_name_world(d):
    rnd = random.Random(5)
    name = "TE1#LTR/Copia"
    a, b = random_seq(200, rnd), random_seq(200, rnd)
    fa = write_fasta(d / "g.fa", {"chr1": random_seq(20000, rnd)})
    bed = write_bed(d / "g.bed", with_eids([("chr1", 1000 * i + 100, 1000 * i + 300, name, "ACGTA", "+")
                                            for i in range(10)]))
    write_fasta(d / "te.fa", {name: a})
    write_fasta(d / "birth.fa", {name: b})
    (d / "r.tsv").write_text("LTR\tCopia\t1\t1\tcopypaste\n")
    return fa, bed, name, a, b


def test_born_and_replicative_copies_of_one_name_keep_their_own_sequences(tmp_path):
    fa, bed, name, a, b = _shared_name_world(tmp_path)
    p = run_inserter(tmp_path, "--genome", fa, "--TE", "te.fa", "--bed", bed, "--output", "o",
                     "--seed", 3, "--rate", "0.5", "--generations", 2, "--TE_ratio", "r.tsv",
                     "-b", "0.5", "--birth_count", 10, "--birth_lib", "birth.fa")
    born = int(re.search(r"Number of born TEs to insert: (\d+)", p.stdout).group(1))
    out = read_fasta(tmp_path / "o.fasta")["chr1"]
    got = Counter()
    for r in read_rows(tmp_path / "o.bed"):
        if r["eid"].startswith("e1.") and ";" not in r["name"]:
            s = out[r["start"]:r["end"]]
            got["birth" if (s if r["strand"] == "+" else revcomp(s)) == b else "TE"] += 1
    total = sum(len(v) for v in logged_insertions(p.stdout).values())
    split = total - sum(got.values())        # new TEs cut by a later insertion are left out
    assert born >= 3 and total - born >= 3
    assert got["birth"] <= born and got["TE"] <= total - born
    assert got["birth"] >= born - split and got["TE"] >= total - born - split, (got, born, total)
    bad, _ = check_step(fa, bed, tmp_path / "o.fasta", tmp_path / "o.bed", tmp_path / "te.fa",
                        p.stdout, birth_lib=tmp_path / "birth.fa")
    assert bad == [], bad[:5]


def test_donors_are_drawn_per_library_record(tmp_path):
    # family LTR/Copia: CopA has 9 records (copies with their own mutations), CopB has 1;
    # a donor is a record, so CopA is drawn 9 times as often and each copy can be the source
    rnd = random.Random(14)
    base = random_seq(150, rnd)
    copies = []
    for i in range(9):
        s = list(base)
        s[10 * i] = "ACGT"[("ACGT".index(s[10 * i]) + 1) % 4]
        copies.append(("CopA#LTR/Copia", "".join(s)))
    records = copies + [("CopB#LTR/Copia", random_seq(150, rnd))]
    write_fasta(tmp_path / "lib.fa", records)
    fa = write_fasta(tmp_path / "g.fa", {"chr1": random_seq(30000, rnd)})
    rows = [("chr1", 2000 * i + 100, 2000 * i + 250, "CopA#LTR/Copia", "ACGTA", "+") for i in range(10)]
    bed = write_bed(tmp_path / "g.bed", with_eids(rows))
    (tmp_path / "r.tsv").write_text("LTR\tCopia\t1\t1\tcopypaste\n")
    heads, used = Counter(), set()
    for mode in (("--rate", "1", "--generations", 10), ("--fix_in", "1e-3")):
        for seed in (1, 2):
            p = run_inserter(tmp_path, "--genome", fa, "--TE", "lib.fa", "--bed", bed, "--output", "o",
                             "--seed", seed, *mode, "--TE_ratio", "r.tsv")
            out = read_fasta(tmp_path / "o.fasta")["chr1"]
            for r in read_rows(tmp_path / "o.bed"):
                if r["eid"].startswith("e1.") and ";" not in r["name"]:
                    s = out[r["start"]:r["end"]]
                    used.add(s if r["strand"] == "+" else revcomp(s))
            heads.update(e["header"] for e in logged_insertions(p.stdout)["chr1"])
            bad, _ = check_step(fa, bed, tmp_path / "o.fasta", tmp_path / "o.bed", tmp_path / "lib.fa", p.stdout)
            assert bad == [], bad[:5]
    n = sum(heads.values())
    assert n > 200
    assert abs(heads["CopA#LTR/Copia"] - 0.9 * n) < 4 * math.sqrt(n * 0.09), heads
    assert len(used & {s for _, s in copies}) >= 7, len(used & {s for _, s in copies})


def test_missing_input_files_give_a_one_line_error(tmp_path):
    fa, bed, lib, *_ = world(tmp_path)
    ratios(tmp_path)
    for args in (("--genome", "nope.fa", "--TE", lib), ("--genome", fa, "--TE", "nope.lib"),
                 ("--genome", fa, "--TE", lib, "-b", "1", "--birth_count", 5, "--birth_lib", "nope.fa")):
        p = run_inserter(tmp_path, *args, "--bed", bed, "--output", "o", "--seed", 1,
                         "--rate", "1", "--TE_ratio", "r.tsv", check=False)
        assert p.returncode != 0
        assert "Traceback" not in p.stderr and "nope" in p.stderr
        assert len([ln for ln in p.stderr.splitlines() if ln.strip()]) == 1, p.stderr


def test_a_family_without_a_tsd_rule_gets_5_bp_and_one_warning(tmp_path):
    rnd = random.Random(15)
    fa = write_fasta(tmp_path / "g.fa", {"chr1": random_seq(20000, rnd)})
    bed = write_bed(tmp_path / "g.bed", [("chr1", 100, 300, "gene1", "NA", "+")])
    lib = write_fasta(tmp_path / "lib.fa", {"X1#Odd/Thing": random_seq(100, rnd)})
    (tmp_path / "r.tsv").write_text("Odd\tThing\t1\t1\n")
    p = run_inserter(tmp_path, "--genome", fa, "--TE", lib, "--bed", bed, "--output", "o",
                     "--seed", 2, "--fix_in", "1e-3", "--TE_ratio", "r.tsv")
    evs = logged_insertions(p.stdout)["chr1"]
    assert len(evs) > 5 and {len(e["tsd"]) for e in evs} == {5}
    warn = [ln for ln in (p.stdout + p.stderr).splitlines() if "Odd" in ln and "TSD length" in ln]
    assert len(warn) == 1, warn


# --------------------------------------------------------------------------------------
# The checker itself: exact names and element IDs, hosts at split boundaries, the source
# library
# --------------------------------------------------------------------------------------

def _two_insertions(d, p1):
    """Feature H [10, 100) (element e0.0); TE T (20 bp, TSD 5) inserted at 50 (inside H), then
    a second T at point p1 of the new sequence, in a step of generation 1: the TEs get e1.0
    and e1.1. Returns the files check_step reads and its stdout."""
    rnd = random.Random(1)
    g = random_seq(300, rnd)
    te = random_seq(20, rnd)
    pre = [("chr1", 10, 100, "H#LTR/Gypsy", "ACGTA", "+", "e0.0")]
    s1 = g[:50] + te + g[45:50] + g[50:]
    rows = [[10, 50, "H#LTR/Gypsy;CUT_BY:T#LTR/Copia", "ACGTA", "+", "e0.0"],
            [50, 70, "T#LTR/Copia;NESTED_IN:H#LTR/Gypsy", g[45:50], "+", "e1.0"],
            [75, 125, "H#LTR/Gypsy;CUT_BY:T#LTR/Copia", "ACGTA", "+", "e0.0"]]
    tsd = s1[p1 - 5:p1]
    s2 = s1[:p1] + te + tsd + s1[p1:]
    hosts_names = []
    out = []
    for r in rows:
        if r[1] <= p1:
            out.append(r)
        elif r[0] >= p1:
            out.append([r[0] + 25, r[1] + 25] + r[2:])
        else:
            hosts_names.append(r[2])
            out += [[r[0], p1, r[2] + ";CUT_BY:T#LTR/Copia"] + r[3:],
                    [p1 + 25, r[1] + 25, r[2] + ";CUT_BY:T#LTR/Copia"] + r[3:]]
    out.append([p1, p1 + 20, "T#LTR/Copia" + "".join(";NESTED_IN:" + h for h in hosts_names), tsd, "+", "e1.1"])
    out.sort()
    write_fasta(d / "pre.fa", {"chr1": g})
    write_bed(d / "pre.bed", pre)
    write_fasta(d / "post.fa", {"chr1": s2})
    write_fasta(d / "lib.fa", {"T#LTR/Copia": te})
    (d / "post.bed").write_text("".join(f"chr1\t{a}\t{b}\t{n}\t{t}\t{st}\t{e}\n" for a, b, n, t, st, e in out))
    stdout = "\n".join(f"Insertion on chr1: Inserted TE 'T#LTR/Copia' at position {p}, strand=+, TSD={x}"
                       for p, x in ((50, g[45:50]), (p1, tsd)))
    return d / "pre.fa", d / "pre.bed", d / "post.fa", d / "post.bed", d / "lib.fa", stdout


@pytest.mark.parametrize("p1,host", [(50, None), (75, None), (60, ("new", 0)), (90, ("pre", 0)), (40, ("pre", 0))])
def test_check_step_finds_the_host_of_an_insertion_as_the_inserter_does(tmp_path, p1, host):
    *files, stdout = _two_insertions(tmp_path, p1)
    hosts = {}
    bad, _ = check_step(*files, stdout, hosts)
    assert bad == []
    assert hosts[("chr1", 1)] == host


def test_check_step_reads_tag_strings_exactly(tmp_path):
    # the second T lands inside H's right piece: the pieces become H;CUT_BY:T;CUT_BY:T and
    # the new T is T;NESTED_IN:H;CUT_BY:T (the host's name before this cut)
    *files, stdout = _two_insertions(tmp_path, 90)
    post_bed = files[3]
    rows = [ln.split("\t") for ln in post_bed.read_text().splitlines()]
    assert check_step(*files, stdout)[0] == []

    def mutant(change):
        out = [list(r) for r in rows]
        change(out)
        post_bed.write_text("".join("\t".join(r) + "\n" for r in out))
        return check_step(*files, stdout)[0]

    def piece_keeps_old_name(out):
        for r in out:
            if r[3].endswith(";CUT_BY:T#LTR/Copia;CUT_BY:T#LTR/Copia"):
                r[3] = "H#LTR/Gypsy;CUT_BY:T#LTR/Copia"

    def host_named_after_its_cut(out):
        r = next(r for r in out if r[6] == "e1.1")
        r[3] += ";CUT_BY:T#LTR/Copia"

    def nested_without_host(out):
        r = next(r for r in out if r[6] == "e1.0")
        r[3] = "T#LTR/Copia"

    for change in (piece_keeps_old_name, host_named_after_its_cut, nested_without_host):
        assert mutant(change), change.__name__


def test_check_step_reads_element_ids_exactly(tmp_path):
    *files, stdout = _two_insertions(tmp_path, 90)
    post_bed = files[3]
    rows = [ln.split("\t") for ln in post_bed.read_text().splitlines()]
    assert check_step(*files, stdout)[0] == []
    assert check_step(*files, stdout, generation=2)[0], "the step's generation is not checked"

    def mutant(change):
        out = [list(r) for r in rows]
        change(out)
        post_bed.write_text("".join("\t".join(r) + "\n" for r in out))
        return check_step(*files, stdout)[0]

    def piece_gets_its_own_id(out):
        next(r for r in out if r[6] == "e0.0")[6] = "e0.7"

    def new_tes_swap_order(out):
        a, b = next(r for r in out if r[6] == "e1.0"), next(r for r in out if r[6] == "e1.1")
        a[6], b[6] = "e1.1", "e1.0"

    def new_te_takes_the_host_id(out):
        next(r for r in out if r[6] == "e1.1")[6] = "e0.0"

    def input_id_changed(out):
        for r in out:
            if r[6] == "e0.0":
                r[6] = "e0.3"

    def six_columns(out):
        for r in out:
            del r[6:]

    for change in (piece_gets_its_own_id, new_tes_swap_order, new_te_takes_the_host_id,
                   input_id_changed, six_columns):
        assert mutant(change), change.__name__


def test_check_step_reports_a_chromosome_missing_from_the_fasta(tmp_path):
    pre_fa, pre_bed, post_fa, post_bed, lib, stdout = _two_insertions(tmp_path, 90)
    write_fasta(post_fa, {"chr2": "ACGT"})
    bad, _ = check_step(pre_fa, pre_bed, post_fa, post_bed, lib, stdout)
    assert any("chr1" in b and "missing" in b for b in bad), bad


def test_check_step_checks_the_library_each_copy_came_from(tmp_path):
    fa, bed, name, a, b = _shared_name_world(tmp_path)
    p = run_inserter(tmp_path, "--genome", fa, "--TE", "te.fa", "--bed", bed, "--output", "o",
                     "--seed", 4, "--rate", "0.5", "--generations", 2, "--TE_ratio", "r.tsv",
                     "-b", "0.5", "--birth_count", 10, "--birth_lib", "birth.fa")
    post = (tmp_path / "o.fasta", tmp_path / "o.bed")
    assert check_step(fa, bed, *post, tmp_path / "te.fa", p.stdout, birth_lib=tmp_path / "birth.fa")[0] == []
    assert check_step(fa, bed, *post, tmp_path / "te.fa", p.stdout, birth_lib=tmp_path / "te.fa")[0]
    assert check_step(fa, bed, *post, tmp_path / "birth.fa", p.stdout, birth_lib=tmp_path / "birth.fa")[0]
