"""printe.TE_exciser: deletion model, determinism and bookkeeping."""

import os
import random
import subprocess
import sys
from pathlib import Path

import pytest

from printe import TE_exciser as tx
from printe import cutpaste_common
from printe import rng as _rng
from printe import te_classify as tc
from tests.unit.te_truth import grow, new_truth, pick

SRC = str(Path(__file__).resolve().parents[2] / "src")
C = tc.Category


def run(cwd, *args, env=None):
    e = dict(os.environ, PYTHONPATH=SRC)
    e.update(env or {})
    p = subprocess.run([sys.executable, "-m", "printe.TE_exciser", *map(str, args)],
                       cwd=cwd, capture_output=True, text=True, env=e)
    assert p.returncode == 0, p.stderr
    return p.stdout


def write(d, chroms, rows, name="in"):
    fa, bed = d / f"{name}.fa", d / f"{name}.bed"
    fa.write_text("".join(f">{c}\n{s}\n" for c, s in chroms.items()))
    bed.write_text("".join("\t".join(map(str, r)) + "\n" for r in rows))
    return fa, bed


def read_fa(path):
    out, name = {}, None
    for line in Path(path).read_text().splitlines():
        if line.startswith(">"):
            name = line[1:].split()[0]
            out[name] = ""
        else:
            out[name] += line.strip()
    return out


def rows_of(path):
    return [line.split("\t") for line in Path(path).read_text().splitlines()]


def rnd(n, seed):
    r = random.Random(seed)
    return "".join(r.choice("ACGT") for _ in range(n))


class Always:
    """A stream whose draws are always 0.0 (every eligible solo happens)."""
    def random(self):
        return 0.0


def to_feats(rows):
    """Features from 7-field rows (eid last) or 6-field legacy rows."""
    return [tc.Feature(*r[:6], eid=r[6] if len(r) > 6 else None) for r in rows]


def apply_one(rows, seq, picked, solo_freq=0.0, chrom="chr1"):
    """One step on one chromosome deleting the rows at indices `picked`."""
    return tx.apply_deletions(chrom, seq, tc.ChromParse(to_feats(rows)), sorted(picked),
                              solo_freq, Always())


def named(res):
    return [(f.start, f.end, f.name, f.eid) for f in res["feats"]]


# ---------------------------------------------------------------------------------
# A full deletion removes exactly [start, end)
# ---------------------------------------------------------------------------------

def test_deleting_a_1000_bp_te_removes_exactly_1000_bp(tmp_path):
    seq = rnd(3000, 1)
    tsd = seq[995:1000]
    seq = seq[:1000] + rnd(1000, 2) + tsd + seq[1000:]      # TE at [1000,2000), TSD copy after
    fa, bed = write(tmp_path, {"chr1": seq}, [("chr1", 1000, 2000, "T#DNA/DTA", tsd, "+")])
    run(tmp_path, "--genome", fa, "--bed", bed, "--output", "o", "--fix_ex", 1, "--no_fig")
    out = read_fa(tmp_path / "o.fasta")["chr1"]
    assert len(out) == len(seq) - 1000
    assert out == seq[:1000] + seq[2000:]                     # the TSD copy stays as a scar
    assert (tmp_path / "o.bed").read_text() == ""


def test_c2min_short_ltr_is_deleted_whole_and_nothing_is_duplicated(tmp_path):
    # a 100-bp record whose LTRlen is 150 cannot leave a solo
    seq = rnd(400, 3)
    fa, bed = write(tmp_path, {"chr1": seq}, [
        ("chr1", 100, 200, "E#LTR/Copia~LTRlen:150", "ACGTA", "+", "e2.0"),
        ("chr1", 200, 260, "gene1", "NA", "+", "e0.0")])
    run(tmp_path, "--genome", fa, "--bed", bed, "--output", "o", "--fix_ex", 1,
        "--soloLTR_freq", 100, "--no_fig")
    assert read_fa(tmp_path / "o.fasta")["chr1"] == seq[:100] + seq[200:]
    assert rows_of(tmp_path / "o.bed") == [["chr1", "100", "160", "gene1", "NA", "+", "e0.0"]]


def test_removals_are_checked_before_editing():
    seq = "A" * 100
    rows = [("chr1", 10, 60, "A#DNA/DTA", "NA", "+", "e1.0"),
            ("chr1", 50, 90, "B#DNA/DTA", "NA", "+", "e1.1")]
    with pytest.raises(ValueError, match="overlaps"):
        apply_one(rows, seq, {0, 1})
    with pytest.raises(ValueError, match="outside"):
        apply_one([("chr1", 10, 160, "A#DNA/DTA", "NA", "+", "e1.0")], seq, {0})


# ---------------------------------------------------------------------------------
# Pieces of one element: eids
# ---------------------------------------------------------------------------------

def test_pieces_join_when_every_row_between_them_is_deleted():
    # N (nested in H) cut by X, then N's right piece cut by Y: N1a, X, N1b, Y, N2
    N, H, X, Y = "N#DNA/DTA", "H#LTR/Gypsy~LTRlen:50", "X#DNA/DTT", "Y#DNA/Helitron"
    p, n1, n2 = rnd(30, 4), rnd(25, 5), rnd(35, 7)
    x, y, tsd_x = rnd(20, 8), rnd(40, 6), p[-3:]
    seq = "GGGGG" + p + x + tsd_x + n1 + y + n2 + "CCCCC"
    rows = [
        ("chr1", 5, 35, f"{N};NESTED_IN:{H};CUT_BY:{X}", "AAT", "+", "e0.0"),
        ("chr1", 35, 55, f"{X};NESTED_IN:{N};NESTED_IN:{H}", tsd_x, "-", "e1.0"),
        ("chr1", 58, 83, f"{N};NESTED_IN:{H};CUT_BY:{X};CUT_BY:{Y}", "AAT", "+", "e0.0"),
        ("chr1", 83, 123, f"{Y};NESTED_IN:{N};NESTED_IN:{H};CUT_BY:{X}", "NA", "+", "e2.0"),
        ("chr1", 123, 158, f"{N};NESTED_IN:{H};CUT_BY:{X};CUT_BY:{Y}", "AAT", "+", "e0.0"),
    ]
    res = apply_one(rows, seq, {1})
    assert named(res) == [(5, 63, f"{N};NESTED_IN:{H};CUT_BY:{Y}", "e0.0"),
                          (63, 103, rows[3][3], "e2.0"),
                          (103, 138, rows[4][3], "e0.0")]
    assert res["seq"][5:63] == p + tsd_x + n1                    # the TSD copy stays as a scar
    assert [f.category for f in tc.classify(res["feats"])] == [C.FRAGMENT, C.INTACT, C.FRAGMENT]
    assert res["lines"][-1].startswith("Excision (nest group consolidation): chr1:5-83 joined")


def test_a_host_whole_again_keeps_no_cut_and_reads_intact():
    # H cut by M, then H's left piece cut by Z: La, Z, Lb, M, R
    H, M, Z = "H#DNA/DTA", "M#LTR/Copia~LTRlen:10", "Z#DNA/Helitron"
    rows = [("chr1", 0, 10, f"{H};CUT_BY:{M};CUT_BY:{Z}", "ACG", "+", "e0.0"),
            ("chr1", 10, 30, f"{Z};NESTED_IN:{H};CUT_BY:{M}", "NA", "+", "e2.0"),
            ("chr1", 30, 40, f"{H};CUT_BY:{M};CUT_BY:{Z}", "ACG", "+", "e0.0"),
            ("chr1", 40, 70, f"{M};NESTED_IN:{H}", "TTTTT", "-", "e1.0"),
            ("chr1", 75, 90, f"{H};CUT_BY:{M}", "ACG", "+", "e0.0")]
    res = apply_one(rows, "A" * 95, {3})
    assert named(res) == [(0, 10, rows[0][3], "e0.0"), (10, 30, rows[1][3], "e2.0"),
                          (30, 60, f"{H};CUT_BY:{Z}", "e0.0")]
    # a later step removes Z: the host is one row again, intact and without cuts
    res2 = tx.apply_deletions("chr1", res["seq"], tc.ChromParse(res["feats"]), [1], 0.0, Always())
    assert named(res2) == [(0, 40, H, "e0.0")]
    assert tc.classify(res2["feats"])[0].category is C.INTACT


def test_losing_a_piece_marks_the_other_pieces_which_join_when_nothing_is_left_between():
    H, X, Y = "H#DNA/DTA", "X#DNA/DTT", "Y#DNA/Helitron"
    seq = rnd(60, 10)
    rows = [("chr1", 0, 10, f"{H};CUT_BY:{X}", "ACG", "+", "e0.0"),
            ("chr1", 10, 20, f"{X};NESTED_IN:{H}", "TTT", "+", "e1.0"),
            ("chr1", 23, 30, f"{H};CUT_BY:{X};CUT_BY:{Y}", "ACG", "+", "e0.0"),
            ("chr1", 30, 40, f"{Y};NESTED_IN:{H};CUT_BY:{X}", "NA", "+", "e2.0"),
            ("chr1", 40, 50, f"{H};CUT_BY:{X};CUT_BY:{Y}", "ACG", "+", "e0.0")]
    res = apply_one(rows, seq, {2})
    assert named(res) == [(0, 10, f"H_FRAG#DNA/DTA;CUT_BY:{X}", "e0.0"), (10, 20, rows[1][3], "e1.0"),
                          (23, 33, rows[3][3], "e2.0"),
                          (33, 43, f"H_FRAG#DNA/DTA;CUT_BY:{X};CUT_BY:{Y}", "e0.0")]
    assert [f.category for f in tc.classify(res["feats"])] == [C.FRAGMENT, C.INTACT, C.INTACT, C.FRAGMENT]
    res2 = tx.apply_deletions("chr1", res["seq"], tc.ChromParse(res["feats"]), [1, 2], 0.0, Always())
    assert named(res2) == [(0, 23, f"H_FRAG#DNA/DTA;CUT_BY:{Y}", "e0.0")]
    assert res2["seq"][:23] == seq[0:10] + seq[20:23] + seq[40:50]
    assert tc.classify(res2["feats"])[0].category is C.FRAGMENT


def test_same_names_with_other_eids_are_other_elements():
    hel, host = "TE_00016449#DNA/Helitron", "Os3418#LTR/Copia~LTRlen:526"
    rows = []
    for k, (at, tsd) in enumerate([(100, "ACGTA"), (400, "TTGCA")]):
        rows += [("chr1", at, at + 50, f"{host};CUT_BY:{hel}", tsd, "+", f"e0.{k}"),
                 ("chr1", at + 50, at + 90, f"{hel};NESTED_IN:{host}", "NA", "+", f"e1.{k}"),
                 ("chr1", at + 90, at + 150, f"{host};CUT_BY:{hel}", tsd, "+", f"e0.{k}")]
    res = apply_one(rows, "A" * 700, set())
    assert [f.bed7() for f in res["feats"]] == ["\t".join(map(str, r)) for r in rows]
    res = apply_one(rows, "A" * 700, {0})
    assert [f.name for f in res["feats"]] == [
        f"{hel};NESTED_IN:{host}", f"Os3418_FRAG#LTR/Copia~LTRlen:526;CUT_BY:{hel}"] + [r[3] for r in rows[3:]]


def test_a_gene_nested_ltr_can_become_a_solo_that_keeps_its_eid():
    L = "Lt#LTR/Copia~LTRlen:30"
    seq = rnd(300, 9)
    rows = [("chr1", 0, 50, f"gene1;CUT_BY:{L}", "NA", "+", "e0.0"),
            ("chr1", 50, 150, f"{L};NESTED_IN:gene1", "ACGTA", "+", "e3.0"),
            ("chr1", 155, 200, f"gene1;CUT_BY:{L}", "NA", "+", "e0.0")]
    res = apply_one(rows, seq, {1}, solo_freq=100)
    assert named(res)[1] == (50, 80, f"{L}_SOLO;NESTED_IN:gene1", "e3.0")
    assert res["seq"] == seq[:80] + seq[150:]
    assert res["lines"] == ["Partial excision: chr1:50-150 reduced to chr1:50-80 (removed 70 bases)"]
    assert [f.category for f in tc.classify(res["feats"])] == [C.GENE_DISRUPTED, C.SOLO, C.GENE_DISRUPTED]


def test_only_intact_ltr_rts_long_enough_become_solos():
    L = "Lt#LTR/Copia~LTRlen:30"
    rows = [("chr1", 0, 100, L, "ACGTA", "+", "e1.0"),                      # a piece (two rows)
            ("chr1", 100, 150, "X#DNA/DTA", "AAA", "+", "e1.1"),
            ("chr1", 150, 250, L, "ACGTA", "+", "e1.0"),
            ("chr1", 300, 350, L, "ACGTT", "+", "e1.2"),                    # shorter than 2 x 30
            ("chr1", 400, 500, "D#DNA/DTA~LTRlen:30", "ACGTT", "+", "e1.3")]  # not an LTR-RT
    res = apply_one(rows, "A" * 600, {0, 3, 4}, solo_freq=100)
    assert named(res) == [(0, 50, "X#DNA/DTA", "e1.1"), (50, 150, "Lt_FRAG#LTR/Copia~LTRlen:30", "e1.0")]


def test_gene_pieces_side_by_side_join():
    # a legacy BED can hold gene pieces with nothing between them; they share the gene's
    # name, so they are one element and join
    rows = [("chr1", 0, 10, "gene9;CUT_BY:X#a/b", "NA", "+"),
            ("chr1", 10, 20, "gene9;CUT_BY:X#a/b", "NA", "+"),
            ("chr1", 30, 40, "T#DNA/DTA", "NA", "+")]
    res = apply_one(rows, "A" * 50, set())
    assert named(res) == [(0, 20, "gene9", "e0.0"), (30, 40, "T#DNA/DTA", "e0.1")]


# ---------------------------------------------------------------------------------
# Selection: one algorithm for every -m
# ---------------------------------------------------------------------------------

@pytest.mark.parametrize("m", [1, 2, 3])
def test_length_bias_is_genome_wide_for_every_m(tmp_path, m):
    short_seq, long_seq, rows = [], [], []
    at = 0
    for k in range(600):
        short_seq.append("C" * 100 + rnd(500, k))
        rows.append(("chrA", at + 100, at + 600, f"S{k}#DNA/DTA", "NA", "+"))
        at += 600
    at = 0
    for k in range(60):
        long_seq.append("C" * 100 + rnd(5000, 1000 + k))
        rows.append(("chrB", at + 100, at + 5100, f"L{k}#DNA/DTA", "NA", "+"))
        at += 5100
    fa, bed = write(tmp_path, {"chrA": "".join(short_seq), "chrB": "".join(long_seq)}, rows)
    out = run(tmp_path, "--genome", fa, "--bed", bed, "--output", "o", "--fix_ex", 25 / 666000,
              "--k", 10, "-m", m, "--no_fig", "--seed", 5)
    removed = [line for line in out.splitlines() if line.startswith("Full excision")]
    on_long = sum(1 for line in removed if "chrB:" in line)
    assert len(removed) >= 15 and on_long >= 0.95 * len(removed)


def _toy(tmp_path):
    t = new_truth(11, chroms=("chr1", "chr2", "chr3"))
    for _ in range(12):
        for c in ("chr1", "chr2", "chr3"):
            grow(t, c, 5)
    feats = t.bed_features()
    seqs = {c: t.seq[c] for c in ("chr1", "chr2", "chr3")}
    rows = [(f.chrom, f.start, f.end, f.name, f.tsd, f.strand, f.eid) for f in feats]
    fa, bed = write(tmp_path, seqs, rows)
    (tmp_path / "ratios.tsv").write_text("# class\tsuperfamily\tweight\tlen\ttransposition\n"
                                         "DNA\tDTA\t1\t0\tcutpaste\n")
    return fa, bed, sum(len(s) for s in seqs.values()), feats


def test_same_output_for_any_m_and_hash_seed(tmp_path):
    fa, bed, size, feats = _toy(tmp_path)
    assert any(len(tc.ChromParse([f for f in feats if f.chrom == c]).nest_groups()) > 0
               for c in ("chr1", "chr2", "chr3"))
    outs = []
    for m, hs in [(1, "0"), (2, "1"), (3, "0"), (1, "1")]:
        d = tmp_path / f"m{m}h{hs}"
        d.mkdir()
        stdout = run(d, "--genome", fa, "--bed", bed, "--output", "o", "--fix_ex", 30 / size,
                     "--soloLTR_freq", 50, "--k", 2, "-m", m, "--no_fig", "--seed", 9,
                     "--TE_ratio", tmp_path / "ratios.tsv", "--debt_out", "gen1_cutpaste_debt.tsv",
                     env={"PYTHONHASHSEED": hs})
        outs.append(((d / "o.fasta").read_bytes(), (d / "o.bed").read_bytes(),
                     (d / "gen1_cutpaste_debt.tsv").read_bytes(), stdout))
    assert all(o == outs[0] for o in outs[1:])
    n = int(next(x for x in outs[0][3].splitlines() if x.startswith("Selected")).split()[1])
    assert 20 <= n <= 45
    out_rows = rows_of(tmp_path / "m1h0" / "o.bed")
    assert {len(r) for r in out_rows} == {7}
    assert {r[6] for r in out_rows} <= {f.eid for f in feats}


def test_debt_goes_to_debt_out_or_the_default_sidecar(tmp_path):
    seq = rnd(500, 12)
    fa, bed = write(tmp_path, {"chr1": seq}, [("chr1", 100, 200, "T#DNA/DTA", "ACG", "+"),
                                              ("chr1", 300, 350, "U#DNA/DTT", "ACG", "+")])
    (tmp_path / "r.tsv").write_text("DNA\tDTA\t1\t0\tcutpaste\nDNA\tDTT\t1\t0\tcopypaste\n")
    out = run(tmp_path, "--genome", fa, "--bed", bed, "--output", "o", "--fix_ex", 1, "--no_fig",
              "--TE_ratio", "r.tsv", "--debt_out", "gen7_cutpaste_debt.tsv")
    assert (tmp_path / "gen7_cutpaste_debt.tsv").read_text() == "DNA\tDTA\t1\n"
    assert "-> gen7_cutpaste_debt.tsv (1 families)" in out
    assert not (tmp_path / "cutpaste_debt.tsv").exists()
    run(tmp_path, "--genome", fa, "--bed", bed, "--output", "o", "--fix_ex", 1, "--no_fig",
        "--TE_ratio", "r.tsv")
    assert (tmp_path / "cutpaste_debt.tsv").read_text() == "DNA\tDTA\t1\n"


def test_a_bad_ratios_row_is_a_one_line_error(tmp_path, monkeypatch):
    fa, bed = write(tmp_path, {"chr1": rnd(300, 16)}, [("chr1", 100, 200, "T#DNA/DTA", "ACG", "+")])
    def load(path):
        raise cutpaste_common.RatiosError(f"{path}:2: expected at least 5 columns")
    monkeypatch.setattr(tx._cc, "load_cutpaste_set", load)
    monkeypatch.chdir(tmp_path)
    with pytest.raises(SystemExit) as e:
        tx.main(["--genome", str(fa), "--bed", str(bed), "--output", "o", "--fix_ex", "1",
                 "--no_fig", "--TE_ratio", "r.tsv"])
    assert str(e.value.code) == "Error: r.tsv:2: expected at least 5 columns"
    assert not (tmp_path / "o.bed").exists()


# ---------------------------------------------------------------------------------
# Gene weights, header lines, seven columns
# ---------------------------------------------------------------------------------

def test_gene_weights_are_drawn_from_the_step_seed_when_no_file_exists(tmp_path):
    seq = rnd(1000, 13)
    rows = [("chr1", 100, 150, "gene2;CUT_BY:A#DNA/DTA", "NA", "+"),
            ("chr1", 150, 200, "A#DNA/DTA;NESTED_IN:gene2", "ACG", "+"),
            ("chr1", 203, 250, "gene2;CUT_BY:A#DNA/DTA", "NA", "+"),
            ("chr1", 600, 700, "gene10", "NA", "-")]
    fa, bed = write(tmp_path, {"chr1": seq}, rows)
    out = run(tmp_path, "--genome", fa, "--bed", bed, "--output", "o", "--no_fig", "--seed", 21,
              "--sigma", 0.5, "--rate", 1e-9)
    r = _rng.py_rng(21, _rng.EXCISE_GENE_WEIGHTS)
    want = {g: round(r.lognormvariate(0.25, 0.5), 4) for g in ("gene10", "gene2")}
    got = dict(line.split("\t") for line in (tmp_path / "gene_selection.tsv").read_text().splitlines())
    assert {g: float(w) for g, w in got.items()} == want
    assert f"Sum of disrupted gene weights: {want['gene2']:.4f}" in out
    # an existing file is used as it is
    (tmp_path / "gene_selection.tsv").write_text("gene2\t0.0\ngene10\t0.0\n")
    out = run(tmp_path, "--genome", fa, "--bed", bed, "--output", "o", "--no_fig", "--seed", 21)
    assert "Sum of disrupted gene weights: 0.0000" in out


def test_legacy_beds_are_written_with_element_ids(tmp_path):
    seq = rnd(400, 14)
    fa, _ = write(tmp_path, {"chr1": seq}, [])
    bed = tmp_path / "h.bed"
    bed.write_text("# chrom\tstart\tend\tname\ttsd\tstrand\n"
                   "chr1\t10\t60\tgene1\tNA\t+\n"
                   "chr1\t100\t200\tT#DNA/DTA\tACG\t+\tnew_TE\n"
                   "chr1\t250\t300\tY#DNA/DTA;CUT_BY:X#DNA/DTC\tACG\t+\n")
    out = run(tmp_path, "--genome", fa, "--bed", bed, "--output", "o", "--fix_ex", 1e-12, "--no_fig")
    assert rows_of(tmp_path / "o.bed") == [
        ["chr1", "10", "60", "gene1", "NA", "+", "e0.0"],
        ["chr1", "100", "200", "T#DNA/DTA", "ACG", "+", "e0.1"],
        ["chr1", "250", "300", "Y_FRAG#DNA/DTA;CUT_BY:X#DNA/DTC", "ACG", "+", "e0.2"]]
    assert "element IDs assigned from names" in out
    # an eid BED keeps its eids; columns after the seventh are not written
    bed.write_text("chr1\t10\t60\tgene1\tNA\t+\te0.4\tx\n")
    run(tmp_path, "--genome", fa, "--bed", bed, "--output", "o", "--fix_ex", 1e-12, "--no_fig")
    assert rows_of(tmp_path / "o.bed") == [["chr1", "10", "60", "gene1", "NA", "+", "e0.4"]]


def test_bad_bed_fails_with_file_and_line(tmp_path):
    fa, _ = write(tmp_path, {"chr1": "A" * 100}, [])
    bed = tmp_path / "b.bed"
    bed.write_text("chr1\t10\t60\tgene1\tNA\t+\nchr9\t1\t5\tT#DNA/DTA\tNA\t+\n")
    p = subprocess.run([sys.executable, "-m", "printe.TE_exciser", "--genome", fa, "--bed", bed,
                        "--output", "o", "--no_fig"], cwd=tmp_path, capture_output=True, text=True,
                       env=dict(os.environ, PYTHONPATH=SRC))
    assert p.returncode != 0 and "b.bed:2" in p.stderr and "chr9" in p.stderr


def test_overlapping_input_features_are_refused(tmp_path):
    fa, _ = write(tmp_path, {"chr1": "A" * 1000}, [])
    bed = tmp_path / "o.bed"
    bed.write_text("chr1\t100\t300\tA#DNA/DTA\tNA\t+\n"
                   "chr1\t200\t400\tB#DNA/DTA\tNA\t+\n")
    p = subprocess.run([sys.executable, "-m", "printe.TE_exciser", "--genome", fa, "--bed", bed,
                        "--output", "o", "--no_fig", "--fix_ex", "1"], cwd=tmp_path,
                       capture_output=True, text=True, env=dict(os.environ, PYTHONPATH=SRC))
    assert p.returncode != 0 and "o.bed:2" in p.stderr and "overlaps" in p.stderr
    assert not (tmp_path / "o.fasta").exists()


def test_debt_out_is_always_written(tmp_path):
    seq = rnd(500, 15)
    fa, bed = write(tmp_path, {"chr1": seq}, [("chr1", 100, 200, "T#DNA/DTA", "ACG", "+")])
    (tmp_path / "r.tsv").write_text("DNA\tDTA\t1\t0\tcopypaste\n")
    (tmp_path / "gen3_cutpaste_debt.tsv").write_text("DNA\tDTA\t4\n")       # stale
    run(tmp_path, "--genome", fa, "--bed", bed, "--output", "o", "--fix_ex", 1, "--no_fig",
        "--TE_ratio", "r.tsv", "--debt_out", "gen3_cutpaste_debt.tsv")
    assert (tmp_path / "gen3_cutpaste_debt.tsv").read_text() == ""
    run(tmp_path, "--genome", fa, "--bed", bed, "--output", "o", "--fix_ex", 1, "--no_fig",
        "--debt_out", "gen4_cutpaste_debt.tsv")
    assert (tmp_path / "gen4_cutpaste_debt.tsv").read_text() == ""


# ---------------------------------------------------------------------------------
# The deletion model against a reference that knows every piece's element
# ---------------------------------------------------------------------------------

class Scripted:
    def __init__(self, draws):
        self.draws = list(draws)

    def random(self):
        return self.draws.pop(0)


def _scripted_step(t, chrom, dels, solos):
    """The exciser's step on chrom with the reference's choices; then the reference's."""
    feats, recs = t.bed_features(chrom), t.features(chrom)
    seq_before = t.seq[chrom]
    cp = tc.ChromParse(feats)
    sel = [k for k, r in enumerate(recs) if r["pid"] in dels | solos]
    draws = []                    # the exciser draws once per eligible pick, in row order
    for k in sorted(sel, key=lambda k: cp.rank[k]):
        nm = feats[k].parsed
        if (cp.categories[k] is C.INTACT and nm.family and nm.family[0] == "LTR"
                and nm.ltr_len and feats[k].length >= 2 * nm.ltr_len):
            draws.append(0.0 if recs[k]["pid"] in solos else 0.99)
    res = tx.apply_deletions(chrom, seq_before, cp, sel, 50.0, Scripted(draws))
    t.delete(chrom, dels, solos)
    return feats, seq_before, res


def test_deletions_match_the_reference_model_exactly():
    """Seeds 0-59, 15 steps on two chromosomes each: every step gives the reference model's
    BED rows (coordinates, names, TSDs, strands, eids), genome and categories, with no
    exceptions."""
    steps, joins, frags = 0, 0, 0
    for seed in range(60):
        t = new_truth(seed)
        for rnd_ in range(15):
            t.start_step(rnd_ + 1)
            for chrom in ("chr1", "chr2"):
                grow(t, chrom, 6)
                dels, solos = pick(t, chrom, 4)
                _feats, _seq, res = _scripted_step(t, chrom, dels, solos)
                want = [f.bed7() for f in t.bed_features(chrom)]
                assert [f.bed7() for f in res["feats"]] == want, (seed, rnd_, chrom)
                assert res["seq"] == t.seq[chrom], (seed, rnd_, chrom)
                assert [f.category for f in tc.classify(res["feats"])] == \
                    [t.category(r) for r in t.features(chrom)]
                steps += 1
                joins += sum(line.startswith("Excision (nest group") for line in res["lines"])
                frags += sum("_FRAG" in w.split("\t")[3].split(";")[0] for w in want)
    assert steps == 1800 and joins > 300 and frags > 3000


def check_kept_bases(in_seq, in_feats, out_seq, out_feats, cuts):
    """Every output row is input rows of one element (same eid) with what lay between them
    minus the removed intervals: it starts where an input row of its element starts and
    ends where an input row of its element ends (a new solo: LTRlen bases after its start),
    and holds exactly those input bases. Every input row that was not removed lies in an
    output row of its element."""
    cuts = sorted(cuts)
    at_start = {(f.eid, f.start): f for f in in_feats}
    ends = {(f.eid, f.end) for f in in_feats}

    def to_input(x):
        """Input position of output base x."""
        removed = 0
        for a, b in cuts:
            if a - removed > x:
                break
            removed += b - a
        return x + removed

    def kept(a, b):
        parts, p = [], a
        for s, e in cuts:
            if e <= p or s >= b:
                continue
            parts.append(in_seq[p:max(p, s)])
            p = max(p, e)
        parts.append(in_seq[p:b])
        return "".join(parts)

    spans = []
    for o in out_feats:
        a, b = to_input(o.start), to_input(o.end - 1) + 1
        assert (o.eid, a) in at_start, f"{o.bed7()} starts at input {a}, no row of {o.eid} starts there"
        f = at_start[(o.eid, a)]
        if o.parsed.is_solo and not f.parsed.is_solo:
            assert b - a == o.length == f.parsed.ltr_len, o.bed7()
        else:
            assert (o.eid, b) in ends, f"{o.bed7()} ends at input {b}, no row of {o.eid} ends there"
        assert out_seq[o.start:o.end] == kept(a, b), o.bed7()
        spans.append((o.eid, a, b))
    removed = set(cuts)
    for f in in_feats:
        if (f.start, f.end) in removed:
            continue
        end = f.start + f.parsed.ltr_len if (f.start + (f.parsed.ltr_len or 0), f.end) in removed else f.end
        assert any(e == f.eid and a <= f.start and end <= b for e, a, b in spans), f.bed7()


def test_every_kept_feature_keeps_its_bases():
    for seed in range(20, 36):
        t = new_truth(seed)
        for rnd_ in range(12):
            t.start_step(rnd_ + 1)
            for chrom in ("chr1", "chr2"):
                grow(t, chrom, 6)
                dels, solos = pick(t, chrom, 4)
                feats, recs = t.bed_features(chrom), t.features(chrom)
                cp = tc.ChromParse(feats)
                sel = [k for k, r in enumerate(recs) if r["pid"] in dels | solos]
                res = tx.apply_deletions(chrom, t.seq[chrom], cp, sel, 50.0, random.Random(seed))
                check_kept_bases(t.seq[chrom], feats, res["seq"], res["feats"], res["cuts"])
                t.delete(chrom, dels, solos)


def test_the_base_check_catches_a_row_one_base_short():
    # the check above must fail when any output row is one base short at either end
    t = new_truth(3)
    t.start_step(1)
    grow(t, "chr1", 30)
    dels, solos = pick(t, "chr1", 8)
    feats, seq, res = _scripted_step(t, "chr1", dels, solos)
    check_kept_bases(seq, feats, res["seq"], res["feats"], res["cuts"])
    assert any(f.length > 1 for f in res["feats"])
    for k, o in enumerate(res["feats"]):
        if o.length < 2:
            continue
        for start, end in ((o.start, o.end - 1), (o.start + 1, o.end)):
            bad = list(res["feats"])
            bad[k] = tc.Feature(o.chrom, start, end, o.name, o.tsd, o.strand, eid=o.eid)
            with pytest.raises(AssertionError):
                check_kept_bases(seq, feats, res["seq"], bad, res["cuts"])


# ---------------------------------------------------------------------------------
# Legacy input: links the names cannot make certain are never joined
# ---------------------------------------------------------------------------------

def _self_nested_helitrons(copies, seed=1):
    """Same-family Helitron copies (TSD NA, '+'), each cut by a DNA TE and then (right piece) by
    a same-family Helitron, some with a whole copy beside them; one copy per 200 bp."""
    H, D = "Hel#DNA/Helitron", "D#DNA/DTA"
    r = random.Random(seed)
    rows, at = [], 0
    for _ in range(copies):
        rows += [(at, at + 20, f"{H};CUT_BY:{D}", "NA", "+"),
                 (at + 20, at + 40, f"{D};NESTED_IN:{H}", "ACGTA", "+"),
                 (at + 45, at + 55, f"{H};CUT_BY:{D};CUT_BY:{H}", "NA", "+"),
                 (at + 55, at + 75, f"{H};NESTED_IN:{H};CUT_BY:{D}", "NA", "+"),
                 (at + 75, at + 85, f"{H};CUT_BY:{D};CUT_BY:{H}", "NA", "+")]
        if r.random() < 0.3:
            rows.append((at + 85, at + 105, H, "NA", "+"))
        at += 200
    return [("chr1",) + x for x in rows]


def test_a_legacy_bed_never_joins_pieces_of_two_copies(capsys):
    rows = _self_nested_helitrons(20)
    cp = tc.ChromParse(to_feats(rows))
    assert "local nesting structure determines the partner" in capsys.readouterr().err
    # copy 6's left piece and its cutter go: copy 5's right piece must not join copy 6's
    sel = [k for k, r in enumerate(rows) if r[1] in (1200, 1220)]
    res = tx.apply_deletions("chr1", "A" * (rows[-1][2] + 50), cp, sel, 0.0, Always())
    for line in res["lines"]:
        if line.startswith("Excision (nest group"):
            a, b = map(int, line.split("chr1:")[1].split()[0].split("-"))
            assert a // 200 == (b - 1) // 200, line
    for k, r in enumerate(rows):
        assert all(rows[j][1] // 200 == r[1] // 200 for j in cp.siblings(k))


def test_pieces_the_old_exciser_left_side_by_side_heal_whole():
    # Ale cut by Bianca (deleted without a join by 1.0.4), then by Ivana (row 1)
    from tests.unit.test_te_classify import ADJACENT
    seq = rnd(9700, 17)
    res = apply_one(ADJACENT, seq, {1}, chrom="chr3")
    out = res["feats"]
    assert [(f.start, f.end) for f in out] == [(100, 9577 - 4523)]
    assert out[0].name == ADJACENT[0][3].split(";")[0] and out[0].eid == "e0.0"
    assert tc.classify(out)[0].category is C.INTACT
    assert res["seq"][100:9577 - 4523] == seq[100:1365] + seq[5888:9577]
    assert res["lines"][1:] == ["Excision (nest group consolidation): chr3:100-9058 joined after "
                                "removing the features between them",
                                "Excision (nest group consolidation): chr3:100-9577 joined "
                                "side-by-side pieces of one element"]
    # with nothing deleted the two pieces side by side join at once; no row is ever INTACT
    # without both ends of the element
    res = apply_one(ADJACENT, seq, set(), chrom="chr3")
    assert [(f.start, f.end, f.eid) for f in res["feats"]] == [(100, 1365, "e0.0"), (1365, 5888, "e0.1"),
                                                             (5893, 9577, "e0.0")]
    assert [f.category for f in tc.classify(res["feats"])] == [C.FRAGMENT, C.INTACT, C.FRAGMENT]
    assert res["lines"] == ["Excision (nest group consolidation): chr3:5893-9577 joined side-by-side "
                            "pieces of one element"]


def test_rows_that_share_an_eid_but_disagree_are_never_joined():
    rows = [("chr1", 0, 10, "gene3", "NA", "+", "e0.1"),
            ("chr1", 10, 20, "X#DNA/DTA", "AAA", "+", "e1.0"),
            ("chr1", 25, 30, "Y#DNA/DTA", "AAA", "+", "e0.1"),
            ("chr1", 40, 50, "Z#DNA/DTT", "CCC", "-", "e2.0"),
            ("chr1", 55, 60, "Z#DNA/DTT", "CCA", "-", "e2.0")]
    res = apply_one(rows, "A" * 70, {1})
    assert [(f.start, f.end, f.name) for f in res["feats"]] == [(0, 10, "gene3"), (15, 20, "Y#DNA/DTA"),
                                                               (30, 40, "Z#DNA/DTT"), (45, 50, "Z#DNA/DTT")]


def _fragments_and_two_sizes(tmp_path):
    """600 fragments of 500 bp (chrF), 30 whole TEs of 1 kb (chrA) and 30 of 5 kb (chrB).
    The 95th percentile of all rows is 1 kb, so a scale taken from the rows would give the 1
    and 5 kb TEs the same top weight; a library of 5 kb elements tells them apart."""
    chroms, rows = {}, []
    for chrom, n, size, name in (("chrF", 600, 500, "F{}_FRAG"), ("chrA", 30, 1000, "A{}"),
                                 ("chrB", 30, 5000, "B{}")):
        seq, at = [], 0
        for k in range(n):
            seq.append("C" * 100 + rnd(size, {"chrF": 0, "chrA": 10000, "chrB": 20000}[chrom] + k))
            rows.append((chrom, at + 100, at + 100 + size, name.format(k) + "#DNA/DTA", "NA", "+"))
            at += 100 + size
        chroms[chrom] = "".join(seq)
    fa, bed = write(tmp_path, chroms, rows)
    lib = tmp_path / "lib.fa"
    lib.write_text("".join(f">L{k}#DNA/DTA\n{rnd(5000, k)}\n" for k in range(5)))
    return fa, bed, lib, sum(len(s) for s in chroms.values())


def test_length_bias_is_measured_against_the_library_not_the_fragments(tmp_path):
    fa, bed, lib, size = _fragments_and_two_sizes(tmp_path)
    out = run(tmp_path, "--genome", fa, "--bed", bed, "--output", "o", "--fix_ex", 20 / size,
              "--k", 10, "--length_scale_lib", lib, "--no_fig", "--seed", 3)
    assert f"5000 bp (95th percentile of {lib})" in out
    removed = [line for line in out.splitlines() if line.startswith("Full excision")]
    assert len(removed) >= 10
    assert sum("chrB:" in line for line in removed) >= 0.9 * len(removed)


def test_without_a_library_the_scale_ignores_fragments_and_solos(tmp_path):
    fa, bed, _lib, size = _fragments_and_two_sizes(tmp_path)
    out = run(tmp_path, "--genome", fa, "--bed", bed, "--output", "o", "--fix_ex", 20 / size,
              "--k", 10, "--no_fig", "--seed", 3)
    assert "5000 bp (95th percentile of the whole TEs in the BED)" in out


def test_printe_passes_its_library_as_the_length_scale_and_defaults_to_k1():
    text = (Path(SRC).parent / "PrinTE.sh").read_text()
    assert '--k ${k} --length_scale_lib $(q "$clean_lib")' in text
    assert 'k="${k:-1}"' in text and "(default: 1; 0 = off)" in text
