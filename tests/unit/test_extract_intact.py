"""Library rebuild (extract_intact_TEs), dating input (extract_intact_LTR) and the size
estimator: every one of them reads intact TEs through printe.te_classify."""

import os
import random
import subprocess
import sys
import time
from pathlib import Path

import pytest

from printe import estimate_genome_size as eg

SRC = str(Path(__file__).resolve().parents[2] / "src")
HEL = "TE_00016449#DNA/Helitron"
HOST = "Os3418#LTR/Copia~LTRlen:20"


def run(module, cwd, *args):
    return subprocess.run([sys.executable, "-m", f"printe.{module}", *map(str, args)], cwd=cwd,
                          capture_output=True, text=True, env=dict(os.environ, PYTHONPATH=SRC))


def rnd(n, seed):
    r = random.Random(seed)
    return "".join(r.choice("ACGT") for _ in range(n))


def fasta_records(path):
    out, name = {}, None
    for line in Path(path).read_text().splitlines():
        if line.startswith(">"):
            name = line[1:]
            out[name] = out.get(name, [])
            out[name].append("")
        elif name:
            out[name][-1] += line
    return out


def genome_with(tmp_path, rows, lengths):
    fa = tmp_path / "g.fa"
    fa.write_text("".join(f">{c}\n{rnd(n, k)}\n" for k, (c, n) in enumerate(lengths.items())))
    bed = tmp_path / "g.bed"
    bed.write_text("".join("\t".join(map(str, r)) + "\n" for r in rows))
    return fa, bed


def host_with_nested(chrom, at, tsd):
    return [(chrom, at, at + 50, f"{HOST};CUT_BY:{HEL}", tsd, "+"),
            (chrom, at + 50, at + 90, f"{HEL};NESTED_IN:{HOST}", "NA", "+"),
            (chrom, at + 90, at + 150, f"{HOST};CUT_BY:{HEL}", tsd, "+")]


def test_library_holds_exactly_the_intact_tes(tmp_path):
    rows = (host_with_nested("chr1", 100, "ACGTA") + host_with_nested("chr1", 400, "TTGCA")
            + [("chr1", 700, 780, "gene1", "NA", "+"),
               ("chr1", 800, 860, "eugene_AC200048_6717#LTR/Gypsy~LTRlen:20", "GGATC", "-"),
               ("chr1", 900, 920, "E#LTR/Copia~LTRlen:20_SOLO", "CCATG", "+"),
               ("chr1", 950, 990, "F_FRAG#DNA/DTA", "AAT", "+")]
            + host_with_nested("chr2", 100, "GGTTA"))
    fa, bed = genome_with(tmp_path, rows, {"chr1": 1200, "chr2": 400})
    p = run("extract_intact_TEs", tmp_path, "--bed", bed, "--genome", fa, "--out_fasta", "lib.fa")
    assert p.returncode == 0, p.stderr
    recs = fasta_records(tmp_path / "lib.fa")
    assert sorted((h, len(v)) for h, v in recs.items()) == [
        (HEL, 3), ("eugene_AC200048_6717#LTR/Gypsy~LTRlen:20", 1)]
    seq = recs["eugene_AC200048_6717#LTR/Gypsy~LTRlen:20"][0]
    assert len(seq) == 60 and seq[:20] == seq[-20:]           # 3' LTR made a copy of the 5'


def test_library_dating_input_and_size_estimator_read_element_ids(tmp_path):
    # rows 0 and 2 share an eid: two pieces of one A, not two intact copies
    A = "A#LTR/Copia~LTRlen:20"
    rows = [("chr1", 0, 60, A, "ACGTA", "+", "e0.0"),
            ("chr1", 60, 100, "B#DNA/DTA", "AAT", "+", "e1.0"),
            ("chr1", 103, 160, A, "ACGTA", "+", "e0.0"),
            ("chr1", 200, 280, A, "TTTTT", "-", "e2.0"),
            ("chr1", 300, 380, "gene1", "NA", "+", "e0.1")]
    fa, bed = genome_with(tmp_path, rows, {"chr1": 400})
    p = run("extract_intact_TEs", tmp_path, "--bed", bed, "--genome", fa, "--out_fasta", "lib.fa")
    assert p.returncode == 0, p.stderr
    assert sorted((h, len(v)) for h, v in fasta_records(tmp_path / "lib.fa").items()) == \
        [(A, 1), ("B#DNA/DTA", 1)]
    p = run("extract_intact_LTR", tmp_path, "--bed", bed, "--genome", fa, "--out_fasta", "ltr.fa")
    assert p.returncode == 0, p.stderr
    assert (tmp_path / "ltr.fa.key.tsv").read_text().splitlines() == [f"1\t{A}"]
    assert [e["solo_qualifies"] for e in eg.parse_bed_elements(bed)] == [False, False, False, True]


def test_empty_library_is_written_with_a_warning(tmp_path):
    rows = [("chr1", 10, 80, "gene1", "NA", "+"), ("chr1", 100, 150, "F_FRAG#DNA/DTA", "AAT", "+")]
    fa, bed = genome_with(tmp_path, rows, {"chr1": 300})
    guide = tmp_path / "guide.fa"
    guide.write_text(">A#DNA/DTA\n" + "A" * 50 + "\n>B#DNA/DTA\n" + "A" * 80 + "\n")
    p = run("extract_intact_TEs", tmp_path, "--bed", bed, "--genome", fa, "--out_fasta", "lib.fa",
            "--weight_by", guide, "--exclude_missing_ltr_len", "--exclude_truncated", "--seed", 3)
    assert p.returncode == 0, p.stderr
    assert (tmp_path / "lib.fa").read_text() == ""
    assert "warning" in p.stderr.lower() and "empty" in p.stderr.lower()


@pytest.mark.parametrize("lib_rows,guide_lengths", [
    ([("chr1", 100, 160, "A#DNA/DTA", "AAT", "+")], [50, 80]),              # one entry
    ([("chr1", 100, 160, "A#DNA/DTA", "AAT", "+"),
      ("chr1", 200, 260, "B#DNA/DTA", "CCT", "+")], [50, 80]),              # equal lengths
    ([("chr1", 100, 160, "A#DNA/DTA", "AAT", "+"),
      ("chr1", 200, 280, "B#DNA/DTA", "CCT", "+")], [60, 60]),              # flat guide
])
def test_resampling_is_skipped_when_a_density_cannot_be_estimated(tmp_path, lib_rows, guide_lengths):
    fa, bed = genome_with(tmp_path, lib_rows, {"chr1": 400})
    guide = tmp_path / "guide.fa"
    guide.write_text("".join(f">G{k}#DNA/DTA\n{'A' * n}\n" for k, n in enumerate(guide_lengths)))
    p = run("extract_intact_TEs", tmp_path, "--bed", bed, "--genome", fa, "--out_fasta", "lib.fa",
            "--weight_by", guide, "--seed", 3)
    assert p.returncode == 0, p.stderr
    assert sorted(fasta_records(tmp_path / "lib.fa")) == sorted(r[3] for r in lib_rows)
    assert "not resampled" in p.stderr


def _resample_case(tmp_path):
    rows, at = [], 100
    for k in range(30):
        n = 40 + 7 * k
        rows.append(("chr1", at, at + n, f"T{k}#DNA/DTA", "ACGT", "+"))
        at += n + 20
    fa, bed = genome_with(tmp_path, rows, {"chr1": at + 100})
    guide = tmp_path / "guide.fa"
    guide.write_text("".join(f">G{k}#DNA/DTA\n{'A' * (150 + 13 * k)}\n" for k in range(20)))
    return fa, bed, guide


def test_resampling_follows_the_step_seed(tmp_path):
    fa, bed, guide = _resample_case(tmp_path)

    def lib(seed, name):
        p = run("extract_intact_TEs", tmp_path, "--bed", bed, "--genome", fa, "--out_fasta", name,
                "--weight_by", guide, "--seed", seed)
        assert p.returncode == 0, p.stderr
        return (tmp_path / name).read_text()
    a, b = lib(5, "a.fa"), lib(5, "b.fa")
    assert a == b
    assert any(lib(s, f"s{s}.fa") != a for s in (6, 7, 8, 9))


def test_exclude_truncated_reports_on_stdout(tmp_path):
    fa, bed, guide = _resample_case(tmp_path)
    p = run("extract_intact_TEs", tmp_path, "--bed", bed, "--genome", fa, "--out_fasta", "l.fa",
            "--weight_by", guide, "--exclude_truncated", "--seed", 1)
    assert p.returncode == 0, p.stderr
    assert "exclude_truncated: removed" in p.stdout and "exclude_truncated" not in p.stderr


def test_extract_intact_ltr_sends_only_intact_ltr_rts(tmp_path):
    # a nested LTR-RT cut in two whose pieces lie over 100 rows apart is not intact
    L, W = "Lt#LTR/Gypsy~LTRlen:20", "W#DNA/Helitron"
    rows = [("chr1", 0, 30, f"{L};NESTED_IN:{HOST};CUT_BY:{W}", "ACGTA", "+"),
            ("chr1", 30, 90, f"{W};NESTED_IN:{L};NESTED_IN:{HOST}", "NA", "+")]
    at = 100
    for k in range(105):
        rows.append(("chr1", at, at + 10, f"D{k}#DNA/DTA", "AAT", "+"))
        at += 15
    rows += [("chr1", at, at + 40, f"{L};NESTED_IN:{HOST};CUT_BY:{W}", "ACGTA", "+"),
             ("chr1", at + 100, at + 180, "Ok#LTR/Copia~LTRlen:20", "CCCCC", "+"),
             ("chr1", at + 200, at + 300, "gene1", "NA", "+")]
    fa, bed = genome_with(tmp_path, rows, {"chr1": at + 400})
    p = run("extract_intact_LTR", tmp_path, "--bed", bed, "--genome", fa, "--out_fasta", "ltr.fa")
    assert p.returncode == 0, p.stderr
    key = (tmp_path / "ltr.fa.key.tsv").read_text().splitlines()
    assert key == ["1\tOk#LTR/Copia~LTRlen:20"]


def test_size_estimator_reads_tes_through_the_classifier(tmp_path):
    L, W = "Lt#LTR/Gypsy~LTRlen:20", "W#DNA/Helitron"
    bed = tmp_path / "s.bed"
    bed.write_text("\n".join([
        "\t".join(["chr1", "0", "30", f"{L};CUT_BY:{W}", "ACGTA", "+"]),
        "\t".join(["chr1", "30", "90", f"{W};NESTED_IN:{L}", "NA", "+"]),
        "\t".join(["chr1", "95", "120", f"{L};CUT_BY:{W}", "ACGTA", "+"]),
        "\t".join(["chr1", "200", "230", L, "GGGGG", "+"]),           # shorter than 2 x LTRlen
        "\t".join(["chr1", "300", "400", L, "TTTTT", "+"]),
        "\t".join(["chr1", "500", "600", "gene1", "NA", "+"]),
    ]) + "\n")
    els = eg.parse_bed_elements(bed)
    assert [e["length"] for e in els] == [30, 60, 25, 30, 100]
    assert [e["solo_qualifies"] for e in els] == [False, False, False, False, True]
    assert [e["tsd_len"] for e in els] == [5, 0, 5, 5, 5]


@pytest.mark.filterwarnings("ignore:The global interpreter lock:RuntimeWarning")
def test_genome_size_ignores_a_stale_fai(tmp_path):
    fa = tmp_path / "g.fa"
    fa.write_text(">c1\n" + "A" * 120 + "\n>c2\n" + "C" * 80 + "\n")
    fai = tmp_path / "g.fa.fai"
    fai.write_text("c1\t50\t4\t50\t51\n")                       # from an earlier, shorter genome
    old = time.time() - 3600
    os.utime(fai, (old, old))
    assert eg.genome_size_bp(fa) == 200
    fai2 = tmp_path / "g.fa.fai"
    assert eg.genome_size_bp(fa) == 200 and fai2.exists()


@pytest.mark.filterwarnings("ignore:The global interpreter lock:RuntimeWarning")
def test_a_stale_fai_is_ignored_not_deleted(tmp_path):
    d = tmp_path / "ref"
    d.mkdir()
    fa = d / "g.fa"
    fa.write_text(">c1\n" + "A" * 120 + "\n>c2\n" + "C" * 80 + "\n")
    fai = d / "g.fa.fai"
    fai.write_text("c1\t50\t4\t50\t51\n")
    old = time.time() - 3600
    os.utime(fai, (old, old))
    d.chmod(0o555)                      # a read-only reference directory
    try:
        assert eg.genome_size_bp(fa) == 200
        assert fai.read_text() == "c1\t50\t4\t50\t51\n"
    finally:
        d.chmod(0o755)


def test_size_estimator_reports_a_bad_bed_in_one_line(tmp_path):
    fa = tmp_path / "g.fa"
    fa.write_text(">c1\n" + "A" * 100 + "\n")
    bed = tmp_path / "b.bed"
    bed.write_text("c1\t50\t10\tT#DNA/DTA\tNA\t+\n")
    lib = tmp_path / "l.fa"
    lib.write_text(">T#DNA/DTA\n" + "A" * 50 + "\n")
    rat = tmp_path / "r.tsv"
    rat.write_text("DNA\tDTA\t1\n")
    p = run("estimate_genome_size", tmp_path, "--fasta", fa, "--bed", bed, "--lib", lib,
            "--ratios", rat, "--ins", 1e-6, "--del", 1e-6, "--step", 10, "--ge", 20)
    assert p.returncode != 0 and "b.bed:1:" in p.stderr and "Traceback" not in p.stderr
