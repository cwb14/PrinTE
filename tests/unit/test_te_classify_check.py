"""te_classify's check of a starting genome (python -m printe.te_classify check): its BED
read strictly, every row on a sequence of its FASTA and inside it, and no two rows
overlapping. The first problem is reported with the file and line the user gave. BED
coordinates are 0-based, half-open."""

import gzip
import os
import subprocess
import sys

import pytest

from printe import te_classify as tc

# chr1 is 200 bp, chr2 120 bp
FASTA = ">chr1 the first sequence\n" + "ACGT" * 25 + "\n" + "ACGT" * 25 + "\n>chr2\n" + "A" * 120 + "\n"
GOOD = [
    ("chr1", 0, 30, "gene1", "NA", "+"),
    ("chr1", 30, 80, "Copia1#LTR/Copia~LTRlen:10", "ACGTA", "+"),
    ("chr1", 85, 120, "hAT1#DNA/hAT", "TTAG", "-"),
    ("chr2", 10, 120, "gene2", "NA", "-"),
]


def write(path, rows, fasta=FASTA):
    path.with_suffix(".fa").write_text(fasta)
    path.write_text("".join("\t".join(map(str, r)) + "\n" for r in rows))
    return path, path.with_suffix(".fa")


def problem(bed, fasta):
    with pytest.raises(ValueError) as e:
        tc.check_start(str(bed), str(fasta))
    return str(e.value)


def test_a_bed_that_fits_its_fasta_passes(tmp_path):
    bed, fa = write(tmp_path / "start.bed", GOOD)
    assert tc.check_start(str(bed), str(fa)) == (4, 2)


def test_rows_may_touch_but_not_overlap(tmp_path):
    # [0, 30) and [30, 80) share no base; [30, 81) and [80, 90) share base 80
    bed, fa = write(tmp_path / "start.bed", GOOD[:2] + [("chr1", 80, 90, "x#DNA/hAT", "NA", "+")])
    assert tc.check_start(str(bed), str(fa)) == (3, 2)
    rows = GOOD[:1] + [("chr1", 30, 81, "Copia1#LTR/Copia~LTRlen:10", "ACGTA", "+"),
                       ("chr1", 80, 90, "x#DNA/hAT", "NA", "+")]
    bed, fa = write(tmp_path / "start.bed", rows)
    msg = problem(bed, fa)
    assert msg.startswith(f"{bed}:3: chr1:80-90 x#DNA/hAT overlaps chr1:30-81 "
                          f"Copia1#LTR/Copia~LTRlen:10 (line 2); PrinTE features must not overlap"), msg
    assert "0-based" in msg and msg.count("\n") == 0, msg


def test_a_te_inside_a_gene_is_refused_with_how_to_write_it(tmp_path):
    rows = GOOD + [("chr2", 50, 60, "inner#DNA/Helitron", "NA", "+")]
    bed, fa = write(tmp_path / "start.bed", rows)
    msg = problem(bed, fa)
    assert msg.startswith(f"{bed}:5: chr2:50-60 inner#DNA/Helitron overlaps chr2:10-120 gene2 "
                          "(line 4); PrinTE features must not overlap"), msg
    assert "a TE inside a gene as a gene row before the TE and one after it" in msg, msg


def test_a_chromosome_missing_from_the_fasta_is_named(tmp_path):
    rows = GOOD[:3] + [("chrX", 10, 20, "gene2", "NA", "-")]
    bed, fa = write(tmp_path / "start.bed", rows)
    assert problem(bed, fa) == f"{bed}:4: chromosome 'chrX' is not in {fa} (chr1, chr2)"


def test_a_row_past_the_end_of_its_sequence_is_named(tmp_path):
    rows = GOOD[:3] + [("chr2", 10, 121, "gene2", "NA", "-")]
    bed, fa = write(tmp_path / "start.bed", rows)
    assert problem(bed, fa) == f"{bed}:4: chr2:10-121 runs past the end of chr2 (120 bp in {fa})"


def test_the_first_problem_in_the_file_is_reported(tmp_path):
    # Lines 2 and 3 overlap, and so do lines 1 and 4. Sorted by position, 1 and 4 come
    # first; in the file, the overlap of 2 and 3 is complete first, at line 3.
    rows = [("chr1", 0, 100, "a#DNA/hAT", "NA", "+"), ("chr2", 50, 60, "b#DNA/hAT", "NA", "+"),
            ("chr2", 55, 58, "c#DNA/hAT", "NA", "+"), ("chr1", 50, 60, "d#DNA/hAT", "NA", "+")]
    bed, fa = write(tmp_path / "start.bed", rows)
    assert problem(bed, fa).startswith(f"{bed}:3: chr2:55-58 c#DNA/hAT overlaps chr2:50-60 b#DNA/hAT (line 2)")
    # a row on no sequence before that line comes first; one after it does not
    bed, fa = write(tmp_path / "start.bed", rows[:2] + [("chrX", 1, 2, "e#DNA/hAT", "NA", "+")] + rows[2:])
    assert problem(bed, fa).startswith(f"{bed}:3: chromosome 'chrX'")
    bed, fa = write(tmp_path / "start.bed", rows + [("chrX", 1, 2, "e#DNA/hAT", "NA", "+")])
    assert problem(bed, fa).startswith(f"{bed}:3: chr2:55-58")


def test_a_malformed_row_is_reported_as_read_bed_reports_it(tmp_path):
    bed, fa = write(tmp_path / "start.bed", GOOD[:2] + [("chr1", 120, 85, "hAT1#DNA/hAT", "TTAG", "-")])
    assert problem(bed, fa).startswith(f"{bed}:3: need 0 <= start < end")


def test_gzipped_files_are_read_and_named_as_given(tmp_path):
    bed, fa = write(tmp_path / "start.bed", GOOD + [("chr3", 1, 2, "x#DNA/hAT", "NA", "+")])
    for p in (bed, fa):
        with gzip.open(f"{p}.gz", "wb") as fh:
            fh.write(p.read_bytes())
    assert problem(f"{bed}.gz", f"{fa}.gz") == (f"{bed}.gz:5: chromosome 'chr3' is not in "
                                                f"{fa}.gz (chr1, chr2)")


@pytest.mark.parametrize("fasta, message", [
    (">chr1\nACGT\n>chr2\nAC\n>chr1 again\nA\n", ":5: sequence name 'chr1' appears twice (also on line 1)"),
    (">chr1\nACGT\n> \nAC\n", ":3: a header without a sequence name"),
    ("", ": no sequences"),
], ids=["duplicate", "no_name", "empty"])
def test_a_fasta_the_run_could_not_read_is_named(tmp_path, fasta, message):
    bed, fa = write(tmp_path / "start.bed", [], fasta=fasta)
    assert problem(bed, fa) == f"{fa}{message}"


def test_a_corrupt_gzip_is_named(tmp_path):
    bed, _fa = write(tmp_path / "start.bed", GOOD)
    bad = tmp_path / "start.fa.gz"
    bad.write_bytes(b"\x1f\x8b\x08\x00not really gzip data")
    msg = problem(bed, bad)
    assert msg.startswith(f"{bad}: cannot decompress it"), msg


def test_the_command_reports_the_first_problem_in_one_line(tmp_path):
    bed, fa = write(tmp_path / "start.bed", GOOD + [("chr2", 50, 60, "inner#DNA/Helitron", "NA", "+")])
    p = subprocess.run([sys.executable, "-m", "printe.te_classify", "check", "--bed", "start.bed",
                        "--fasta", "start.fa"], cwd=tmp_path, capture_output=True, text=True)
    assert p.returncode == 1
    assert p.stderr.startswith("Error: start.bed:5: chr2:50-60 inner#DNA/Helitron overlaps"), p.stderr
    assert p.stderr.count("\n") == 1, p.stderr
    write(tmp_path / "start.bed", GOOD)
    p = subprocess.run([sys.executable, "-m", "printe.te_classify", "check", "--bed", "start.bed",
                        "--fasta", "start.fa"], cwd=tmp_path, capture_output=True, text=True)
    assert p.returncode == 0 and p.stderr == "", p.stderr
    assert p.stdout == "start.bed: 4 rows, on 2 sequences of start.fa, none overlapping\n", p.stdout


# ---- rows PrinTE accepts but would silently leave out ----------------------------------

ODD = GOOD[:3] + [
    ("chr1", 120, 140, "myFoo_1#LTR/Foo~LTRlen:5", "ACGTA", "+"),   # superfamily not in the ratios
    ("chr1", 140, 160, "noLen#LTR/Copia", "ACGTA", "-"),           # LTR-RT without ~LTRlen
    ("chr1", 160, 170, "bit_FRAG#LTR/Copia", "NA", "+"),           # fragments need no ~LTRlen
    ("chr1", 170, 180, "old#LTR/Copia~LTRlen:5_SOLO", "NA", "+"),  # a solo LTR as PrinTE names it
    ("chr1", 180, 200, "myFoo_2#LTR/Foo", "ACGTA", "+"),           # both
] + GOOD[3:]


def check(tmp_path, *extra):
    return subprocess.run([sys.executable, "-m", "printe.te_classify", "check", "--bed", "start.bed",
                           "--fasta", "start.fa", *extra], cwd=tmp_path, capture_output=True,
                          text=True)


def test_rows_the_ratios_lack_and_ltr_rts_without_ltrlen_warn_once_per_kind(tmp_path):
    write(tmp_path / "start.bed", ODD)
    (tmp_path / "r.tsv").write_text("# class\tsuperfamily\tintact\tfrag\nLTR\tCopia\t1\t1\n"
                                    "DNA\thAT\t1\t1\n")
    p = check(tmp_path, "--ratios", "r.tsv")
    assert p.returncode == 0, p.stderr
    assert p.stdout == "start.bed: 9 rows, on 2 sequences of start.fa, none overlapping\n", p.stdout
    warns = p.stderr.splitlines()
    assert len(warns) == 2 and all(w.startswith("Warning: start.bed: ") for w in warns), p.stderr
    fam, ltr = warns
    assert "2 TE rows" in fam and "LTR/Foo" in fam and "r.tsv" in fam, fam
    assert "line 4: myFoo_1#LTR/Foo~LTRlen:5" in fam and "-r" in fam, fam
    assert "2 of its 4 LTR-RT rows lack ~LTRlen" in ltr and "line 5: noLen#LTR/Copia" in ltr, ltr
    assert "solo" in ltr and "transpose" in ltr, ltr


def test_a_few_ltr_rts_without_ltrlen_are_not_a_warning(tmp_path):
    # PrinTE's own genomes keep the LTR-RTs whose LTR its library processing could not find
    # without ~LTRlen (unless --ex_LTR): 1 of 4 such rows is not a mistake
    rows = list(ODD)
    rows[7] = ("chr1", 180, 200, "myFoo_2#LTR/Foo~LTRlen:5", "ACGTA", "+")
    write(tmp_path / "start.bed", rows)
    p = check(tmp_path)
    assert p.returncode == 0 and p.stderr == "", p.stderr


def test_without_ratios_only_the_ltrlen_check_runs(tmp_path):
    write(tmp_path / "start.bed", ODD)
    p = check(tmp_path)
    assert p.returncode == 0, p.stderr
    assert p.stderr.count("Warning:") == 1 and "~LTRlen" in p.stderr, p.stderr


def test_a_bed_the_ratios_cover_raises_no_warning(tmp_path):
    write(tmp_path / "start.bed", GOOD)
    (tmp_path / "r.tsv").write_text("LTR\tCopia\t1\t1\nDNA\thAT\t0\t0\n")
    p = check(tmp_path, "--ratios", "r.tsv")
    assert p.returncode == 0 and p.stderr == "", p.stderr


def test_an_unreadable_ratios_file_is_an_error(tmp_path):
    write(tmp_path / "start.bed", GOOD)
    (tmp_path / "r.tsv").write_text("LTR\tCopia\n")
    p = check(tmp_path, "--ratios", "r.tsv")
    assert p.returncode == 1
    assert p.stderr.startswith("Error: r.tsv:1: ") and p.stderr.count("\n") == 1, p.stderr
    p = check(tmp_path, "--ratios", "missing.tsv")
    assert p.returncode == 1 and p.stderr.startswith("Error: ") and "missing.tsv" in p.stderr
    assert "Traceback" not in p.stderr



@pytest.mark.skipif(not os.path.exists("/dev/fd"), reason="needs /dev/fd")
def test_open_text_reads_gzip_from_a_pipe():
    # A pipe cannot be reopened: the bytes read to recognize gzip must not be lost, as they
    # would be for `printe-benchmark -bed <(zcat ...)` or any process substitution.
    r, w = os.pipe()
    os.write(w, gzip.compress(b"chr1\t0\t10\tTE1#LTR/Copia\tNA\t+\n"))
    os.close(w)
    try:
        with tc.open_text(f"/dev/fd/{r}") as f:
            assert f.read() == "chr1\t0\t10\tTE1#LTR/Copia\tNA\t+\n"
    finally:
        os.close(r)
