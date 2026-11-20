"""te_classify's check of a starting genome (python -m printe.te_classify check): its BED
read strictly, every row on a sequence of its FASTA and inside it, and no two rows
overlapping. The first problem is reported with the file and line the user gave. BED
coordinates are 0-based, half-open."""

import gzip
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
