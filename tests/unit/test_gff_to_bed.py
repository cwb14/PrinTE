import subprocess
import sys
from pathlib import Path

import pytest

from printe import te_classify as tc

DATA = Path(__file__).resolve().parents[1] / "data"
GFF_HEAD = "##gff-version 3\n"


def run_convert(tmp_path, gff, *extra):
    out = tmp_path / "out.bed"
    proc = subprocess.run(
        [sys.executable, "-m", "printe.util.gff_to_bed", str(gff), str(out), *extra],
        capture_output=True, text=True,
    )
    assert proc.returncode == 0, proc.stderr
    lines = [ln.split("\t") for ln in out.read_text().splitlines() if ln.strip()]
    return lines, proc


def convert(tmp_path):
    lines, _ = run_convert(tmp_path, DATA / "sample.gff")
    return ["\t".join(f) for f in lines]


def test_output_is_six_column_printe_bed(tmp_path):
    for line in convert(tmp_path):
        f = line.split("\t")
        assert len(f) == 6, f
        assert int(f[1]) < int(f[2]), f
        assert f[5] in ("+", "-"), f


def test_every_gff_record_is_converted(tmp_path):
    assert len(convert(tmp_path)) == 5


def test_feature_ids_carry_class_and_superfamily(tmp_path):
    for line in convert(tmp_path):
        assert "#" in line.split("\t")[3]


def test_partial_elements_and_ltr_rt_parts_are_marked_frag(tmp_path):
    frag = [ln.split("\t")[3] for ln in convert(tmp_path) if "_FRAG" in ln.split("\t")[3]]
    # Integrity 0.62 and 0.45 are partial; ATCOPIA67_LTR (an LTR only) and GYPSY3_int (an
    # internal region only) are LTR-RT parts, never whole elements
    assert frag == ["ATCOPIA67_FRAG#LTR/Copia", "Os2721_FRAG#DNAnona/hAT",
                    "GYPSY3_FRAG#LTR/Gypsy", "Helit1_FRAG#DNA/Helitron"]


def test_tsd_is_a_sequence_or_na(tmp_path):
    for line in convert(tmp_path):
        tsd = line.split("\t")[4]
        assert tsd == "NA" or set(tsd.upper()) <= set("ACGTN"), tsd


TEGS = DATA / "tegs_sample.gff"


def test_start_is_converted_from_one_based_closed_to_zero_based(tmp_path):
    lines, _ = run_convert(tmp_path, TEGS)
    coords = [(f[0], int(f[1]), int(f[2])) for f in lines]
    assert coords == [
        ("S1", 430, 2070), ("S1", 2070, 2400), ("S1", 2999, 6999),
        ("S1", 8960, 9565), ("S1", 9565, 10057), ("S1", 10061, 10743),
    ]


def test_touching_gff_features_stay_touching_in_bed(tmp_path):
    lines, _ = run_convert(tmp_path, TEGS)
    # GFF 431..2070 and 2071..2400 are adjacent; BED must have no gap or overlap
    assert lines[0][2] == lines[1][1]


def test_real_shaped_gff_ids_cut_by_and_nested_in(tmp_path):
    lines, _ = run_convert(tmp_path, TEGS)
    names = [f[3] for f in lines]
    assert names[0] == "TE0000001_FRAG#LTR/unknown"
    assert names[3] == "TE0000004_FRAG#LTR/unknown;CUT_BY:TE_00000004_INT#LTR/Copia"
    assert names[4] == "TEn000001_FRAG#LTR/Copia;NESTED_IN:TE0000004#LTR/unknown"
    assert all(f[4] == "NA" for f in lines)


def write_lib(tmp_path):
    lib = tmp_path / "lib_clean.fa"
    lib.write_text(
        ">TE_00000906#LTR/Copia~LTRlen:350\nACGT\n"
        ">TE_00000062#LTR/unknown~LTRlen:120\nACGT\n"
        ">TE_00000004#LTR/Copia~LTRlen:200\nACGT\n"
        ">TE_00000991#DNA/DTA\nACGT\n"
    )
    return lib


def test_lib_copies_ltrlen_onto_ltr_features(tmp_path):
    lines, proc = run_convert(tmp_path, TEGS, "--lib", str(write_lib(tmp_path)))
    names = [f[3] for f in lines]
    # a whole LTR-RT takes its family's LTR length
    assert names[2] == "TE0000003#LTR/Copia~LTRlen:350"
    # a non-LTR element is untouched
    assert names[1] == "TE0000002#DNA/DTA"
    # records of an LTR-only (TE_00000062_LTR, TE_00000976_LTR) or internal-only
    # (TE_00000004_INT) library part get no LTR length, even when the library holds the
    # whole family (TE_00000062, TE_00000004), and are fragments
    assert names[0] == "TE0000001_FRAG#LTR/unknown"
    assert names[3] == names[5] == "TE0000004_FRAG#LTR/unknown;CUT_BY:TE_00000004_INT#LTR/Copia"
    assert names[4] == "TEn000001_FRAG#LTR/Copia;NESTED_IN:TE0000004#LTR/unknown"
    # parts are not looked up in the library, so none is reported missing from it
    assert "not in the library" not in proc.stderr
    assert proc.stderr.count("part") == 1
    assert "4 LTR-RT records of an LTR-only or internal-only library part" in proc.stderr


def test_a_whole_ltr_rt_missing_from_the_library_is_reported_once_with_counts(tmp_path):
    gff = tmp_path / "missing.gff"
    gff.write_text(GFF_HEAD + tegs_line("A", 100, 200, "TE0000001")
                   + tegs_line("A", 300, 400, "TE0000002")
                   + tegs_line("A", 500, 600, "TE0000003").replace("ID=TE_1#", "ID=TE_00000906#"))
    lines, proc = run_convert(tmp_path, gff, "--lib", str(write_lib(tmp_path)))
    assert [f[3] for f in lines] == ["TE0000001#LTR/Copia", "TE0000002#LTR/Copia",
                                     "TE0000003#LTR/Copia~LTRlen:350"]
    assert proc.stderr.count("not in the library") == 1
    assert "1 LTR-RT families covering 2 features" in proc.stderr


# An internal-only and an LTR-only record, each complete (Integrity 1.0), of a family whose
# whole element is in the library.
PART_GFF = (GFF_HEAD
            + "S1\tTEgenomeSimulator\tLTR\t1001\t5000\t.\t+\t.\tID=TE_00000004_INT#LTR/Copia_TE0000001;"
              "Name=TE0000001;Classification=LTR/Copia;Identity=0.95;Integrity=1.0\n"
            + "S1\tTEgenomeSimulator\tLTR\t6001\t6350\t.\t+\t.\tID=TE_00000004_LTR#LTR/Copia_TE0000002;"
              "Name=TE0000002;Classification=LTR/Copia;Identity=0.95;Integrity=1.0\n")
PART_LIB = ">TE_00000004#LTR/Copia~LTRlen:350\nACGT\n"


def convert_parts(tmp_path, *extra):
    gff = tmp_path / "parts.gff"
    gff.write_text(PART_GFF)
    lib = tmp_path / "lib_clean.fa"
    lib.write_text(PART_LIB)
    out = tmp_path / "parts.bed"
    proc = subprocess.run([sys.executable, "-m", "printe.util.gff_to_bed", str(gff), str(out),
                           *[str(lib) if x == "LIB" else x for x in extra]],
                          capture_output=True, text=True)
    assert proc.returncode == 0, proc.stderr
    return out, proc


@pytest.mark.parametrize("row, name", [(0, "TE0000001_FRAG#LTR/Copia"),     # internal only
                                       (1, "TE0000002_FRAG#LTR/Copia")],    # LTR only
                         ids=["internal_only", "ltr_only"])
def test_an_ltr_rt_part_is_a_fragment_without_ltrlen(tmp_path, row, name):
    """A part is not a whole LTR-RT: never intact, so never a solo-LTR source (an internal
    region has no LTR to leave) and never a library template."""
    out, _ = convert_parts(tmp_path, "--lib", "LIB")
    rows = [ln.split("\t") for ln in out.read_text().splitlines()]
    assert rows[row][3] == name
    feats = tc.classify(tc.read_bed(out))
    assert feats[row].category is tc.Category.FRAGMENT
    assert feats[row].parsed.ltr_len is None


@pytest.mark.parametrize("extra", [("--lib", "LIB"), ()], ids=["with_lib", "without_lib"])
def test_ltr_rt_parts_are_counted_in_one_warning(tmp_path, extra):
    out, proc = convert_parts(tmp_path, *extra)
    assert [ln.split("\t")[3] for ln in out.read_text().splitlines()] == [
        "TE0000001_FRAG#LTR/Copia", "TE0000002_FRAG#LTR/Copia"]
    warnings = [ln for ln in proc.stderr.splitlines() if "part" in ln]
    assert len(warnings) == 1, proc.stderr
    assert warnings[0].startswith("Warning: 2 LTR-RT records of an LTR-only or internal-only "
                                  "library part")
    # parts never take ~LTRlen, so the reminder to pass --lib counts whole LTR-RTs only
    assert "LTR-RT features were written without ~LTRlen" not in proc.stderr


def test_without_lib_ltr_features_are_plain_and_a_warning_is_printed(tmp_path):
    lines, proc = run_convert(tmp_path, TEGS)
    assert all("LTRlen" not in f[3] for f in lines)
    assert "--lib" in proc.stderr
    assert "solo" in proc.stderr


def test_no_warning_without_lib_when_there_is_no_ltr_rt(tmp_path):
    gff = tmp_path / "dna.gff"
    gff.write_text("S1\tTEgenomeSimulator\tDNA\t10\t50\t.\t+\t.\t"
                   "ID=TE_1#DNA/DTA_TE0000001;Name=TE0000001;Classification=DNA/DTA;Integrity=1.0\n")
    _, proc = run_convert(tmp_path, gff)
    assert proc.stderr == ""


def tegs_line(chrom, start, end, name, extra=""):
    return "\t".join([chrom, "TEgenomeSimulator", "LTR", str(start), str(end), ".", "+", ".",
                      f"ID=TE_1#LTR/Copia_{name};Name={name};Classification=LTR/Copia;Integrity=1.0{extra}"]) + "\n"


def test_pieces_of_one_tegenomesimulator_te_share_an_eid(tmp_path):
    lines, _ = run_convert(tmp_path, TEGS)
    assert all(len(f) == 7 for f in lines)
    eids = [f[6] for f in lines]
    # TE0000004 is split by the nested TEn000001: pieces _1 and _2 share e0.3
    assert eids == ["e0.0", "e0.1", "e0.2", "e0.3", "e0.4", "e0.3"]


def test_eid_k_is_coordinate_order_of_first_piece_per_chromosome(tmp_path):
    gff = tmp_path / "multi.gff"
    gff.write_text(tegs_line("A", 5000, 5100, "TE0000003") + tegs_line("B", 10, 90, "TE0000004")
                   + tegs_line("A", 100, 200, "TE0000001_1") + tegs_line("A", 300, 400, "TE0000001_2")
                   + tegs_line("A", 250, 280, "TE0000002"))
    lines, _ = run_convert(tmp_path, gff)
    got = {(f[0], int(f[1])): f[6] for f in lines}
    assert got == {("A", 4999): "e0.2", ("B", 9): "e0.0", ("A", 99): "e0.0",
                   ("A", 299): "e0.0", ("A", 249): "e0.1"}


def test_gff_without_element_identity_writes_legacy_six_columns(tmp_path):
    # Name is a family-like label shared by unrelated records, so pieces cannot be told apart
    lines, _ = run_convert(tmp_path, DATA / "sample.gff")
    assert all(len(f) == 6 for f in lines)


def test_repeated_unsuffixed_name_is_ambiguous_and_stays_legacy(tmp_path):
    gff = tmp_path / "dup.gff"
    gff.write_text(tegs_line("A", 100, 200, "TE0000001") + tegs_line("A", 300, 400, "TE0000001"))
    lines, _ = run_convert(tmp_path, gff)
    assert all(len(f) == 6 for f in lines)


def convert_text(tmp_path, gff_text):
    """Run the converter on a GFF given as text; returns (gff path, bed path, process)."""
    gff = tmp_path / "in.gff"
    gff.write_text(gff_text)
    out = tmp_path / "out.bed"
    proc = subprocess.run([sys.executable, "-m", "printe.util.gff_to_bed", str(gff), str(out)],
                          capture_output=True, text=True)
    return gff, out, proc


def gff_line(start, end, strand="+", name="TE0000001"):
    return "\t".join(["S1", "TEgenomeSimulator", "DNA", str(start), str(end), ".", strand, ".",
                      f"ID=TE_1#DNA/DTA_{name};Name={name};Classification=DNA/DTA;Integrity=1.0"]) + "\n"



@pytest.mark.parametrize("strand", [".", "?"])
def test_a_strand_other_than_plus_or_minus_stops_at_import(tmp_path, strand):
    gff, out, proc = convert_text(
        tmp_path, GFF_HEAD + gff_line(10, 50) + gff_line(100, 150, strand, "TE0000002"))
    assert proc.returncode != 0
    assert proc.stderr.strip().splitlines() == [
        f"Error: {gff}:3: strand must be + or -, not '{strand}'"]
    assert not out.exists()


@pytest.mark.parametrize("start, end, shown", [
    (0, 50, "start 0 is before the first base"),
    (-5, 50, "start -5 is before the first base"),
    (60, 50, "start 60 is after end 50"),
])
def test_coordinates_outside_a_one_based_closed_interval_stop_at_import(tmp_path, start, end, shown):
    gff, out, proc = convert_text(
        tmp_path, GFF_HEAD + gff_line(10, 50) + gff_line(start, end, name="TE0000002"))
    assert proc.returncode != 0
    assert proc.stderr.strip().splitlines() == [f"Error: {gff}:3: {shown} (GFF is 1-based closed)"]
    assert not out.exists()


def test_a_valid_single_base_feature_converts_and_reads_back_strictly(tmp_path):
    _, out, proc = convert_text(tmp_path, GFF_HEAD + gff_line(1, 1) + gff_line(10, 50, "-", "TE0000002"))
    assert proc.returncode == 0, proc.stderr
    rows = [ln.split("\t") for ln in out.read_text().splitlines()]
    assert [(r[1], r[2], r[5]) for r in rows] == [("0", "1", "+"), ("9", "50", "-")]
    assert [(f.start, f.end) for f in tc.read_bed(out)] == [(0, 1), (9, 50)]


def test_a_gff_with_no_feature_rows_still_gets_the_legacy_column_note(tmp_path):
    _, out, proc = convert_text(tmp_path, GFF_HEAD + "# nothing else\n")
    assert proc.returncode == 0, proc.stderr
    assert out.read_text() == ""
    assert "the BED has 6 columns" in proc.stderr
