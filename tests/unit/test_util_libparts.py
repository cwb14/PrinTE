"""Library utilities: merge_ltr_parts, TE_lib_stitcher, filter_ltr_lib, fasta_to_RepeatMasker."""
import subprocess
import sys
from pathlib import Path

from printe.util import fasta_to_RepeatMasker as f2rm


def run_mod(module, *args):
    return subprocess.run([sys.executable, "-m", f"printe.util.{module}", *args],
                          capture_output=True, text=True)


def read_fa(path):
    recs, name = {}, None
    for ln in path.read_text().splitlines():
        if ln.startswith(">"):
            name = ln[1:]
            recs[name] = ""
        elif name is not None:
            recs[name] += ln.strip()
    return recs


PARTS = (
    ">ATCOPIA1_LTR#LTR/Copia\nAAAA\n"
    ">ATCOPIA1_I#LTR/Copia\nCCCCCC\n"
    ">Copia-1_SB-LTR#LTR/Copia\nGGGG\n"
    ">Copia-1_SB-I#LTR/Copia\nTTTTTT\n"
    ">GYPSY2_LTR#LTR/Gypsy\nACAC\n"
    ">GYPSY2_INT#LTR/Gypsy\nGTGTGT\n"
    ">ATCOPIA5#LTR/Copia\nACGTACGT\n"
    ">Os10#DNA/DTA\nTTTT\n"
)


def write(tmp_path, text, name="in.fa"):
    p = tmp_path / name
    p.write_text(text)
    return p


# ---- merge_ltr_parts --------------------------------------------------------

def test_merge_pairs_underscore_and_hyphen_markers(tmp_path):
    inp = write(tmp_path, PARTS)
    out = tmp_path / "out.fa"
    proc = run_mod("merge_ltr_parts", "-i", str(inp), "-o", str(out))
    assert proc.returncode == 0, proc.stderr
    recs = read_fa(out)
    assert recs["ATCOPIA1#LTR/Copia"] == "AAAA" + "CCCCCC" + "AAAA"
    assert recs["Copia-1_SB#LTR/Copia"] == "GGGG" + "TTTTTT" + "GGGG"
    assert recs["GYPSY2#LTR/Gypsy"] == "ACAC" + "GTGTGT" + "ACAC"
    assert recs["ATCOPIA5#LTR/Copia"] == "ACGTACGT"
    assert recs["Os10#DNA/DTA"] == "TTTT"
    assert len(recs) == 5


def test_drop_unmatched_internal_keeps_full_length_elements_with_capital_i(tmp_path):
    text = PARTS + ">ATCOPIA9#LTR/Copia\nAC\n>Orphan_I#LTR/Gypsy\nGG\n>Lone-INT#LTR/Gypsy\nTT\n"
    inp = write(tmp_path, text)
    out = tmp_path / "out.fa"
    proc = run_mod("merge_ltr_parts", "-i", str(inp), "-o", str(out), "--drop-unmatched-internal")
    assert proc.returncode == 0, proc.stderr
    recs = read_fa(out)
    assert "ATCOPIA5#LTR/Copia" in recs and "ATCOPIA9#LTR/Copia" in recs
    assert "Orphan_I#LTR/Gypsy" not in recs and "Lone-INT#LTR/Gypsy" not in recs
    assert len(recs) == 6


def test_unmatched_internal_is_kept_by_default(tmp_path):
    inp = write(tmp_path, ">Orphan-I#LTR/Gypsy\nGG\n")
    out = tmp_path / "out.fa"
    run_mod("merge_ltr_parts", "-i", str(inp), "-o", str(out))
    assert "Orphan-I#LTR/Gypsy" in read_fa(out)


def test_drop_message_does_not_name_a_nonexistent_value(tmp_path):
    inp = write(tmp_path, ">Orphan_I#LTR/Gypsy\nGG\n")
    proc = run_mod("merge_ltr_parts", "-i", str(inp), "-o", str(tmp_path / "o.fa"),
                   "--drop-unmatched-internal")
    assert "Dropping" in proc.stderr
    assert "--drop-unmatched-internal off" not in proc.stderr


def test_merge_keeps_a_whole_record_over_parts_that_would_merge_into_its_name(tmp_path):
    """A whole record named like the element two parts merge into is kept, the merged copy is
    not written (a library never holds two records of one name), and a warning says so."""
    inp = write(tmp_path, ">Gyp1_LTR#LTR/Gypsy\nAAAA\n>Gyp1#LTR/Gypsy\nGGGGGG\n>Gyp1_I#LTR/Gypsy\nCCCCCC\n"
                          ">Os10#DNA/DTA\nTTTT\n")
    out = tmp_path / "out.fa"
    proc = run_mod("merge_ltr_parts", "-i", str(inp), "-o", str(out))
    assert proc.returncode == 0, proc.stderr
    assert sorted(fa_records(out)) == sorted([("Gyp1#LTR/Gypsy", "GGGGGG"), ("Os10#DNA/DTA", "TTTT")])
    warn = [ln for ln in proc.stderr.splitlines() if ln.startswith("Warning")]
    assert len(warn) == 1, proc.stderr
    assert "Gyp1_LTR#LTR/Gypsy" in warn[0] and "Gyp1_I#LTR/Gypsy" in warn[0]
    assert "whole record" in warn[0]


def test_merge_never_writes_a_name_twice(tmp_path):
    """Two merges that give one name, a record repeated in the input and a repeated unpaired
    part are written once each: the first wins, and each record left out is named in a
    warning."""
    inp = write(tmp_path, ">X_LTR#LTR/Copia\nAA\n>X-LTR#LTR/Copia\nGG\n>X_I#LTR/Copia\nCC\n"
                          ">X_1_LTR#LTR/Copia\nTT\n>X_1_I#LTR/Copia\nAT\n"
                          ">Hat1#DNA/hAT\nACGT\n>Hat1#DNA/hAT\nACGA\n"
                          ">Solo_LTR#LTR/Gypsy\nAC\n>Solo_LTR#LTR/Gypsy\nAG\n")
    out = tmp_path / "out.fa"
    proc = run_mod("merge_ltr_parts", "-i", str(inp), "-o", str(out))
    assert proc.returncode == 0, proc.stderr
    recs = fa_records(out)
    assert len({h.split()[0] for h, _ in recs}) == len(recs), recs
    # X_I pairs with both X LTRs (X_1, X_2); X_1_LTR + X_1_I would also be X_1
    assert sorted(recs) == sorted([("X_1#LTR/Copia", "AA" + "CC" + "AA"),
                                   ("X_2#LTR/Copia", "GG" + "CC" + "GG"),
                                   ("Hat1#DNA/hAT", "ACGT"), ("Solo_LTR#LTR/Gypsy", "AC")])
    warn = [ln for ln in proc.stderr.splitlines() if ln.startswith("Warning")]
    assert len(warn) == 3, proc.stderr
    assert any("X_1_LTR#LTR/Copia" in w and "X_1_I#LTR/Copia" in w for w in warn)


def test_classify_name_markers_are_suffixes_only():
    from printe.util.merge_ltr_parts import classify_name
    assert classify_name("ATCOPIA67_LTR") == ("ltr", "ATCOPIA67")
    assert classify_name("Gypsy-12_AT-LTR") == ("ltr", "Gypsy-12_AT")
    assert classify_name("ATCOPIA67_I") == ("internal", "ATCOPIA67")
    assert classify_name("ATCOPIA67-I") == ("internal", "ATCOPIA67")
    assert classify_name("ATCOPIA67_INT") == ("internal", "ATCOPIA67")
    assert classify_name("Gypsy3_int") == ("internal", "Gypsy3")
    for name in ("ATCOPIA67", "GYPSYI3", "Copia_Ixx", "RLTR1", "INTEGRAL"):
        assert classify_name(name)[0] == "unknown", name


# ---- TE_lib_stitcher --------------------------------------------------------

def test_stitcher_pairs_underscore_and_hyphen_markers_without_trailing_hyphen(tmp_path):
    inp = write(tmp_path, PARTS)
    out = tmp_path / "out.fa"
    proc = run_mod("TE_lib_stitcher", str(inp), "-o", str(out))
    assert proc.returncode == 0, proc.stderr
    recs = read_fa(out)
    assert recs["ATCOPIA1#LTR/Copia"] == "AAAA" + "CCCCCC" + "AAAA"
    assert recs["Copia-1_SB#LTR/Copia"] == "GGGG" + "TTTTTT" + "GGGG"
    assert recs["GYPSY2#LTR/Gypsy"] == "ACAC" + "GTGTGT" + "ACAC"
    assert recs["ATCOPIA5#LTR/Copia"] == "ACGTACGT"
    assert recs["Os10#DNA/DTA"] == "TTTT"
    assert not any(h.split("#")[0].endswith(("-", "_")) for h in recs)
    assert len(recs) == 5


def test_stitcher_reports_unpaired_parts(tmp_path):
    inp = write(tmp_path, ">Solo_LTR#LTR/Gypsy\nACGT\n>Alone-I#LTR/Copia\nGGGG\n")
    out = tmp_path / "out.fa"
    proc = run_mod("TE_lib_stitcher", str(inp), "-o", str(out))
    assert proc.returncode == 0, proc.stderr
    assert "Solo_LTR#LTR/Gypsy" in proc.stderr and "Alone-I#LTR/Copia" in proc.stderr
    assert "unpaired" in proc.stderr.lower()
    recs = read_fa(out)
    assert recs["Solo_LTR#LTR/Gypsy"] == "ACGT" and recs["Alone-I#LTR/Copia"] == "GGGG"


def fa_records(path):
    """(header, sequence) pairs in file order, so repeated headers stay visible."""
    out, name = [], None
    for ln in path.read_text().splitlines():
        if ln.startswith(">"):
            name = ln[1:]
            out.append([name, ""])
        else:
            out[-1][1] += ln.strip()
    return [tuple(r) for r in out]


def ids(records):
    return [h.split()[0] for h, _ in records]


def test_stitcher_keeps_a_whole_record_over_parts_that_would_stitch_into_its_name(tmp_path):
    """A whole record named like the element two parts stitch into is kept, the stitched copy
    is not written (a library never holds two records of one name), and a warning says so."""
    inp = write(tmp_path, ">Gyp1_LTR#LTR/Gypsy\nAAAA\n>Gyp1#LTR/Gypsy\nGGGGGG\n>Gyp1_I#LTR/Gypsy\nCCCCCC\n"
                          ">Gyp1_I#LTR/Gypsy\nTTTTTT\n>Other-7\nACGT\n")
    out = tmp_path / "out.fa"
    proc = run_mod("TE_lib_stitcher", str(inp), "-o", str(out))
    assert proc.returncode == 0, proc.stderr
    assert sorted(fa_records(out)) == sorted([
        ("Gyp1#LTR/Gypsy", "GGGGGG"),                          # the whole record
        ("Gyp1_I#LTR/Gypsy", "TTTTTT"),                        # second internal part has no LTR
        ("Other-7", "ACGT")])
    warn = [ln for ln in proc.stderr.splitlines() if "Gyp1#LTR/Gypsy" in ln and "Warning" in ln]
    assert len(warn) == 1 and "whole record" in warn[0], proc.stderr
    assert "unpaired internal part Gyp1_I#LTR/Gypsy" in proc.stderr


def test_stitcher_never_writes_a_name_twice(tmp_path):
    """Two pairs that stitch into one name, and a record repeated in the input, are written
    once each: the first wins, and each record left out is named in a warning."""
    inp = write(tmp_path, ">Cop2_LTR#LTR/Copia\nAAAA\n>Cop2_I#LTR/Copia\nCCCC\n"
                          ">Cop2-LTR#LTR/Copia\nGGGG\n>Cop2_INT#LTR/Copia\nTTTT\n"
                          ">Hat1#DNA/hAT\nACGT\n>Hat1#DNA/hAT\nACGA\n"
                          ">Solo_LTR#LTR/Gypsy\nAC\n>Solo_LTR#LTR/Gypsy\nAG\n")
    out = tmp_path / "out.fa"
    proc = run_mod("TE_lib_stitcher", str(inp), "-o", str(out))
    assert proc.returncode == 0, proc.stderr
    recs = fa_records(out)
    assert len(set(ids(recs))) == len(recs), recs
    assert sorted(recs) == sorted([("Cop2#LTR/Copia", "AAAA" + "CCCC" + "AAAA"),
                                   ("Hat1#DNA/hAT", "ACGT"), ("Solo_LTR#LTR/Gypsy", "AC")])
    warn = [ln for ln in proc.stderr.splitlines() if ln.startswith("Warning") and "already" in ln]
    assert len(warn) == 3, proc.stderr
    assert any("Cop2-LTR#LTR/Copia" in w and "Cop2_INT#LTR/Copia" in w for w in warn)


def test_stitcher_warns_once_about_parts_whose_marker_is_not_set_off(tmp_path):
    """Headers squeezed by an older recipe (no '_' or '-' before LTR/I/INT) are passed through
    unstitched, with one warning that counts them."""
    inp = write(tmp_path, ">ATCOPIA67LTR#LTRCopia\nAAAA\n>ATCOPIA67I#LTRCopia\nCCCC\n"
                          ">GYPSY2LTR#LTRGypsy\nACAC\n>GYPSY2INT#LTRGypsy\nGTGT\n"
                          ">HERVI#LTRERV\nGGGG\n>ATCOPIA1_LTR#LTR/Copia\nAAAA\n"
                          ">ATCOPIA1_I#LTR/Copia\nCCCCCC\n")
    out = tmp_path / "out.fa"
    proc = run_mod("TE_lib_stitcher", str(inp), "-o", str(out))
    assert proc.returncode == 0, proc.stderr
    recs = dict(fa_records(out))
    for name in ("ATCOPIA67LTR#LTRCopia", "ATCOPIA67I#LTRCopia", "GYPSY2LTR#LTRGypsy",
                 "GYPSY2INT#LTRGypsy", "HERVI#LTRERV"):
        assert name in recs
    assert recs["ATCOPIA1#LTR/Copia"] == "AAAA" + "CCCCCC" + "AAAA"
    warn = [ln for ln in proc.stderr.splitlines() if "set off" in ln]
    assert len(warn) == 1, proc.stderr
    # the two would-be pairs; HERVI has no LTR record to pair with
    assert warn[0].startswith("Warning: 4 records") and "unstitched" in warn[0]


# ---- filter_ltr_lib ---------------------------------------------------------

def ltr_hdr(start, end, ltrlen, sf="Copia", clade="Ale"):
    return f">chr1:{start}-{end}#LTR/{sf}/{clade}~LTRlen:{ltrlen}\nACGT\n"


def test_filter_empty_input_does_not_crash(tmp_path):
    inp = write(tmp_path, "")
    proc = run_mod("filter_ltr_lib", "-i", str(inp), "-o", str(tmp_path / "o.fa"))
    assert proc.returncode == 0, proc.stderr
    assert "ZeroDivisionError" not in proc.stderr
    assert "kept 0/0" in proc.stderr


def test_filter_length_is_end_minus_start_plus_one(tmp_path):
    # 1..1000 is 1000 bp (1-based closed) and meets --min-total 1000
    inp = write(tmp_path, ltr_hdr(1, 1000, 150))
    out = tmp_path / "o.fa"
    proc = run_mod("filter_ltr_lib", "-i", str(inp), "-o", str(out), "--min-total", "1000")
    assert proc.returncode == 0, proc.stderr
    assert len(read_fa(out)) == 1


def test_filter_internal_length_uses_closed_interval(tmp_path):
    # total 1000, two 450-bp LTRs leave exactly 100 bp internal, which meets --min-internal 100
    inp = write(tmp_path, ltr_hdr(1, 1000, 450))
    out = tmp_path / "o.fa"
    run_mod("filter_ltr_lib", "-i", str(inp), "-o", str(out), "--min-internal", "100")
    assert len(read_fa(out)) == 1


def test_filter_non_ltr_records_are_dropped_and_counted_separately(tmp_path):
    inp = write(tmp_path, ltr_hdr(1, 3000, 300)
                + ">chr1:10-900#MITE/DTA\nACGT\n>chr1:10-900#DNA/DTA/unknown\nACGT\n")
    out = tmp_path / "o.fa"
    proc = run_mod("filter_ltr_lib", "-i", str(inp), "-o", str(out))
    assert proc.returncode == 0, proc.stderr
    assert len(read_fa(out)) == 1
    assert "dropped[not_ltr] = 2" in proc.stderr
    assert "unparsed" not in proc.stderr


def test_filter_help_describes_non_ltr_handling():
    proc = run_mod("filter_ltr_lib", "-h")
    assert "not_ltr" in proc.stdout or "non-LTR" in proc.stdout


# ---- fasta_to_RepeatMasker --------------------------------------------------

def docstring_alias_rows():
    # read the source: the interpreter may expand the tabs of a docstring
    doc = Path(f2rm.__file__).read_text()
    body = doc.split("# SO.txt looks like this:")[1].split("# END.")[0]
    return [ln for ln in body.splitlines() if ln.strip() and not ln.startswith("#")]


def test_docstring_alias_example_parses_every_row(tmp_path):
    rows = docstring_alias_rows()
    key = tmp_path / "SO.txt"
    key.write_text("\n".join(rows) + "\n")
    entries = f2rm.parse_alias_file(str(key))
    assert len(entries) == len(rows)
    terms = {e["term"] for e in entries}
    assert {"cytosolic_5_8S_rRNA", "cytosolic_18S_rRNA", "cytosolic_25S_rRNA"} <= terms


def test_docstring_dirs_class_is_not_garbled(tmp_path):
    key = tmp_path / "SO.txt"
    key.write_text("\n".join(docstring_alias_rows()) + "\n")
    dirs = next(e for e in f2rm.parse_alias_file(str(key)) if e["term"] == "DIRS_YR_retrotransposon")
    assert dirs["aliases"][0] == "DIRS_YR_retrotransposon"
    assert "YR/DIRS" in dirs["aliases"]
