import random

import pytest

from printe import cutpaste_common as cc


def test_cutpaste_families_read_from_the_transposition_column(tmp_path):
    r = tmp_path / "r.tsv"
    r.write_text(
        "# class\tsuperfamily\tintact\tfrag\ttransposition\n"
        "DNA\tDTA\t0.5\t0.5\tcutpaste\n"
        "LTR\tCopia\t0.3\t0.3\tcopypaste\n"
        "LTR\tGypsy\t0.2\t0.2\n"
    )
    fams = cc.load_cutpaste_set(str(r))
    assert ("DNA", "DTA") in fams
    assert ("LTR", "Copia") not in fams
    assert ("LTR", "Gypsy") not in fams  # a missing column means copy-and-paste


def test_cutpaste_flag_is_case_insensitive(tmp_path):
    r = tmp_path / "r.tsv"
    r.write_text("MITE\tDTH\t0.5\t0.5\tCutPaste\n")
    assert ("MITE", "DTH") in cc.load_cutpaste_set(str(r))


def test_missing_ratios_file_means_everything_is_copypaste():
    assert cc.load_cutpaste_set("/nonexistent/ratios.tsv") == set()
    assert cc.load_cutpaste_set(None) == set()


def test_parse_family_ignores_ltrlen_frag_and_solo_suffixes():
    assert cc.parse_family("elem1#LTR/Copia") == ("LTR", "Copia")
    assert cc.parse_family("elem1#LTR/Copia~LTRlen:430") == ("LTR", "Copia")
    assert cc.parse_family("elem1#LTR/Copia~LTRlen:430_SOLO") == ("LTR", "Copia")
    assert cc.parse_family("TE_00016444_FRAG#MITE/DTA") == ("MITE", "DTA")


def test_parse_family_on_a_gene_returns_unknown():
    assert cc.parse_family("gene1") == ("unknown", "unknown")


def test_nested_annotation_does_not_confuse_the_family():
    fid = "tuteh_AC183372_584#LTR/unknown~LTRlen:126;CUT_BY:Os2721#DNAnona/hAT"
    assert cc.parse_family(fid) == ("LTR", "unknown")


def test_debt_round_trips(tmp_path):
    p = tmp_path / "debt.tsv"
    cc.write_debt(str(p), {("DNA", "DTA"): 3, ("MITE", "DTH"): 1})
    assert cc.read_debt(str(p)) == {("DNA", "DTA"): 3, ("MITE", "DTH"): 1}


def test_parse_family_reads_three_level_names():
    # DNA/DTC/CACTA belongs to DNA/DTC, as te_classify and the exciser's debt read it
    assert cc.parse_family("ZM_CACTA_1#DNA/DTC/CACTA") == ("DNA", "DTC")
    assert cc.parse_family("ZM_CACTA_1#DNA/DTC/CACTA;CUT_BY:Os1#LTR/Copia") == ("DNA", "DTC")


def test_read_ratios_skips_comments_and_blank_lines(tmp_path):
    r = tmp_path / "r.tsv"
    r.write_text(
        "# zcat lib.gz | grep '>' | cut -d'#' -f2- | sort | uniq -c\n"
        "\t\n"
        "# TE_class   TE_superfamily   intact_frequency\tfragmented_frequency\n"
        "#LTR\tGypsy\t0.9\t0.9\tcopypaste\n"
        "  # an indented comment\n"
        "DNA\tDTA\t0.25\t0.5\tcutpaste\n"
        "LTR Copia 0.75\n"
    )
    rows = cc.read_ratios(str(r))
    assert [(x.family, x.intact, x.frag, x.cutpaste) for x in rows] == [
        (("DNA", "DTA"), 0.25, 0.5, True), (("LTR", "Copia"), 0.75, None, False)]
    assert [x.lineno for x in rows] == [6, 7]


@pytest.mark.parametrize("row,msg", [
    ("LTR\tCopia\n", "class, superfamily and weight"),
    ("LTR\tCopia\tlots\n", "not a number"),
    ("LTR\tCopia\t0.5\tsome\n", "not a number"),
    ("LTR\tCopia\t-0.5\n", "negative"),
    ("LTR\tCopia\tnan\n", "not a number"),
])
def test_read_ratios_names_file_and_line_of_a_bad_row(tmp_path, row, msg):
    r = tmp_path / "r.tsv"
    r.write_text("# header\n" + row)
    with pytest.raises(cc.RatiosError, match=rf"r\.tsv:2: .*{msg}"):
        cc.read_ratios(str(r))


def test_unknown_tir_tsds_span_2_to_10():
    rand = random.Random(1)
    for fam in (("DNA", "unknown"), ("DNAnona", "PILE"), ("DNAauto", "POLE")):
        got = {cc.tsd_length(fam, rand) for _ in range(2000)}
        assert got == set(range(2, 11)), (fam, sorted(got))


def test_tsd_lengths_follow_the_family_table():
    rand = random.Random(2)
    assert {cc.tsd_length(("LTR", "Gypsy"), rand) for _ in range(50)} == {5}
    assert {cc.tsd_length(("dna", "HELITRON"), rand) for _ in range(50)} == {0}
    assert {cc.tsd_length(("MITE", "DTA"), rand) for _ in range(500)} == set(range(5, 9))
    assert {cc.tsd_length(("LINE", "L1"), rand) for _ in range(2000)} == set(range(5, 21))
    assert cc.has_tsd_rule(("DNA", "DTC")) and not cc.has_tsd_rule(("Odd", "Thing"))
    assert cc.tsd_length(("Odd", "Thing"), rand) == 5


def test_reverse_complement_handles_iupac_codes():
    assert cc.reverse_complement("ACGTRYKMSWBDHVN") == "NBDHVWSKMRYACGT"
    assert cc.reverse_complement("acgtn") == "nacgt"


def test_load_cutpaste_set_reads_the_file_as_strictly_as_read_ratios(tmp_path):
    r = tmp_path / "r.tsv"
    r.write_text("DNA\tDTA\t0.5\t0.5\tcutpaste\nLTR\tCopia\tlots\t0.3\tcopypaste\n")
    with pytest.raises(cc.RatiosError, match=r"r\.tsv:2: "):
        cc.load_cutpaste_set(str(r))
