"""printe.te_classify: categories, pieces and names of PrinTE BED features."""

import random
import subprocess
import sys
import time
from collections import Counter

import pytest

from printe import te_classify as tc
from tests.unit.te_truth import Truth, random_history

C = tc.Category


def feats(rows):
    """Features from BED rows (strings or tuples); a 7th field is the eid."""
    out = []
    for r in rows:
        f = r.split("\t") if isinstance(r, str) else list(r)
        out.append(tc.Feature(f[0], int(f[1]), int(f[2]), f[3], f[4], f[5],
                              eid=f[6] if len(f) > 6 else None))
    return out


def cats(rows):
    return [f.category for f in tc.classify(feats(rows))]


@pytest.mark.parametrize("name,expected", [
    ("gene7", C.GENE),
    ("gene7;CUT_BY:X#DNA/hAT", C.GENE),                         # one row: whole
    ("eugene_AC200048_6717#LTR/Gypsy~LTRlen:300", C.INTACT),
    ("Y#DNA/DTA;CUT_BY:X#DNA/DTC", C.FRAGMENT),                  # a piece of a cut host
    ("X#DNA/DTC;NESTED_IN:Y#DNA/DTA", C.INTACT),                 # a nested intact TE
    ("E#LTR/Copia~LTRlen:150_SOLO", C.SOLO),
    ("E#LTR/Copia~LTRlen:150_SOLO;CUT_BY:X#DNA/DTC", C.FRAGMENT),  # a cut solo
    ("F_FRAG#DNA/DTA", C.FRAGMENT),
    ("F_FRAG#DNA/DTA;NESTED_IN:Y#DNA/DTA", C.FRAGMENT),
])
def test_name_table(name, expected):
    assert cats([("chr1", 10, 20, name, "NA", "+")]) == [expected]


def test_parse_name_fields():
    nm = tc.parse_name("A_FRAG#DNA/DTC/CACTA~x;NESTED_IN:B#LTR/Copia~LTRlen:300;CUT_BY:Z#DNA/hAT")
    assert nm.base == "A_FRAG#DNA/DTC/CACTA~x" and not nm.is_gene and nm.is_frag and not nm.is_solo
    assert nm.family == ("DNA", "DTC")
    assert nm.nested_in == ("B#LTR/Copia~LTRlen:300",) and nm.cut_by == ("Z#DNA/hAT",)
    assert nm.ident == ("A#DNA/DTC/CACTA~x", ("B#LTR/Copia~LTRlen:300",))
    assert nm.hostkey == ("B#LTR/Copia~LTRlen:300", ())
    s = tc.parse_name("E#LTR/Gypsy~LTRlen:120_SOLO")
    assert s.is_solo and s.ltr_len == 120 and s.family == ("LTR", "Gypsy")
    assert tc.parse_name("gene12").is_gene and tc.parse_name("gene12").family is None
    assert tc.stem("E_FRAG#LTR/Gypsy~LTRlen:120_SOLO") == "E#LTR/Gypsy~LTRlen:120"
    assert tc.mark_frag("E#LTR/x;CUT_BY:Z#a/b") == "E_FRAG#LTR/x;CUT_BY:Z#a/b"
    assert tc.mark_frag("E_FRAG#LTR/x") == "E_FRAG#LTR/x"


# ---------------------------------------------------------------------------------
# Element IDs: the 7th column
# ---------------------------------------------------------------------------------

@pytest.mark.parametrize("token,ok", [
    ("e0.0", True), ("e12.345", True), ("e7.10", True),
    ("e01.2", False), ("e1.02", False), ("e1", False), ("e1.2.3", False), ("E1.2", False),
    ("e-1.2", False), ("e1.2 ", False), ("", False), ("new_TE", False), ("new_TE:0", False),
])
def test_eid_tokens(token, ok):
    assert tc.is_eid(token) is ok


EID_ROWS = [
    ("chr1", 0, 10, "gene1", "NA", "+", "e0.0"),                                  # 0 GENE
    ("chr1", 10, 20, "gene2;CUT_BY:X#DNA/DTA", "NA", "+", "e0.1"),                # 1 GENE: one row
    ("chr1", 20, 30, "gene3", "NA", "+", "e0.2"),                                 # 2 two rows
    ("chr1", 30, 40, "X#DNA/DTA;NESTED_IN:gene3", "ACG", "+", "e4.0"),            # 3
    ("chr1", 43, 50, "gene3;CUT_BY:X#DNA/DTA", "NA", "+", "e0.2"),                # 4
    ("chr1", 50, 60, "Y#DNA/DTA;CUT_BY:Z#DNA/DTT", "AAA", "+", "e1.0"),           # 5 one row
    ("chr1", 60, 70, "W#DNA/DTA", "NA", "+", "e1.1"),                             # 6 two rows
    ("chr1", 70, 80, "W#DNA/DTA", "NA", "+", "e1.2"),                             # 7 same name
    ("chr1", 80, 90, "W#DNA/DTA", "NA", "+", "e1.1"),                             # 8
    ("chr1", 90, 100, "F_FRAG#DNA/DTA", "NA", "+", "e1.3"),                       # 9
    ("chr1", 100, 110, "E#LTR/Copia~LTRlen:5_SOLO", "AAA", "+", "e1.4"),          # 10
    ("chr1", 110, 120, "E#LTR/Copia~LTRlen:5_SOLO;CUT_BY:Q#DNA/DTA", "AAA", "+", "e1.5"),
    ("chr2", 0, 10, "W#DNA/DTA", "NA", "+", "e1.1"),                              # per chromosome
]


def test_eids_decide_pieces_and_categories():
    """Pieces are the rows of one chromosome sharing an eid; names only say gene or TE and
    carry the _FRAG and _SOLO marks."""
    assert cats(EID_ROWS) == [C.GENE, C.GENE, C.GENE_DISRUPTED, C.INTACT, C.GENE_DISRUPTED,
                              C.INTACT, C.FRAGMENT, C.INTACT, C.FRAGMENT, C.FRAGMENT, C.SOLO,
                              C.SOLO, C.INTACT]
    cp = tc.ChromParse(feats(EID_ROWS[:-1]))
    assert not cp.legacy and cp.eids == [r[6] for r in EID_ROWS[:-1]]
    assert cp.siblings(2) == [4] and cp.siblings(8) == [6] and cp.siblings(7) == []
    assert cp.nest_groups() == [(2, 3, 4), (6, 7, 8)]
    assert [(a, b) for a, b, _v, _c in cp.links] == [(2, 4), (6, 8)]
    s = tc.survey(feats(EID_ROWS))
    assert (s.n_intact, s.n_solo, s.n_fragment, s.n_gene, s.n_gene_disrupted, s.n_te) == \
        (4, 2, 3, 2, 2, 8)


def test_eid_rows_need_no_name_parse(capsys):
    # the deep nesting that stops the name search (test_search_limits_are_reported) is read
    # from its eids without a warning
    t = _deep_helitron_stack()
    f = t.bed_features("chr1")
    cp = tc.ChromParse(f)
    assert capsys.readouterr().err == ""
    assert cp.categories == [t.category(r) for r in t.features("chr1")]


def test_a_legacy_bed_gets_element_ids_from_names():
    # CASE1 elements by first piece: Y {0,4}, Hel {1,3}, Z {2}, Y {5,7,9}, Hel {6}, Z {8}
    f = tc.classify(feats(CASE1))
    assert [x.eid for x in f] == ["e0.0", "e0.1", "e0.2", "e0.1", "e0.0",
                                  "e0.3", "e0.4", "e0.3", "e0.5", "e0.3"]
    assert [x.name for x in f] == [r.split("\t")[3] for r in CASE1]
    # read again from its eids, the BED reads the same
    again = tc.classify([tc.Feature(x.chrom, x.start, x.end, x.name, x.tsd, x.strand, eid=x.eid)
                         for x in f])
    assert [x.category for x in again] == [x.category for x in f]
    assert tc.ChromParse(feats(CASE1)).legacy


def test_legacy_gene_pieces_share_their_gene_name():
    rows = [("chr1", 0, 10, "gene3;CUT_BY:X#DNA/DTA", "NA", "+"),
            ("chr1", 10, 20, "Y#DNA/DTA", "ACG", "+"),               # not gene3's cutter by name
            ("chr1", 25, 30, "gene3", "NA", "+"),                    # a piece named plain gene3
            ("chr1", 40, 50, "gene4;CUT_BY:X#DNA/DTA", "NA", "+")]   # one row: whole
    f = tc.classify(feats(rows))
    assert [x.category for x in f] == [C.GENE_DISRUPTED, C.INTACT, C.GENE_DISRUPTED, C.GENE]
    assert [x.eid for x in f] == ["e0.0", "e0.1", "e0.0", "e0.2"]


def test_legacy_te_pieces_whose_partners_cannot_be_found_stay_fragments():
    # a TE not nested in anything with a CUT_BY token was cut; no cutter by name lies
    # between it and a same-named piece, so the conversion marks it _FRAG
    rows = [("chr1", 0, 30, "Y#DNA/DTA;CUT_BY:X#DNA/DTC", "ACGTA", "+"),
            ("chr1", 30, 60, "Q#DNA/DTT", "GG", "+"),
            ("chr1", 65, 90, "Y#DNA/DTA;CUT_BY:X#DNA/DTC", "ACGTA", "+"),
            ("chr1", 100, 130, "S#LTR/Copia~LTRlen:9_SOLO;CUT_BY:X#DNA/DTC", "TTTTT", "-"),
            ("chr1", 140, 160, "N#DNA/DTA;NESTED_IN:H#DNA/DTT;CUT_BY:X#DNA/DTC", "CCC", "+")]
    f = tc.classify(feats(rows))
    assert [x.name for x in f] == ["Y_FRAG#DNA/DTA;CUT_BY:X#DNA/DTC", "Q#DNA/DTT",
                                   "Y_FRAG#DNA/DTA;CUT_BY:X#DNA/DTC",
                                   "S_FRAG#LTR/Copia~LTRlen:9_SOLO;CUT_BY:X#DNA/DTC",
                                   "N#DNA/DTA;NESTED_IN:H#DNA/DTT;CUT_BY:X#DNA/DTC"]
    assert [x.category for x in f] == [C.FRAGMENT, C.INTACT, C.FRAGMENT, C.FRAGMENT, C.INTACT]
    assert len({x.eid for x in f}) == 5


def test_read_bed_reads_element_ids(tmp_path):
    p = tmp_path / "e.bed"
    p.write_text("chr1\t0\t10\tgene1\tNA\t+\te0.0\n"
                 "chr1\t10\t20\tA#DNA/DTA\tACG\t-\te3.1\tx\ty\n")
    f = tc.read_bed(p)
    assert [(x.eid, x.extra) for x in f] == [("e0.0", ()), ("e3.1", ("x", "y"))]
    assert f[1].bed7() == "chr1\t10\t20\tA#DNA/DTA\tACG\t-\te3.1"
    assert f[1].bed6() == "chr1\t10\t20\tA#DNA/DTA\tACG\t-"
    with pytest.raises(ValueError, match="element ID"):
        tc.Feature("chr1", 0, 5, "gene1", "NA", "+").bed7()


def test_read_bed_refuses_rows_with_and_without_element_ids(tmp_path, capsys):
    p = tmp_path / "m.bed"
    p.write_text("chr1\t0\t10\tgene1\tNA\t+\te0.0\n"
                 "chr1\t10\t20\tA#DNA/DTA\tACG\t-\tnew_TE\n"
                 "chr1\t20\t30\tB#DNA/DTA\tACG\t-\te2.0\n")
    with pytest.raises(tc.BedFormatError, match=r"m.bed:2: .*element ID.*line 1"):
        tc.read_bed(p)
    assert [x.eid for x in tc.read_bed(p, strict=False)] == ["e0.0", "e2.0"]
    assert "2 rows with element IDs and 1 without" in capsys.readouterr().err
    with pytest.raises(tc.BedFormatError, match="element ID"):
        tc.ChromParse(feats([EID_ROWS[0], ("chr1", 30, 40, "A#DNA/DTA", "NA", "+")]))


def assign_ids(src, dst, check=True):
    return subprocess.run([sys.executable, "-m", "printe.te_classify", "assign-ids",
                           "--bed", str(src), "--out", str(dst)], capture_output=True, text=True,
                          check=check)


def test_assign_ids_converts_a_legacy_bed(tmp_path):
    legacy = tmp_path / "l.bed"
    legacy.write_text("# chrom\tstart\tend\tname\ttsd\tstrand\n"
                      + "".join(r + "\tnew_TE\n" for r in CASE1[:5]) + "".join(r + "\n" for r in CASE1[5:]))
    out = tmp_path / "o.bed"
    assign_ids(legacy, out)
    rows = [line.split("\t") for line in out.read_text().splitlines()]
    assert [r[:6] for r in rows] == [r.split("\t") for r in CASE1]
    assert [r[6] for r in rows] == ["e0.0", "e0.1", "e0.2", "e0.1", "e0.0",
                                    "e0.3", "e0.4", "e0.3", "e0.5", "e0.3"]
    assert {len(r) for r in rows} == {7}
    assert [f.category for f in tc.classify(tc.read_bed(out))] == cats(CASE1)
    assign_ids(legacy, legacy)                                   # onto itself
    assert legacy.read_bytes() == out.read_bytes()


def test_assign_ids_renumbers_every_element_to_generation_0(tmp_path):
    # elements of several generations; e5.1's pieces lie on both sides of e7.0
    src = tmp_path / "g.bed"
    src.write_text("chr1\t0\t10\tgene1\tNA\t+\te0.0\n"
                   "chr1\t10\t20\tA#DNA/DTA;CUT_BY:B#DNA/DTT\tACG\t+\te5.1\tx\n"
                   "chr1\t20\t30\tB#DNA/DTT;NESTED_IN:A#DNA/DTA\tGG\t+\te7.0\n"
                   "chr1\t33\t40\tA#DNA/DTA;CUT_BY:B#DNA/DTT\tACG\t+\te5.1\n"
                   "chr1\t50\t60\tC#DNA/DTA\tTTT\t-\te2.3\n"
                   "chr2\t0\t10\tC#DNA/DTA\tTTT\t+\te300.4\n")
    out = tmp_path / "o.bed"
    assign_ids(src, out)
    rows = [line.split("\t") for line in out.read_text().splitlines()]
    assert {len(r) for r in rows} == {7}
    assert [r[:6] for r in rows] == [line.split("\t")[:6] for line in src.read_text().splitlines()]
    assert [r[6] for r in rows] == ["e0.0", "e0.1", "e0.2", "e0.1", "e0.3", "e0.0"]
    # an already generation-0 BED is written again byte for byte
    again = tmp_path / "again.bed"
    assign_ids(out, again)
    assert again.read_bytes() == out.read_bytes()
    assign_ids(out, out)
    assert out.read_bytes() == again.read_bytes()
    help_text = subprocess.run([sys.executable, "-m", "printe.te_classify", "assign-ids", "--help"],
                               capture_output=True, text=True, check=True).stdout
    assert "generation-0" in help_text and "renumber" in help_text


def test_legacy_genes_of_one_name_on_two_strands_are_two_genes(tmp_path):
    src = tmp_path / "dup7.bed"
    src.write_text("chr1\t0\t10\tgene7\tNA\t+\nchr1\t50\t60\tgene7\tNA\t-\n")
    f = tc.classify(tc.read_bed(src))
    assert [x.eid for x in f] == ["e0.0", "e0.1"] and [x.category for x in f] == [C.GENE, C.GENE]
    out = tmp_path / "o.bed"
    assign_ids(src, out)
    assert [x.eid for x in tc.read_bed(out)] == ["e0.0", "e0.1"]          # strict read accepts it


def test_assign_ids_writes_gzip_for_a_gz_output(tmp_path):
    import gzip
    src = tmp_path / "l.bed"
    src.write_text("".join(r + "\n" for r in CASE1))
    assign_ids(src, tmp_path / "plain.bed")
    assign_ids(src, tmp_path / "o.bed.gz")
    with gzip.open(tmp_path / "o.bed.gz", "rt") as fh:
        assert fh.read() == (tmp_path / "plain.bed").read_text()
    assert [(f.bed7()) for f in tc.read_bed(tmp_path / "o.bed.gz")] == \
        (tmp_path / "plain.bed").read_text().splitlines()
    first = (tmp_path / "o.bed.gz").read_bytes()
    assign_ids(src, tmp_path / "o.bed.gz")
    assert (tmp_path / "o.bed.gz").read_bytes() == first                   # no time stamp inside


def test_assign_ids_refuses_a_directory_as_output(tmp_path):
    src = tmp_path / "g.bed"
    src.write_text("chr1\t0\t10\tgene1\tNA\t+\n")
    (tmp_path / "out_dir").mkdir()
    p = assign_ids(src, tmp_path / "out_dir", check=False)
    assert p.returncode != 0 and "--out" in p.stderr and "out_dir" in p.stderr
    assert ".assign-ids." not in p.stderr


def test_assign_ids_error_names_the_output(tmp_path):
    src = tmp_path / "g.bed"
    src.write_text("chr1\t0\t10\tgene1\tNA\t+\n")
    p = assign_ids(src, tmp_path / "missing" / "o.bed", check=False)
    assert p.returncode != 0 and "--out" in p.stderr and "missing/o.bed" in p.stderr
    assert ".assign-ids." not in p.stderr


def test_a_cutter_serves_one_link_only():
    """Built with nest_inserter: Helitron row 1 ('-') is whole; rows 12 and 14
    ('-') are the pieces of another Helitron cut by row 13; GypY row 7 cut the '+' Helitron
    6|8. Row 7's name fits both strands, but one cutter makes one gap."""
    cp = tc.ChromParse(feats(CROSS_STRAND))
    assert cp.categories[1] is C.INTACT
    assert cp.siblings(12) == [14] and cp.siblings(6) == [8]
    assert cp.siblings(5) == [9, 11, 15] and cp.siblings(0) == [2, 4]


def test_pieces_of_one_te_share_their_nested_in_text():
    # same stems, but one host chain says Dta and the other Dta_FRAG: not pieces of one TE
    rows = [("chr1", 0, 20, "HelB#DNA/Helitron;NESTED_IN:Dta#DNA/DTA;CUT_BY:HelB#DNA/Helitron", "NA", "+"),
            ("chr1", 20, 40, "HelB#DNA/Helitron;NESTED_IN:HelB#DNA/Helitron;NESTED_IN:Dta_FRAG#DNA/DTA",
             "NA", "+"),
            ("chr1", 40, 60, "HelB#DNA/Helitron;NESTED_IN:Dta_FRAG#DNA/DTA;CUT_BY:HelB#DNA/Helitron",
             "NA", "+")]
    cp = tc.ChromParse(feats(rows))
    assert cp.links == [] and cp.categories == [C.INTACT] * 3


def test_join_names_drop_the_healed_cut():
    # the cut the two pieces share last is the one that split them
    assert tc.healed_cut("H#a/b;CUT_BY:X#c/d", "H#a/b;CUT_BY:X#c/d;CUT_BY:Y#e/f") == "X#c/d"
    assert tc.join_names("H#a/b;CUT_BY:X#c/d", "H#a/b;CUT_BY:X#c/d;CUT_BY:Y#e/f") == "H#a/b;CUT_BY:Y#e/f"
    # no shared prefix: the first cut both carry
    assert tc.healed_cut("H#a/b;CUT_BY:M#c/d;CUT_BY:Z#e/f", "H#a/b;CUT_BY:Z#e/f") == "Z#e/f"
    assert tc.join_names("H#a/b;CUT_BY:M#c/d;CUT_BY:Z#e/f", "H#a/b;CUT_BY:Z#e/f") == "H#a/b;CUT_BY:M#c/d"
    # nothing shared: nothing dropped; _FRAG on either side stays
    assert tc.healed_cut("H#a/b", "H_FRAG#a/b;CUT_BY:Z#e/f") == ""
    assert tc.join_names("H#a/b", "H_FRAG#a/b;CUT_BY:Z#e/f") == "H_FRAG#a/b;CUT_BY:Z#e/f"
    assert tc.join_names("N#a/b;NESTED_IN:P#x/y;CUT_BY:X#c/d", "N#a/b;NESTED_IN:P#x/y;CUT_BY:X#c/d") == \
        "N#a/b;NESTED_IN:P#x/y"


def _host_with_nested(chrom, at, host, tsd, nested, strand="+"):
    """Rows for a host cut by `nested` (the inserter's naming), starting at `at`."""
    return [
        (chrom, at, at + 50, f"{host};CUT_BY:{nested}", tsd, "+"),
        (chrom, at + 50, at + 90, f"{nested};NESTED_IN:{host}", "NA", strand),
        (chrom, at + 90, at + 150, f"{host};CUT_BY:{nested}", tsd, "+"),
    ]


def test_complete_helitrons_with_identical_names_stay_intact():
    # complete copies of one Helitron (TSD NA) nested in same-named hosts, one on the next
    # chromosome a few rows away: no pairing on names, TSD NA or line windows
    hel, host = "TE_00016449#DNA/Helitron", "Os3418#LTR/Copia~LTRlen:526"
    rows = (_host_with_nested("chr1", 100, host, "ACGTA", hel)
            + _host_with_nested("chr1", 400, host, "TTGCA", hel)
            + _host_with_nested("chr2", 100, host, "GGATC", hel))
    got = cats(rows)
    assert [g for r, g in zip(rows, got) if r[3].startswith("TE_")] == [C.INTACT] * 3
    assert [g for r, g in zip(rows, got) if r[3].startswith("Os")] == [C.FRAGMENT] * 6


CASE1 = """\
chr1	100	150	Y#LTR/Copia~LTRlen:40;CUT_BY:Hel#DNA/Helitron	CCCCC	+
chr1	150	190	Hel#DNA/Helitron;NESTED_IN:Y#LTR/Copia~LTRlen:40;CUT_BY:Z#LTR/Gypsy~LTRlen:30	NA	+
chr1	190	290	Z#LTR/Gypsy~LTRlen:30;NESTED_IN:Hel#DNA/Helitron;NESTED_IN:Y#LTR/Copia~LTRlen:40	AAAAA	+
chr1	295	375	Hel#DNA/Helitron;NESTED_IN:Y#LTR/Copia~LTRlen:40;CUT_BY:Z#LTR/Gypsy~LTRlen:30	NA	+
chr1	375	525	Y#LTR/Copia~LTRlen:40;CUT_BY:Hel#DNA/Helitron	CCCCC	+
chr1	1725	1745	Y#LTR/Copia~LTRlen:40;CUT_BY:Z#LTR/Gypsy~LTRlen:30;CUT_BY:Hel#DNA/Helitron	GGACA	+
chr1	1745	1865	Hel#DNA/Helitron;NESTED_IN:Y#LTR/Copia~LTRlen:40;CUT_BY:Z#LTR/Gypsy~LTRlen:30	NA	+
chr1	1865	1895	Y#LTR/Copia~LTRlen:40;CUT_BY:Z#LTR/Gypsy~LTRlen:30;CUT_BY:Hel#DNA/Helitron	GGACA	+
chr1	1895	1995	Z#LTR/Gypsy~LTRlen:30;NESTED_IN:Y#LTR/Copia~LTRlen:40	CCCCC	+
chr1	2000	2150	Y#LTR/Copia~LTRlen:40;CUT_BY:Z#LTR/Gypsy~LTRlen:30	GGACA	+
""".splitlines()


def test_case1_intact_helitron_sharing_a_name_with_two_pieces():
    # built with nest_inserter's naming: 1745-1865 is a complete Helitron nested in a Y
    # piece that Z had cut; 150-190 and 295-375 are the pieces of another Helitron cut by
    # Z (190-290). All three rows share name, TSD and strand.
    got = cats(CASE1)
    assert got[6] is C.INTACT
    assert got[1] is C.FRAGMENT and got[3] is C.FRAGMENT
    assert got[2] is C.INTACT and got[8] is C.INTACT
    assert tc.survey(feats(CASE1)).n_intact == 3


CASE2 = """\
chr1	105	205	Hel#DNA/Helitron;NESTED_IN:Y#DNA/Helitron;CUT_BY:Z#LTR/Gypsy~LTRlen:20	NA	+
chr1	205	265	Z#LTR/Gypsy~LTRlen:20;NESTED_IN:Hel#DNA/Helitron;NESTED_IN:Y#DNA/Helitron	AAAAA	+
chr1	270	275	Hel#DNA/Helitron;NESTED_IN:Y#DNA/Helitron;CUT_BY:Z#LTR/Gypsy~LTRlen:20	NA	+
chr1	275	335	Z#LTR/Gypsy~LTRlen:20;NESTED_IN:Hel#DNA/Helitron;NESTED_IN:Y#DNA/Helitron	AAAAA	+
chr1	340	440	Hel#DNA/Helitron;NESTED_IN:Y#DNA/Helitron;CUT_BY:Z#LTR/Gypsy~LTRlen:20	NA	+
""".splitlines()


def test_case2_tie_break_links_the_nearest_open_piece():
    # two histories give this exact BED (rows 1+3 one Helitron cut by row 2, or rows 3+5
    # one Helitron cut by row 4); the documented tie-break links rows 1 and 3
    f = feats(CASE2)
    cp = tc.ChromParse(f)
    assert [c for c in cp.categories] == [C.FRAGMENT, C.INTACT, C.FRAGMENT, C.INTACT, C.INTACT]
    assert cp.siblings(0) == [2] and cp.siblings(4) == []
    assert cp.nest_groups() == [(0, 1, 2)]


def test_pieces_need_their_cutter_between_them():
    rows = [("chr1", 0, 50, "Y#DNA/DTA;CUT_BY:X#DNA/DTC", "ACGTA", "+"),
            ("chr1", 60, 90, "X#DNA/DTC;NESTED_IN:Y#DNA/DTA", "GGG", "+"),
            ("chr1", 95, 150, "Y#DNA/DTA;CUT_BY:X#DNA/DTC", "ACGTA", "+"),
            ("chr1", 200, 250, "Y#DNA/DTA;CUT_BY:X#DNA/DTC", "TTTTT", "+")]
    cp = tc.ChromParse(feats(rows))
    assert cp.siblings(0) == [2] and cp.siblings(3) == []
    assert cp.nest_groups() == [(0, 1, 2)]
    assert tc.siblings(feats(rows), 2) == [0]
    assert tc.nest_groups(feats(rows)) == [(0, 1, 2)]


def test_nested_piece_needs_a_sibling_to_be_a_fragment():
    # X nested in Y, then cut by W: both X pieces are fragments, W is intact
    rows = [("chr1", 0, 40, "Y#DNA/DTA;CUT_BY:X#DNA/DTC", "ACGTA", "+"),
            ("chr1", 40, 60, "X#DNA/DTC;NESTED_IN:Y#DNA/DTA;CUT_BY:W#DNA/Helitron", "CAT", "-"),
            ("chr1", 60, 100, "W#DNA/Helitron;NESTED_IN:X#DNA/DTC;NESTED_IN:Y#DNA/DTA", "NA", "+"),
            ("chr1", 100, 120, "X#DNA/DTC;NESTED_IN:Y#DNA/DTA;CUT_BY:W#DNA/Helitron", "CAT", "-"),
            ("chr1", 123, 160, "Y#DNA/DTA;CUT_BY:X#DNA/DTC", "ACGTA", "+")]
    assert cats(rows) == [C.FRAGMENT, C.FRAGMENT, C.INTACT, C.FRAGMENT, C.FRAGMENT]
    # one X piece alone (its sibling elsewhere would carry _FRAG after a deletion): the
    # CUT_BY:W token then belongs to nothing on the chromosome and X reads as intact
    assert cats(rows[1:2]) == [C.INTACT]


def test_gff_to_bed_names():
    rows = [
        ("S1", 430, 2070, "TE0000001_FRAG#LTR/unknown", "NA", "-"),
        ("S1", 2070, 2400, "TE0000002#DNA/DTA", "NA", "+"),
        ("S1", 8960, 9565, "TE0000004_FRAG#LTR/unknown;CUT_BY:TE_00000004_INT#LTR/Copia", "NA", "+"),
        ("S1", 9565, 10057, "TEn000001_FRAG#LTR/Copia;NESTED_IN:TE0000004#LTR/unknown", "NA", "-"),
        ("S1", 10061, 10743, "TE0000004_FRAG#LTR/unknown;CUT_BY:TE_00000004_INT#LTR/Copia", "NA", "+"),
        ("S1", 11000, 12000, "TE0000005#LTR/Copia;CUT_BY:TE_00000009_INT#LTR/Copia", "NA", "+"),
        ("S1", 12000, 12500, "TEn000002#DNA/DTA;NESTED_IN:TE0000005#LTR/Copia", "NA", "+"),
        ("S1", 13000, 13500, "TEn000003#DNA/DTA;CUT_BY:TE_00000011_INT#LTR/Copia;"
                             "NESTED_IN:TE0000005#LTR/Copia", "NA", "+"),
    ]
    assert cats(rows) == [C.FRAGMENT, C.INTACT, C.FRAGMENT, C.FRAGMENT, C.FRAGMENT,
                          C.FRAGMENT, C.INTACT, C.FRAGMENT]


def test_merge_name_keeps_tags_and_tails():
    # the host keeps its NESTED_IN chain and other cuts; only the healed cut goes
    left = "M#DNA/DTA;NESTED_IN:P#LTR/Copia;NESTED_IN:Q#DNA/DTT;CUT_BY:A#x/y;CUT_BY:B#x/y"
    right = "M#DNA/DTA;NESTED_IN:P#LTR/Copia;NESTED_IN:Q#DNA/DTT;CUT_BY:A#x/y;CUT_BY:B#x/y"
    assert tc.merge_name(left, right, "B#x/y;NESTED_IN:M#DNA/DTA") == \
        "M#DNA/DTA;NESTED_IN:P#LTR/Copia;NESTED_IN:Q#DNA/DTT;CUT_BY:A#x/y"
    # the shared cuts once, then the cuts of each side
    assert tc.merge_name("H#a/b;CUT_BY:D#c/d;CUT_BY:E#c/d", "H#a/b;CUT_BY:D#c/d;CUT_BY:C#c/d",
                         "D#c/d") == "H#a/b;CUT_BY:E#c/d;CUT_BY:C#c/d"
    # the same element cut the host twice: one of its cuts stays
    assert tc.merge_name("H#a/b;CUT_BY:X#c/d;CUT_BY:X#c/d", "H#a/b;CUT_BY:X#c/d", "X#c/d") == \
        "H#a/b;CUT_BY:X#c/d"
    assert tc.merge_name("H#a/b;CUT_BY:X#c/d", "H#a/b;CUT_BY:X#c/d", "X_FRAG#c/d") == "H#a/b"
    # a fragment on either side makes a fragment
    assert tc.merge_name("H#a/b;CUT_BY:X#c/d", "H_FRAG#a/b;CUT_BY:X#c/d", "X#c/d") == "H_FRAG#a/b"


def test_remove_cut_drops_one_own_cut():
    assert tc.remove_cut("H#a/b;CUT_BY:M#c/d;CUT_BY:Z#e/f", "M#c/d") == "H#a/b;CUT_BY:Z#e/f"
    assert tc.remove_cut("H#a/b;CUT_BY:Z#e/f", "M#c/d") == "H#a/b;CUT_BY:Z#e/f"
    nested = "W#e/f;NESTED_IN:H#a/b;CUT_BY:M#c/d"
    assert tc.remove_cut(nested, "M#c/d") == "W#e/f;NESTED_IN:H#a/b"


def test_read_bed(tmp_path, capsys):
    p = tmp_path / "x.bed"
    p.write_text("# header line\n"
                 "chr1\t0\t10\tgene1\tNA\t+\tnew_TE\n"
                 "\n"
                 "chr1\t10\t20\tA#DNA/DTA\tACG\t-\n")
    f = tc.read_bed(p)
    assert [(x.chrom, x.start, x.end, x.name, x.tsd, x.strand, x.extra) for x in f] == [
        ("chr1", 0, 10, "gene1", "NA", "+", ("new_TE",)),
        ("chr1", 10, 20, "A#DNA/DTA", "ACG", "-", ())]
    assert f[0].lineno == 2 and f[0].bed6() == "chr1\t0\t10\tgene1\tNA\t+"
    assert capsys.readouterr().err == ""


@pytest.mark.parametrize("col7", ["e00.1", "0.95", "new_TE:0", "", "E1.2"])
def test_a_seventh_column_that_is_no_eid_is_ignored_with_one_warning(tmp_path, capsys, col7):
    p = tmp_path / "s.bed"
    p.write_text("chr1\t0\t10\tgene1\tNA\t+\tnew_TE\n"
                 f"chr1\t10\t20\tA#DNA/DTA\tACG\t-\t{col7}\n"
                 f"chr1\t20\t30\tB#DNA/DTA\tACG\t-\t{col7}\n")
    f = tc.read_bed(p)
    assert [x.eid for x in f] == [None] * 3
    err = capsys.readouterr().err
    assert err.count("\n") == 1 and "s.bed:2" in err and "element ID" in err


def test_read_bed_without_strict_keeps_the_kind_most_rows_have(tmp_path, capsys):
    p = tmp_path / "k.bed"
    p.write_text("chr1\t0\t10\tgene1\tNA\t+\n"
                 "chr1\t10\t20\tA#DNA/DTA\tACG\t-\te1.0\n"
                 "chr1\t20\t30\tB#DNA/DTA\tACG\t-\te1.1\n")
    assert [x.eid for x in tc.read_bed(p, strict=False)] == ["e1.0", "e1.1"]
    err = capsys.readouterr().err
    assert err.count("\n") == 1 and "2 rows with element IDs and 1 without" in err


@pytest.mark.parametrize("second,what", [
    ("A#DNA/DTA;CUT_BY:X#DNA/DTT\tTTT\t+", "TSD"),
    ("A#DNA/DTA;CUT_BY:X#DNA/DTT\tACG\t-", "strand"),
    ("B#DNA/DTA;CUT_BY:X#DNA/DTT\tACG\t+", "name"),
    ("gene4\tACG\t+", "gene"),
    ("A#DNA/DTT;CUT_BY:X#DNA/DTT\tACG\t+", "family"),
])
def test_rows_sharing_an_eid_must_agree(tmp_path, capsys, second, what):
    p = tmp_path / "c.bed"
    p.write_text("chr1\t0\t10\tA#DNA/DTA;CUT_BY:X#DNA/DTT\tACG\t+\te1.0\n"
                 "chr1\t10\t20\tX#DNA/DTT;NESTED_IN:A#DNA/DTA\tGG\t+\te2.0\n"
                 f"chr1\t25\t30\t{second}\te1.0\n")
    with pytest.raises(tc.BedFormatError, match=rf"c.bed:3: .*e1.0.*{what}.*line 1"):
        tc.read_bed(p)
    assert len(tc.read_bed(p, strict=False)) == 3
    assert "e1.0" in capsys.readouterr().err


def test_rows_of_one_element_may_differ_in_the_frag_mark(tmp_path):
    p = tmp_path / "f.bed"
    p.write_text("chr1\t0\t10\tA_FRAG#DNA/DTA\tACG\t+\te1.0\n"
                 "chr1\t10\t20\tX#DNA/DTT\tGG\t+\te2.0\n"
                 "chr1\t25\t30\tA#DNA/DTA\tACG\t+\te1.0\n")
    assert len(tc.read_bed(p)) == 3


def test_classify_and_survey_refuse_features_with_and_without_eids():
    mixed = feats([("chr1", 0, 10, "gene1", "NA", "+", "e0.0"), ("chr2", 0, 10, "gene2", "NA", "+")])
    for fn in (tc.classify, tc.survey):
        with pytest.raises(ValueError, match="element ID"):
            fn(mixed)
    assert all(f.category is None for f in mixed) and [f.eid for f in mixed] == ["e0.0", None]


@pytest.mark.parametrize("row,msg", [
    ("chr1 0 10 gene1 NA +", "6 tab-separated columns"),
    ("chr1\t0\t10\tgene1\tNA", "6 tab-separated columns"),
    ("chr1\tx\t10\tgene1\tNA\t+", "integers"),
    ("chr1\t10\t10\tgene1\tNA\t+", "start < end"),
    ("chr1\t0\t10\tgene1\tNA\t.", "strand"),
])
def test_read_bed_fails_fast_with_file_and_line(tmp_path, row, msg):
    p = tmp_path / "bad.bed"
    p.write_text("chr1\t0\t5\tgene1\tNA\t+\n" + row + "\n")
    with pytest.raises(tc.BedFormatError, match=rf"bad.bed:2: .*{msg}"):
        tc.read_bed(p)
    assert len(tc.read_bed(p, strict=False)) == 1


def test_survey_and_cli(tmp_path):
    rows = CASE1 + ["chr2\t0\t80\tgene1\tNA\t+",
                    "chr2\t100\t130\tE#LTR/Copia~LTRlen:30_SOLO\tACGTA\t+"]
    s = tc.survey(feats(rows))
    # TEs: two Y copies, a Helitron in two pieces, a complete Helitron, two Z, the solo
    assert (s.n_intact, s.n_solo, s.n_gene, s.n_gene_disrupted, s.n_te) == (3, 1, 1, 0, 7)
    assert s.n_fragment == 7
    assert s.intact_by_family == {("DNA", "Helitron"): 1, ("LTR", "Gypsy"): 2}
    p = tmp_path / "s.bed"
    p.write_text("\n".join(rows) + "\n")
    out = subprocess.run([sys.executable, "-m", "printe.te_classify", "survey", "--bed", str(p)],
                         capture_output=True, text=True, check=True).stdout
    assert out == "intact\t3\nte\t7\n"


def test_cli_reports_a_bad_bed(tmp_path):
    p = tmp_path / "b.bed"
    p.write_text("chr1\t5\t1\tgene1\tNA\t+\n")
    r = subprocess.run([sys.executable, "-m", "printe.te_classify", "survey", "--bed", str(p)],
                       capture_output=True, text=True)
    assert r.returncode != 0 and "b.bed:1:" in r.stderr


CROSS_STRAND = [
    ("chr1", 100, 120, "CopX#LTR/Copia~LTRlen:30;CUT_BY:GypY#LTR/Gypsy~LTRlen:40;CUT_BY:HelA#DNA/Helitron", "AAAAA", "+"),
    ("chr1", 120, 180, "HelA#DNA/Helitron;NESTED_IN:CopX#LTR/Copia~LTRlen:30;CUT_BY:GypY#LTR/Gypsy~LTRlen:40", "NA", "-"),
    ("chr1", 180, 210, "CopX#LTR/Copia~LTRlen:30;CUT_BY:GypY#LTR/Gypsy~LTRlen:40;CUT_BY:HelA#DNA/Helitron", "AAAAA", "+"),
    ("chr1", 210, 290, "GypY#LTR/Gypsy~LTRlen:40;NESTED_IN:CopX#LTR/Copia~LTRlen:30", "CGTAC", "+"),
    ("chr1", 295, 445, "CopX#LTR/Copia~LTRlen:30;CUT_BY:GypY#LTR/Gypsy~LTRlen:40", "AAAAA", "+"),
    ("chr1", 1145, 1165, "CopX#LTR/Copia~LTRlen:30;CUT_BY:GypY#LTR/Gypsy~LTRlen:40;CUT_BY:HelA#DNA/Helitron", "TTTTT", "+"),
    ("chr1", 1165, 1195, "HelA#DNA/Helitron;NESTED_IN:CopX#LTR/Copia~LTRlen:30;CUT_BY:GypY#LTR/Gypsy~LTRlen:40;"
                         "CUT_BY:GypY#LTR/Gypsy~LTRlen:40", "NA", "+"),
    ("chr1", 1195, 1275, "GypY#LTR/Gypsy~LTRlen:40;NESTED_IN:HelA#DNA/Helitron;NESTED_IN:CopX#LTR/Copia~LTRlen:30;"
                         "CUT_BY:GypY#LTR/Gypsy~LTRlen:40", "CCCCC", "+"),
    ("chr1", 1280, 1310, "HelA#DNA/Helitron;NESTED_IN:CopX#LTR/Copia~LTRlen:30;CUT_BY:GypY#LTR/Gypsy~LTRlen:40;"
                         "CUT_BY:GypY#LTR/Gypsy~LTRlen:40", "NA", "+"),
    ("chr1", 1310, 1340, "CopX#LTR/Copia~LTRlen:30;CUT_BY:GypY#LTR/Gypsy~LTRlen:40;CUT_BY:HelA#DNA/Helitron", "TTTTT", "+"),
    ("chr1", 1340, 1420, "GypY#LTR/Gypsy~LTRlen:40;NESTED_IN:CopX#LTR/Copia~LTRlen:30", "CGTAC", "+"),
    ("chr1", 1425, 1445, "CopX#LTR/Copia~LTRlen:30;CUT_BY:GypY#LTR/Gypsy~LTRlen:40;CUT_BY:HelA#DNA/Helitron", "TTTTT", "+"),
    ("chr1", 1445, 1475, "HelA#DNA/Helitron;NESTED_IN:CopX#LTR/Copia~LTRlen:30;CUT_BY:GypY#LTR/Gypsy~LTRlen:40;"
                         "CUT_BY:HelA#DNA/Helitron", "NA", "-"),
    ("chr1", 1475, 1535, "HelA#DNA/Helitron;NESTED_IN:HelA#DNA/Helitron;NESTED_IN:CopX#LTR/Copia~LTRlen:30;"
                         "CUT_BY:GypY#LTR/Gypsy~LTRlen:40", "NA", "+"),
    ("chr1", 1535, 1565, "HelA#DNA/Helitron;NESTED_IN:CopX#LTR/Copia~LTRlen:30;CUT_BY:GypY#LTR/Gypsy~LTRlen:40;"
                         "CUT_BY:HelA#DNA/Helitron", "NA", "-"),
    ("chr1", 1565, 1695, "CopX#LTR/Copia~LTRlen:30;CUT_BY:GypY#LTR/Gypsy~LTRlen:40;CUT_BY:HelA#DNA/Helitron", "TTTTT", "+"),
]


# ---------------------------------------------------------------------------------
# Against a reference that knows every piece's element
# ---------------------------------------------------------------------------------

def test_eid_beds_classify_exactly_like_the_true_history():
    """Seeds 0-39, 20 steps of insertions and deletions each: categories and pieces read
    from the eids agree with the true history on every feature, with no exceptions."""
    n = Counter()

    def check(t, _rnd):
        for chrom in sorted(t.feats):
            recs = t.features(chrom)
            cp = tc.ChromParse(t.bed_features(chrom))
            assert cp.categories == [t.category(r) for r in recs]
            sib = [[j for j, q in enumerate(recs) if q["cid"] == r["cid"] and j != k]
                   for k, r in enumerate(recs)]
            assert [cp.siblings(k) for k in range(len(recs))] == sib
            n["features"] += len(recs)
            n["pieces"] += sum(1 for s in sib if s)
    for seed in range(40):
        random_history(seed, 20, on_round=check)
    assert n["features"] > 60000 and n["pieces"] > 10000


def _pairs(idx, group):
    """Consecutive members (row indices) of each group of idx (row order); group[k] names
    the group of row k."""
    last, out = {}, set()
    for k in idx:
        g = group[k]
        if g in last:
            out.add((last[g], k))
        last[g] = k
    return out


def legacy_conversion_errors(t, n):
    """Read every chromosome of t without its eids; count the conversion's disagreements with
    the true history: TE links (consecutive pieces of one TE) missed and extra, and
    categories (want read as got). Gene pieces must be grouped exactly."""
    for chrom in sorted(t.feats):
        recs = t.features(chrom)
        cp = tc.ChromParse(t.bed_features(chrom, eids=False))
        tes = [k for k, r in enumerate(recs) if "#" in r["name"].split(";")[0]]
        genes = [k for k, r in enumerate(recs) if "#" not in r["name"].split(";")[0]]
        cids = [r["cid"] for r in recs]
        true = _pairs(tes, cids)
        got = _pairs(tes, cp.eids)
        n["true TE links"] += len(true)
        n["found TE links"] += len(got)
        n["missed TE links"] += len(true - got)
        n["extra TE links"] += len(got - true)
        assert _pairs(genes, cids) == _pairs(genes, cp.eids)
        for k, r in enumerate(recs):
            n["features"] += 1
            want, got_cat = t.category(r), cp.categories[k]
            if want is not got_cat:
                n[f"{want.value} read as {got_cat.value}"] += 1


# Rate bounds of the legacy conversion, about twice the rates measured on these seeds
# (extra and missed per link, category errors per feature; measured after deletions: 1.05%,
# 5.0%, 0, 0.34%, 0.05%; insertions only: 0, 0.013%, 0, 0, 0).
LEGACY_DEL = {"extra": 0.025, "missed": 0.10, "intact->fragment": 1e-4, "fragment->intact": 0.007,
              "other": 1e-3}
LEGACY_INS = {"extra": 1e-4, "missed": 3e-4, "intact->fragment": 1e-4, "fragment->intact": 1e-4,
              "other": 1e-4}


def _check_rates(n, bound):
    assert n["features"] > 40000 and n["true TE links"] > 5000, dict(n)
    assert n["extra TE links"] <= bound["extra"] * n["found TE links"], dict(n)
    assert n["missed TE links"] <= bound["missed"] * n["true TE links"], dict(n)
    assert n["intact read as fragment"] <= bound["intact->fragment"] * n["features"], dict(n)
    assert n["fragment read as intact"] <= bound["fragment->intact"] * n["features"], dict(n)
    other = sum(v for k, v in n.items() if " read as " in k) - n["intact read as fragment"] \
        - n["fragment read as intact"]
    assert other <= bound["other"] * n["features"], dict(n)


def test_legacy_conversion_after_insertions_and_deletions():
    """Seeds 0-29, 20 steps each, every step read without its eids. Names cannot link pieces
    whose cutter is gone, so links are missed; the measured rates are bounded."""
    n = Counter()
    for seed in range(30):
        random_history(seed, 20, on_round=lambda t, _r: legacy_conversion_errors(t, n))
    _check_rates(n, LEGACY_DEL)


def test_legacy_conversion_of_insertion_only_histories():
    """Seeds 0-29, 20 steps of insertions only (a burn-in BED): every cutter is still
    between its pieces; the measured rates are bounded."""
    n = Counter()
    for seed in range(30):
        random_history(seed, 20, del_per_round=0,
                       on_round=lambda t, _r: legacy_conversion_errors(t, n))
    _check_rates(n, LEGACY_INS)


def _cpu_time(fn):
    t0 = time.process_time()                    # CPU time of this process, not wall time
    out = fn()
    return time.process_time() - t0, out


def _same_named_pieces(n):
    rows, at = [], 0
    for _ in range(n):
        rows += [("chr1", at, at + 20, "H#DNA/Helitron;CUT_BY:Z#LTR/Gypsy", "NA", "+"),
                 ("chr1", at + 20, at + 40, "Z#LTR/Gypsy;NESTED_IN:H#DNA/Helitron", "AAAAA", "+"),
                 ("chr1", at + 45, at + 60, "H#DNA/Helitron;CUT_BY:Z#LTR/Gypsy", "NA", "+")]
        at += 100
    return feats(rows)


def test_many_same_named_pieces_parse_in_linear_time():
    # 4x the pieces: linear about 4x the CPU time, quadratic 16x
    small, _ = _cpu_time(lambda: tc.ChromParse(_same_named_pieces(1000)))
    large, cp = _cpu_time(lambda: tc.ChromParse(_same_named_pieces(4000)))
    assert large < 9 * max(small, 1e-3)
    assert len(cp.links) == 4000 and all(b - a == 2 for a, b, _, _ in cp.links)


def _ltr_family_with_random_tsds(copies, seed=1):
    """One LTR family, random 5-bp TSDs (about 2,000 TSD-and-strand classes), each copy cut
    once by a nested DNA TE."""
    r = random.Random(seed)
    L, D = "L#LTR/Gypsy~LTRlen:300", "D#DNA/DTA"
    rows, at = [], 0
    prev = None
    for _ in range(copies):
        while True:                                  # neighboring copies differ, as in a genome
            tsd, st = "".join(r.choice("ACGT") for _ in range(5)), r.choice("+-")
            if (tsd, st) != prev:
                break
        prev = (tsd, st)
        rows += [("chr1", at, at + 400, f"{L};CUT_BY:{D}", tsd, st),
                 ("chr1", at + 400, at + 700, f"{D};NESTED_IN:{L}", "ACGTAC", "+"),
                 ("chr1", at + 706, at + 1300, f"{L};CUT_BY:{D}", tsd, st)]
        at += 1500
    return feats(rows)


def test_parse_time_grows_linearly_with_many_tsd_classes():
    timings = {}
    for copies in (5000, 40000):
        f = _ltr_family_with_random_tsds(copies)
        timings[len(f)], cp = _cpu_time(lambda f=f: tc.ChromParse(f))
        assert len(cp.links) == copies
        assert sum(c is C.FRAGMENT for c in cp.categories) == 2 * copies
    small, large = timings[15000], timings[120000]
    assert large < 24 * small                                   # 8x the rows (quadratic: 64x)


def _deep_helitron_stack():
    """Eight same-type Helitron copies open inside one another, deeper than the name search
    follows (inserter naming)."""
    t = Truth(random.Random(1), {"Y#LTR/Copia~LTRlen:30": "A" * 300, "H#DNA/Helitron": "C" * 120,
                                 "D#DNA/DTA": "G" * 60},
              {"Y#LTR/Copia~LTRlen:30": lambda _r: 5, "H#DNA/Helitron": lambda _r: 0,
               "D#DNA/DTA": lambda _r: 8}, {"chr1": 2000})
    pos = 500
    for _ in range(8):
        y = t.insert("chr1", "Y#LTR/Copia~LTRlen:30", pos, "+")
        h = t.insert("chr1", "H#DNA/Helitron", y["start"] + 100, "+")
        d = t.insert("chr1", "D#DNA/DTA", h["start"] + 60, "+")
        pos = d["start"]
    return t


def test_search_limits_are_reported_once(capsys):
    t = _deep_helitron_stack()
    cp = tc.ChromParse(t.bed_features("chr1", eids=False))
    err = capsys.readouterr().err
    assert "te_classify: chr1:" in err and "nesting limit" in err and err.count("\n") == 1
    assert "H#DNA/Helitron" in err and "local nesting structure determines the partner" in err
    recs = t.features("chr1")
    for k, r in enumerate(recs):                     # no link joins two different Helitrons
        if r["name"].startswith("H#"):
            assert all(recs[j]["cid"] == r["cid"] for j in cp.siblings(k))
    tc.ChromParse(feats(CASE1))
    assert capsys.readouterr().err == ""


def test_unresolved_link_conflicts_are_reported(capsys, monkeypatch):
    monkeypatch.setattr(tc, "_RESOLVE_ROUNDS", 0)
    cp = tc.ChromParse(feats(CROSS_STRAND))
    err = capsys.readouterr().err
    # links 1-12 and 6-8 both need row 7, the only cutter of their value between their pieces;
    # left in place, link 1-12 also joins rows 1 and 12 into one cutter element for the CopX
    # links 0-2 and 11-15. Links left in a conflict all go, and their pieces become _FRAG.
    assert "te_classify: chr1:" in err and "2 link conflict(s) left" in err and err.count("\n") == 1
    assert cp.siblings(1) == [] and cp.siblings(6) == [] and cp.siblings(0) == []
    assert cp.names[1].startswith("HelA_FRAG#") and cp.categories[1] is C.FRAGMENT


# ---------------------------------------------------------------------------------
# A search cut short by a limit keeps only links the BED's structure makes certain
# ---------------------------------------------------------------------------------

HEL, DTA, DTT = "Hel#DNA/Helitron", "D#DNA/DTA", "E#DNA/DTT"


def helitron_chain(copies, twice, seed):
    """Many same-family Helitron copies (TSD NA, one strand, top level), each cut by a DNA TE
    D; a share `twice` of them have the right piece cut again by E; some whole copies beside
    them (inserter naming). Returns the features and each row's copy (None: not a piece)."""
    r = random.Random(seed)
    rows, at = [], 0
    for c in range(copies):
        if r.random() < twice:
            rows += [(at, at + 20, f"{HEL};CUT_BY:{DTA}", "NA", "+", c),
                     (at + 20, at + 40, f"{DTA};NESTED_IN:{HEL}", "ACGTA", "+", None),
                     (at + 45, at + 55, f"{HEL};CUT_BY:{DTA};CUT_BY:{DTT}", "NA", "+", c),
                     (at + 55, at + 75, f"{DTT};NESTED_IN:{HEL};CUT_BY:{DTA}", "GGTCA", "-", None),
                     (at + 80, at + 90, f"{HEL};CUT_BY:{DTA};CUT_BY:{DTT}", "NA", "+", c)]
        else:
            rows += [(at, at + 20, f"{HEL};CUT_BY:{DTA}", "NA", "+", c),
                     (at + 20, at + 40, f"{DTA};NESTED_IN:{HEL}", "TTACG", "+", None),
                     (at + 45, at + 60, f"{HEL};CUT_BY:{DTA}", "NA", "+", c)]
        if r.random() < 0.2:
            rows.append((at + 95, at + 115, HEL, "NA", "+", None))
        at += 300
    return [tc.Feature("chr1", *x[:5]) for x in rows], [x[5] for x in rows]


@pytest.mark.parametrize("copies,twice", [(50, 0.5), (200, 0.05), (200, 0.2), (300, 0.5)])
def test_a_search_cut_short_keeps_only_unambiguous_links(capsys, copies, twice):
    f, copy_of = helitron_chain(copies, twice, seed=0)
    cp = tc.ChromParse(f)
    err = capsys.readouterr().err
    assert err.count("\n") == 1 and "Hel#DNA/Helitron" in err
    assert "local nesting structure determines the partner" in err
    for k in range(len(f)):
        want = [j for j in range(len(f)) if j != k and copy_of[k] is not None and copy_of[j] == copy_of[k]]
        assert cp.siblings(k) == want, k


def test_chains_of_unambiguous_links_must_come_from_successive_cuts(monkeypatch):
    # Q cut by D; P, of the same kind, inside Q's gap, cut by D and its right piece by E:
    # Q1 P1 Dp P2a Ep P2b Dq Q2. Read alone, P2b-Q2 (through Q's cutter) looks like P1-P2a,
    # so the two links of the shallowest cut in the chain P1-P2a-P2b-Q2 both go.
    monkeypatch.setattr(tc, "_MAX_OPEN", 0)          # every search of a kind is cut short
    rows = [("chr1", 0, 10, f"{HEL};CUT_BY:{DTA}", "NA", "+"),
            ("chr1", 10, 20, f"{HEL};CUT_BY:{DTA}", "NA", "+"),
            ("chr1", 20, 30, f"{DTA};NESTED_IN:{HEL}", "AAAAA", "+"),
            ("chr1", 35, 40, f"{HEL};CUT_BY:{DTA};CUT_BY:{DTT}", "NA", "+"),
            ("chr1", 40, 50, f"{DTT};NESTED_IN:{HEL};CUT_BY:{DTA}", "CCC", "+"),
            ("chr1", 53, 60, f"{HEL};CUT_BY:{DTA};CUT_BY:{DTT}", "NA", "+"),
            ("chr1", 60, 70, f"{DTA};NESTED_IN:{HEL}", "GGGGG", "+"),
            ("chr1", 75, 80, f"{HEL};CUT_BY:{DTA}", "NA", "+")]
    cp = tc.ChromParse(feats(rows))
    assert [(a, b) for a, b, _v, _c in cp.links] == [(3, 5)]
    assert [cp.names[k].startswith("Hel_FRAG#") for k in (0, 1, 3, 5, 7)] == [True, True, False, False, True]
    assert all(cp.categories[k] is C.FRAGMENT for k in (0, 1, 3, 5, 7))


def test_pieces_left_alone_by_a_search_cut_short_become_fragments(monkeypatch, capsys):
    # Helitrons nested in Y: rows 0, 2 and 4 could pair through either D cutter (two links of
    # the same cut on row 2), so both links go and the three pieces become _FRAG; row 6 has no
    # possible partner and may be whole (its CUT_BY can be its host's cut): it stays as it is
    monkeypatch.setattr(tc, "_MAX_OPEN", 0)
    Y = "Y#LTR/Copia~LTRlen:9"
    hel, d = f"{HEL};NESTED_IN:{Y};CUT_BY:{DTA}", f"{DTA};NESTED_IN:{HEL};NESTED_IN:{Y}"
    rows = [("chr1", 0, 10, hel, "NA", "+"), ("chr1", 10, 20, d, "AAAAA", "+"),
            ("chr1", 25, 30, hel, "NA", "+"), ("chr1", 30, 40, d, "CCCCC", "+"),
            ("chr1", 45, 50, hel, "NA", "+"), ("chr1", 60, 70, "G#DNA/DTT", "TTT", "+"),
            ("chr1", 80, 90, hel, "NA", "+")]
    cp = tc.ChromParse(feats(rows))
    assert [(a, b) for a, b, _v, _c in cp.links] == []
    assert [cp.names[k].startswith("Hel_FRAG#") for k in (0, 2, 4, 6)] == [True, True, True, False]
    assert [cp.categories[k] for k in (0, 2, 4, 6)] == [C.FRAGMENT] * 3 + [C.INTACT]
    assert "0 of 4 pieces linked; 3 marked _FRAG" in capsys.readouterr().err


# ---------------------------------------------------------------------------------
# Pieces the old exciser left side by side
# ---------------------------------------------------------------------------------

ALE = "OZ185641.1:20122266-20127208#LTR/Copia/Ale~LTRlen:153"
BIANCA = "OZ185641.1:20386488-20389463#LTR/Copia/Bianca~LTRlen:123"
IVANA = "CP094635.1:13205175-13209697#LTR/Copia/Ivana~LTRlen:223"
# a 1.0.4 BED (pilot turnover gen1335000_final.bed lines 62164-62167, shifted by -1974616):
# Ale cut by Bianca, Bianca deleted without a join, then Ale's left piece cut by Ivana
ADJACENT = [("chr3", 100, 1365, f"{ALE};CUT_BY:{BIANCA};CUT_BY:{IVANA}", "CTTTC", "+"),
            ("chr3", 1365, 5888, f"{IVANA};NESTED_IN:{ALE};CUT_BY:{BIANCA}", "TGTGG", "+"),
            ("chr3", 5893, 9058, f"{ALE};CUT_BY:{BIANCA};CUT_BY:{IVANA}", "CTTTC", "+"),
            ("chr3", 9064, 9577, f"{ALE};CUT_BY:{BIANCA}", "CTTTC", "+")]


def test_pieces_left_side_by_side_are_one_element():
    f = tc.classify(feats(ADJACENT))
    assert [x.eid for x in f] == ["e0.0", "e0.1", "e0.0", "e0.0"]
    assert [x.name for x in f] == [r[3] for r in ADJACENT]
    assert [x.category for x in f] == [C.FRAGMENT, C.INTACT, C.FRAGMENT, C.FRAGMENT]
    # with a TSD of NA, lying side by side is no evidence
    na = [r[:4] + ("NA",) + r[5:] if k != 1 else r for k, r in enumerate(ADJACENT)]
    f = tc.classify(feats(na))
    assert f[3].eid != f[2].eid and f[3].name.startswith("OZ185641.1:20122266-20127208_FRAG#")


def _side_by_side(gap, cut):
    """Two pieces of one Ale copy (one TSD) cut by `cut`, `gap` bp apart, nothing between."""
    return [("chr3", 100, 1365, f"{ALE};CUT_BY:{cut}", "CTTTC", "+"),
            ("chr3", 1365 + gap, 2000 + gap, f"{ALE};CUT_BY:{cut}", "CTTTC", "+")]


@pytest.mark.parametrize("gap,cut,linked", [
    (6, BIANCA, True),                   # Copia TSD 5 bp: the old exciser left 1 bp + the TSD copy
    (5, BIANCA, False),                  # a copy inserted at the end of another's TSD copy
    (0, BIANCA, False),
    (7, BIANCA, False),
    (1, "Hel#DNA/Helitron", True),       # a Helitron leaves no TSD copy: 1 bp
    (6, "Hel#DNA/Helitron", False),
    (6, "Odd#XYZ/Unknown", True),        # a family without a TSD rule: the default 5 bp
    (6, "Tx#DNA/DTA", True), (9, "Tx#DNA/DTA", True), (10, "Tx#DNA/DTA", False),   # DTA: 5-8 bp
])
def test_side_by_side_pieces_need_the_gap_an_old_deletion_leaves(gap, cut, linked):
    f = tc.classify(feats(_side_by_side(gap, cut)))
    assert (f[0].eid == f[1].eid) is linked
    assert all(x.category is C.FRAGMENT for x in f)


# ---------------------------------------------------------------------------------
# Names of a host healing cut by cut (readability)
# ---------------------------------------------------------------------------------

def test_join_names_of_a_host_cut_three_times_by_one_family():
    # H cut by X three times: L | X | Ra | X | Rb1 | X | Rb2
    one, two, three = (";".join(["H#a/b"] + ["CUT_BY:X#c/d"] * n) for n in (1, 2, 3))
    # the middle cut heals first, then the left one, then the right one
    mid = tc.join_names(two, three)
    assert mid == "H#a/b;CUT_BY:X#c/d;CUT_BY:X#c/d"
    left = tc.join_names(one, mid)
    assert left == "H#a/b;CUT_BY:X#c/d"
    whole = tc.join_names(left, three)
    assert whole == "H#a/b;CUT_BY:X#c/d;CUT_BY:X#c/d"
    assert tc.strip_own_cuts(whole) == "H#a/b"
    # healed from the right: each join keeps the cuts still around it
    right = tc.join_names(three, three)
    assert right == "H#a/b;CUT_BY:X#c/d;CUT_BY:X#c/d"
    assert tc.join_names(two, right) == "H#a/b;CUT_BY:X#c/d"
    assert tc.join_names(one, tc.join_names(two, right)) == "H#a/b"


def test_join_names_of_a_nested_host_cut_by_two_families():
    host = "N#a/b;NESTED_IN:P#x/y;CUT_BY:Q#x/y"           # P was cut by Q before N went in
    left, mid, right = f"{host};CUT_BY:X#c/d", f"{host};CUT_BY:X#c/d;CUT_BY:Z#e/f", \
        f"{host};CUT_BY:X#c/d;CUT_BY:Z#e/f"
    assert tc.join_names(mid, right) == f"{host};CUT_BY:X#c/d"
    assert tc.join_names(left, f"{host};CUT_BY:X#c/d") == host


def test_length_scale_is_the_95th_percentile_of_a_fasta(tmp_path):
    import gzip

    import numpy as np
    lengths = [37, 5000, 120, 880, 12000, 3, 640, 9100, 77, 2500, 4100]
    text = "".join(f">s{i}#LTR/Gypsy\n" + "\n".join(["A" * 60] * (n // 60) + ["A" * (n % 60)]) + "\n"
                   for i, n in enumerate(lengths))
    (tmp_path / "lib.fa").write_text(text)
    with gzip.open(tmp_path / "lib.fa.gz", "wt") as fh:
        fh.write(text)
    want = float(np.percentile(lengths, 95))
    assert tc.length_scale(tmp_path / "lib.fa") == pytest.approx(want)
    assert tc.length_scale(tmp_path / "lib.fa.gz") == pytest.approx(want)
    (tmp_path / "empty.fa").write_text("")
    with pytest.raises(tc.InputError):
        tc.length_scale(tmp_path / "empty.fa")
