from pathlib import Path

from printe.util.track1 import main

DATA = Path(__file__).resolve().parents[1] / "data" / "track1"
TREE = ("(Chis:8.9,(Atha:5.1,(Aare:2.435077,(Ahal:2.254267,Alyr:2.254267)"
        ":0.180810):2.664923):3.8):0;")


def test_check_reports_unmatched_tips(tmp_path, capsys):
    (tmp_path / "t.nwk").write_text("((A:1,B:1):1,C:2);\n")
    d = tmp_path / "fa"
    d.mkdir()
    (d / "A.fa").write_text(">x\nA\n")
    (d / "C.fa").write_text(">x\nA\n")
    (d / "Z.fa").write_text(">x\nA\n")
    rc = main(["check", "--newick", str(tmp_path / "t.nwk"), "--fasta-dir", str(d)])
    err = capsys.readouterr().err
    assert rc == 1
    assert "missing FASTA for tip(s): B" in err
    assert "FASTA with no tip in the tree: Z" in err


def test_check_passes(tmp_path, capsys):
    (tmp_path / "t.nwk").write_text("((A:1,B:1):1,C:2);\n")
    for n in "ABC":
        (tmp_path / f"{n}.fa").write_text(">x\nA\n")
    assert main(["check", "--newick", str(tmp_path / "t.nwk"),
                 "--fasta-dir", str(tmp_path)]) == 0


def test_node_picks_smallest_clade(capsys):
    nm = str(DATA / "node_map.tsv")
    assert main(["node", "--node-map", nm, "--tips", "Chis", "Atha"]) == 0
    assert capsys.readouterr().out.strip() == "6"
    assert main(["node", "--node-map", nm, "--tips", "Ahal", "Alyr"]) == 0
    assert capsys.readouterr().out.strip() == "9"


def test_node_unknown_tip_fails(capsys):
    rc = main(["node", "--node-map", str(DATA / "node_map.tsv"), "--tips", "Nope", "Atha"])
    assert rc == 1
    assert "Nope" in capsys.readouterr().err


def test_branch_sums_mrca_to_target(tmp_path, capsys):
    t = tmp_path / "t.nwk"
    t.write_text(TREE + "\n")
    assert main(["branch", "--newick", str(t), "--ancestor", "Chis", "Atha",
                 "--target", "Chis"]) == 0
    assert capsys.readouterr().out.strip() == "8.9"
    assert main(["branch", "--newick", str(t), "--ancestor", "Ahal", "Alyr",
                 "--target", "Ahal"]) == 0
    assert capsys.readouterr().out.strip() == "2.254267"


def test_branch_target_outside_clade_fails(tmp_path, capsys):
    t = tmp_path / "t.nwk"
    t.write_text(TREE + "\n")
    rc = main(["branch", "--newick", str(t), "--ancestor", "Ahal", "Alyr",
               "--target", "Chis"])
    assert rc == 1
    assert "Chis" in capsys.readouterr().err


def test_burnin_args_matches_v3_node6(tmp_path, capsys):
    out = tmp_path / "bins"
    rc = main(["burnin-args",
               "--sizes", str(DATA / "ancestral_genome_size.ancestral_genome_sizes.tsv"),
               "--ltr-sizes", str(DATA / "ancestral_ltrrt_size.ancestral_genome_sizes.tsv"),
               "--bins", str(DATA / "ancestral_summary_bins.node6.tsv"),
               "--node", "6", "--out-bins", str(out)])
    assert rc == 0
    lines = capsys.readouterr().out.split()
    assert "SIZE=44.96Mb" in lines
    assert "ITP=11.194" in lines
    assert "SIZE_CI_BP=21104868-95769200" in lines
    got = [line.split("\t") for line in out.read_text().splitlines()]
    exp = [line.split("\t") for line in (DATA / "ancestral.LTR.bins.freq").read_text().splitlines()]
    assert len(got) == len(exp) == 50
    assert abs(sum(float(r[2]) for r in got) - 1) < 1e-9
    for g, e in zip(got, exp):
        assert g[0] == e[0] and g[1] == e[1]
        assert abs(float(g[2]) - float(e[2])) < 5e-7


def test_burnin_args_unknown_node_fails(tmp_path, capsys):
    rc = main(["burnin-args",
               "--sizes", str(DATA / "ancestral_genome_size.ancestral_genome_sizes.tsv"),
               "--ltr-sizes", str(DATA / "ancestral_ltrrt_size.ancestral_genome_sizes.tsv"),
               "--bins", str(DATA / "ancestral_summary_bins.node6.tsv"),
               "--node", "99", "--out-bins", str(tmp_path / "b")])
    assert rc == 1
    assert "99" in capsys.readouterr().err


HDR = "#seq_id\tseq_len\tstatus\n"


def test_ratios_bp_shares(tmp_path, capsys):
    t1 = tmp_path / "a.tsv"
    t2 = tmp_path / "b.tsv"
    t1.write_text(HDR + "c:1-1000#LTR/Copia/Ale\t1000\tok\n"
                  "c:2001-4000#LTR/Gypsy/Tekay\t2000\tok\n")
    t2.write_text(HDR + "d:1-1000#LTR/Copia/Ale\t1000\tok\n"
                  "d:2001-3000#LTR/unknown\t1000\tok\n")
    out = tmp_path / "ratios.tsv"
    rc = main(["ratios", "--weights", "bp", "--ltr-tables", str(t1), str(t2),
               "--filler", "MITE/DTA", "-o", str(out)])
    assert rc == 0
    assert out.read_text().splitlines() == [
        "# TE_class\tTE_superfamily\tintact_frequency\tfragmented_frequency",
        "LTR\tCopia\t0.400000\t0",
        "LTR\tGypsy\t0.400000\t0",
        "LTR\tunknown\t0.200000\t0",
        "MITE\tDTA\t0\t1",
    ]


def _count_fixture(tmp_path):
    t = tmp_path / "a.tsv"
    t.write_text(HDR + "c:1-1000#LTR/Copia/Ale\t1000\tok\n"
                 "c:2001-3000#LTR/Copia/Ale\t1000\tok\n"
                 "c:4001-8000#LTR/Gypsy/Tekay\t4000\tok\n")
    return t


def test_ratios_count_shares(tmp_path):
    t = _count_fixture(tmp_path)
    out = tmp_path / "r.tsv"
    assert main(["ratios", "--weights", "count", "--ltr-tables", str(t),
                 "--filler", "MITE/DTA", "-o", str(out)]) == 0
    assert out.read_text().splitlines()[1:3] == [
        "LTR\tCopia\t0.666667\t0", "LTR\tGypsy\t0.333333\t0"]


def test_ratios_default_is_count(tmp_path):
    t = _count_fixture(tmp_path)
    out = tmp_path / "r.tsv"
    assert main(["ratios", "--ltr-tables", str(t), "--filler", "MITE/DTA",
                 "-o", str(out)]) == 0
    assert out.read_text().splitlines()[1] == "LTR\tCopia\t0.666667\t0"


def test_ratios_bp_mode_on_count_fixture(tmp_path):
    t = _count_fixture(tmp_path)
    out = tmp_path / "r.tsv"
    assert main(["ratios", "--weights", "bp", "--ltr-tables", str(t),
                 "--filler", "MITE/DTA", "-o", str(out)]) == 0
    assert out.read_text().splitlines()[1:3] == [
        "LTR\tCopia\t0.333333\t0", "LTR\tGypsy\t0.666667\t0"]


def test_ratios_rejects_headerless_table(tmp_path, capsys):
    t = tmp_path / "nohdr.tsv"
    t.write_text("c:1-1000#LTR/Copia/Ale\t1000\tok\n")
    rc = main(["ratios", "--ltr-tables", str(t), "--filler", "MITE/DTA",
               "-o", str(tmp_path / "r.tsv")])
    assert rc == 1
    assert "nohdr.tsv" in capsys.readouterr().err


def test_ratios_weights_sum_to_exactly_one(tmp_path):
    t = tmp_path / "a.tsv"
    t.write_text(HDR + "c:1-1000#LTR/Copia/Ale\t1000\tok\n"
                 "c:1-1000#LTR/Gypsy/Tekay\t1000\tok\n"
                 "c:1-1000#LTR/unknown\t1000\tok\n")
    out = tmp_path / "r.tsv"
    assert main(["ratios", "--ltr-tables", str(t), "--filler", "MITE/DTA",
                 "-o", str(out)]) == 0
    rows = [line.split("\t") for line in out.read_text().splitlines()[1:]]
    vals = sorted(r[2] for r in rows[:3])
    assert vals == ["0.333333", "0.333333", "0.333334"]
    assert sum(int(r[2].replace(".", "")) for r in rows) == 1000000


def test_node_nonnumeric_clade_size_fails_cleanly(tmp_path, capsys):
    nm = tmp_path / "node_map.tsv"
    nm.write_text("node_id\tclade_size\tclade_signature\tdescendant_tips\n"
                  "6\tfive\tx\tA;B\n")
    rc = main(["node", "--node-map", str(nm), "--tips", "A"])
    err = capsys.readouterr().err
    assert rc == 1
    assert "node_map.tsv" in err and "clade_size" in err
    assert "Traceback" not in err


def test_node_missing_file_fails_cleanly(tmp_path, capsys):
    rc = main(["node", "--node-map", str(tmp_path / "nope.tsv"), "--tips", "A"])
    err = capsys.readouterr().err
    assert rc == 1 and "nope.tsv" in err and "Traceback" not in err


def test_burnin_short_row_fails_cleanly(tmp_path, capsys):
    s = tmp_path / "sizes.tsv"
    s.write_text("node\trepresentative_tips\tlog10_est\tlog10_CI_lower\t"
                 "log10_CI_upper\tbp_est\tbp_CI_lower\tbp_CI_upper\n6\t(A, B)\t7\n")
    rc = main(["burnin-args", "--sizes", str(s), "--ltr-sizes", str(s),
               "--bins", str(DATA / "ancestral_summary_bins.node6.tsv"),
               "--node", "6", "--out-bins", str(tmp_path / "b")])
    err = capsys.readouterr().err
    assert rc == 1
    assert "sizes.tsv" in err and "line 2" in err
    assert "Traceback" not in err


def test_burnin_nonnumeric_bin_count_fails_cleanly(tmp_path, capsys):
    b = tmp_path / "bins.tsv"
    b.write_text("stat_type\tnode\tbin_start\tbin_end\test\n"
                 "bin_count\t6\t0\t0\tabc\n")
    rc = main(["burnin-args",
               "--sizes", str(DATA / "ancestral_genome_size.ancestral_genome_sizes.tsv"),
               "--ltr-sizes", str(DATA / "ancestral_ltrrt_size.ancestral_genome_sizes.tsv"),
               "--bins", str(b), "--node", "6", "--out-bins", str(tmp_path / "o")])
    err = capsys.readouterr().err
    assert rc == 1 and "bins.tsv" in err and "line 2" in err
    assert "Traceback" not in err
