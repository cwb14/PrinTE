from pathlib import Path

import pytest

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


# ---- burnin-args for a living genome (a digital replica) -----------------------------

LIVING_HDR = "#seq_id\tseq_len\tstatus\tp_dist\n"


def _living(tmp_path, rows, genome="ACGT" * 2500):
    """A 10 kb, two-sequence genome and an LTR_peel table of rows (seq_len, p_dist)."""
    fa = tmp_path / "g.fa"
    fa.write_text(f">c1\n{genome[:6000]}\n>c2\n{genome[6000:]}\n")
    table = tmp_path / "g_depth0_clean_ltr.tsv"
    table.write_text(LIVING_HDR + "".join(
        f"c1:{i * 1000 + 1}-{i * 1000 + n}#LTR/Copia/Ale\t{n}\tpass\t{p}\n"
        for i, (n, p) in enumerate(rows)))
    return fa, table


def test_burnin_args_for_a_living_genome(tmp_path, capsys):
    # 4 dated LTR-RTs (one of age 0), one without a p-distance, one too old to bin
    fa, table = _living(tmp_path, [(500, 0), (500, 0.01), (400, 0.01), (300, 0.12),
                                   (200, "NA"), (100, 0.3)])
    out = tmp_path / "replica.bins"
    rc = main(["burnin-args", "--genome", str(fa), "--ltr-table", str(table),
               "--out-bins", str(out)])
    cap = capsys.readouterr()
    assert rc == 0, cap.err
    assert cap.out == "SIZE=0.01Mb\nITP=20.000\n"   # 2,000 of 10,000 bp, every row counted
    assert "1 LTR-RT(s) without a numeric p_dist" in cap.err
    assert "1 LTR-RT(s) with a p_dist above --bin-max 0.15" in cap.err
    rows = [ln.split("\t") for ln in out.read_text().splitlines()]
    assert len(rows) == 50 and rows[0][:2] == ["0", "0"] and rows[1][0] == "1e-07"
    freqs = [float(r[2]) for r in rows]
    assert abs(sum(freqs) - 1) < 1e-12
    assert freqs[0] == 0.25 and freqs[4] == 0.5 and freqs[40] == 0.25
    # PrinTE reads it as a -mb file
    from printe.shared_ltr_inserter import parse_mutation_bins
    assert parse_mutation_bins(str(out))[-1]["cum"] == 1.0


def test_burnin_args_for_a_living_genome_reads_its_index_or_a_gzipped_fasta(tmp_path, capsys):
    import gzip
    fa, table = _living(tmp_path, [(1000, 0.02)])
    (tmp_path / "g.fa.fai").write_text("c1\t15000\t4\t6000\t6001\nc2\t5000\t6010\t4000\t4001\n")
    assert main(["burnin-args", "--genome", str(fa), "--ltr-table", str(table),
                 "--out-bins", str(tmp_path / "b")]) == 0
    assert "ITP=5.000" in capsys.readouterr().out   # the index says 20,000 bp
    gz = tmp_path / "h.fa.gz"
    with gzip.open(gz, "wt") as f:
        f.write(">c1\n" + "A" * 4000 + "\n")
    assert main(["burnin-args", "--genome", str(gz), "--ltr-table", str(table),
                 "--out-bins", str(tmp_path / "b")]) == 0
    assert "ITP=25.000" in capsys.readouterr().out


def test_burnin_args_takes_one_mode_whole(tmp_path, capsys):
    fa, table = _living(tmp_path, [(1000, 0.02)])
    for args, said in [
        (["--genome", str(fa), "--ltr-table", str(table), "--node", "6"], "not both"),
        (["--genome", str(fa)], "a living genome needs --ltr-table as well"),
        (["--node", "6"], "missing --sizes, --ltr-sizes, --bins"),
    ]:
        assert main(["burnin-args", *args, "--out-bins", str(tmp_path / "b")]) == 1
        err = capsys.readouterr().err
        assert said in err and "Traceback" not in err, err


def test_burnin_args_refuses_a_table_that_does_not_fit_the_genome(tmp_path, capsys):
    fa, table = _living(tmp_path, [(12000, 0.02)])
    assert main(["burnin-args", "--genome", str(fa), "--ltr-table", str(table),
                 "--out-bins", str(tmp_path / "b")]) == 1
    assert "are they the same genome?" in capsys.readouterr().err
    table.write_text("#seq_id\tseq_len\tstatus\nc1:1-100#LTR/Copia\t100\tpass\n")
    assert main(["burnin-args", "--genome", str(fa), "--ltr-table", str(table),
                 "--out-bins", str(tmp_path / "b")]) == 1
    assert "no 'p_dist' column" in capsys.readouterr().err
    fa, table = _living(tmp_path, [(100, "NA"), (100, 0.4)])
    assert main(["burnin-args", "--genome", str(fa), "--ltr-table", str(table),
                 "--out-bins", str(tmp_path / "b")]) == 1
    assert "no ages to bin" in capsys.readouterr().err


# ---- mistakes that used to print a number -------------------------------------------

def _node_args(tmp_path, sizes, ltr_sizes):
    return ["burnin-args", "--sizes", str(sizes), "--ltr-sizes", str(ltr_sizes),
            "--bins", str(DATA / "ancestral_summary_bins.node6.tsv"), "--node", "6",
            "--out-bins", str(tmp_path / "bins")]


def test_burnin_args_refuses_swapped_sizes(tmp_path, capsys):
    # --sizes and --ltr-sizes swapped gave SIZE=5.03Mb ITP=893.302 and status 0
    genome = DATA / "ancestral_genome_size.ancestral_genome_sizes.tsv"
    ltr = DATA / "ancestral_ltrrt_size.ancestral_genome_sizes.tsv"
    assert main(_node_args(tmp_path, ltr, genome)) == 1
    cap = capsys.readouterr()
    assert cap.out == ""
    assert "are --sizes and --ltr-sizes swapped?" in cap.err, cap.err
    assert not (tmp_path / "bins").exists()
    # the same file for both: ITP 100, no room for anything else
    assert main(_node_args(tmp_path, genome, genome)) == 1
    assert "swapped?" in capsys.readouterr().err


def test_burnin_args_refuses_a_living_genome_that_is_all_ltr_rts(tmp_path, capsys):
    fa, table = _living(tmp_path, [(5000, 0.01), (5000, 0.02)])   # 10,000 of 10,000 bp
    assert main(["burnin-args", "--genome", str(fa), "--ltr-table", str(table),
                 "--out-bins", str(tmp_path / "b")]) == 1
    cap = capsys.readouterr()
    assert cap.out == "" and "are they the same genome?" in cap.err, cap.err


@pytest.mark.parametrize("tree", ["((A,B),C);", "((A:0,B:0):0,C:0);"])
def test_branch_refuses_a_tree_without_branch_lengths(tmp_path, capsys, tree):
    t = tmp_path / "t.nwk"
    t.write_text(tree + "\n")
    assert main(["branch", "--newick", str(t), "--ancestor", "A", "C", "--target", "A"]) == 1
    cap = capsys.readouterr()
    assert cap.out == ""
    assert "no branch lengths" in cap.err and "millions of years" in cap.err, cap.err


@pytest.mark.parametrize("ancestor", [["Chis"], ["Chis", "Chis"]])
def test_branch_needs_two_different_ancestor_tips(tmp_path, capsys, ancestor):
    t = tmp_path / "t.nwk"
    t.write_text(TREE + "\n")
    assert main(["branch", "--newick", str(t), "--ancestor", *ancestor, "--target", "Chis"]) == 1
    cap = capsys.readouterr()
    assert cap.out == "" and "two different tips" in cap.err, cap.err


def test_branch_warns_when_the_tree_looks_dated_in_years(tmp_path, capsys):
    t = tmp_path / "t.nwk"
    t.write_text("((A:5100000,B:5100000):3800000,C:8900000);\n")
    assert main(["branch", "--newick", str(t), "--ancestor", "A", "C", "--target", "C"]) == 0
    cap = capsys.readouterr()
    assert cap.out.strip() == "8900000"
    assert "warning" in cap.err and "years" in cap.err, cap.err
    t.write_text(TREE + "\n")
    assert main(["branch", "--newick", str(t), "--ancestor", "Chis", "Atha", "--target", "Chis"]) == 0
    assert capsys.readouterr().err == ""


def test_gzipped_inputs_are_read(tmp_path, capsys):
    import gzip

    def gz(path):
        out = tmp_path / (path.name + ".gz")
        with gzip.open(out, "wb") as fh:
            fh.write(path.read_bytes())
        return out

    t = _count_fixture(tmp_path)
    out = tmp_path / "r.tsv"
    assert main(["ratios", "--ltr-tables", str(gz(t)), "--filler", "MITE/DTA", "-o", str(out)]) == 0
    assert out.read_text().splitlines()[1:3] == [
        "LTR\tCopia\t0.666667\t0", "LTR\tGypsy\t0.333333\t0"]
    fa, table = _living(tmp_path, [(500, 0), (500, 0.01)])
    assert main(["burnin-args", "--genome", str(fa), "--ltr-table", str(gz(table)),
                 "--out-bins", str(tmp_path / "b")]) == 0
    assert capsys.readouterr().out == "SIZE=0.01Mb\nITP=10.000\n"
    nwk = tmp_path / "t.nwk"
    nwk.write_text(TREE + "\n")
    assert main(["branch", "--newick", str(gz(nwk)), "--ancestor", "Chis", "Atha",
                 "--target", "Chis"]) == 0
    assert capsys.readouterr().out.strip() == "8.9"
    assert main(_node_args(tmp_path, gz(DATA / "ancestral_genome_size.ancestral_genome_sizes.tsv"),
                           gz(DATA / "ancestral_ltrrt_size.ancestral_genome_sizes.tsv"))) == 0
    assert "ITP=11.194" in capsys.readouterr().out
