"""printe.util.summary runs several of the summary tools in one Python process, as PrinTE
does at the end of a run: the tools' own work takes a second, loading the plotting library
for each of them many times that."""

import subprocess
import sys

from printe.util import summary

BED = ("chr1\t0\t100\tgene1\tNA\t+\te0.1\n"
       "chr1\t200\t700\tte1#LTR/Copia~LTRlen:100\tACGTA\t+\te0.2\n"
       "chr1\t900\t1000\tte1#LTR/Copia~LTRlen:100_SOLO\tACGTA\t-\te0.3\n")


def run(tmp_path, *words):
    return subprocess.run([sys.executable, "-m", "printe.util.summary", *words], cwd=tmp_path,
                          capture_output=True, text=True)


def test_the_command_line_is_cut_into_one_tool_per_double_colon():
    assert summary.split_steps(["a", "--x", "1", "::", "b", "::", "c", "y"]) == [
        ["a", "--x", "1"], ["b"], ["c", "y"]]
    assert summary.split_steps(["a", "::", "::", "b", "::"]) == [["a"], ["b"]]
    assert summary.split_steps([]) == []


def test_each_tool_runs_as_its_own_command_would(tmp_path):
    (tmp_path / "burnin.bed").write_text(BED)
    (tmp_path / "gen100_final.bed").write_text(BED)
    p = run(tmp_path, "stats_report", "--bed", "burnin.bed", "gen100_final.bed", "--out_prefix", "stat",
            "::", "plot_category_bar",
            "::", "plot_solo_intact", "--bed", "burnin.bed", "gen100_final.bed", "--out_prefix", "si")
    assert p.returncode == 0, p.stderr
    alone = tmp_path / "alone"
    alone.mkdir()
    q = subprocess.run([sys.executable, "-m", "printe.util.stats_report", "--bed", "../burnin.bed",
                        "../gen100_final.bed", "--out_prefix", "stat"], cwd=alone, capture_output=True, text=True)
    assert q.returncode == 0, q.stderr
    for name in ("stat_overall.tsv", "stat_intact.tsv", "stat_frag.tsv"):
        assert (tmp_path / name).read_text() == (alone / name).read_text(), name
    # the second tool read the table the first one wrote
    assert (tmp_path / "grouped_line_plot.pdf").stat().st_size > 0
    assert (tmp_path / "si.pdf").stat().st_size > 0


def test_a_tool_that_fails_does_not_stop_the_ones_after_it(tmp_path):
    (tmp_path / "burnin.bed").write_text(BED)
    p = run(tmp_path, "plot_category_bar", "--input", "missing.tsv",      # no such table
            "::", "stats_report", "--no_such_option",                    # argparse refuses it
            "::", "stats_report", "--bed", "burnin.bed", "--out_prefix", "stat")
    assert p.returncode == 2, (p.returncode, p.stderr)
    assert "Error: plot_category_bar failed." in p.stderr
    assert "Error: stats_report failed." in p.stderr
    assert (tmp_path / "stat_overall.tsv").is_file()


def test_no_tool_named_prints_how_to_use_it(tmp_path):
    p = run(tmp_path)
    assert p.returncode != 0 and "python -m printe.util.summary" in p.stderr
    p = run(tmp_path, "--help")
    assert p.returncode == 0 and "python -m printe.util.summary" in p.stdout
