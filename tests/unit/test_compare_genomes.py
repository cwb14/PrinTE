import subprocess
import sys

import pytest

from printe.grid.build_composite_matrix import build_compare_cmd, build_parser
from printe.grid.compare_genomes import parse_interval, read_tsv_metrics

HEADER = (
    "#seq_id\tseq_len\tstatus\tltr5_start\tltr5_end\tltr3_start\tltr3_end"
    "\tp_dist\n"
)
ROWS = (
    "CP094635.1:4318-9747#LTR/Copia/Ale\t5430\tpass\t1\t2\t3\t5430\t0.0159453\n"
    "CP094635.1:57267-64603#LTR/Gypsy/Tekay\t7337\tpass\t1\t2\t3\t7337\t0.0330579\n"
)


@pytest.fixture
def ltrquest_tsv(tmp_path):
    p = tmp_path / "ltrquest.tsv"
    p.write_text(HEADER + ROWS)
    return str(p)


@pytest.fixture
def ltrquest_headerless(tmp_path):
    p = tmp_path / "headerless.tsv"
    p.write_text(ROWS)
    return str(p)


def test_reads_p_dist_by_header_name(ltrquest_tsv):
    assert read_tsv_metrics(ltrquest_tsv) == (2, 5430 + 7337, [0.0159453, 0.0330579])


def test_explicit_name_and_index(ltrquest_tsv):
    assert read_tsv_metrics(ltrquest_tsv, "p_dist")[2] == [0.0159453, 0.0330579]
    assert read_tsv_metrics(ltrquest_tsv, 8)[2] == [0.0159453, 0.0330579]


def test_legacy_headerless_uses_column_7(tmp_path):
    p = tmp_path / "legacy.tsv"
    p.write_text(
        "chr1:1-100\ta\tb\tc\td\te\t0.01\n"
        "chr1:200-400\ta\tb\tc\td\te\t0.02\n"
    )
    assert read_tsv_metrics(str(p)) == (2, 100 + 201, [0.01, 0.02])


def test_wrong_column_fails_loudly(ltrquest_headerless):
    with pytest.raises(ValueError, match="wrong column"):
        read_tsv_metrics(ltrquest_headerless)


def test_text_in_chosen_column_fails_loudly(ltrquest_headerless):
    with pytest.raises(ValueError, match="wrong column"):
        read_tsv_metrics(ltrquest_headerless, 3)


def test_auto_refuses_header_without_p_dist(tmp_path):
    p = tmp_path / "other_tool.tsv"
    p.write_text("#seq_id\tseq_len\tidentity\n" + ROWS)
    with pytest.raises(ValueError, match="p_dist") as e:
        read_tsv_metrics(str(p))
    assert "identity" in str(e.value)


def test_named_column_needs_header(ltrquest_headerless):
    with pytest.raises(ValueError):
        read_tsv_metrics(ltrquest_headerless, "p_dist")


def test_unknown_name_in_header(ltrquest_tsv):
    with pytest.raises(ValueError, match="no_such_col"):
        read_tsv_metrics(ltrquest_tsv, "no_such_col")


def test_interval_is_one_based_inclusive():
    assert parse_interval("CP094635.1:4318-9747#LTR/Copia/Ale") == 5430


def test_score_forwards_pdist_col():
    parser = build_parser()
    assert parser.get_default("pdist_col") == "auto"
    job = ("d", "1e-9", "1e-9", "50", "0", "exp.fa", "exp.tsv",
           "compare_genomes.py", "ref.tsv", "ref.fa", "rms", [0, 0, 10, 1],
           "p_dist")
    cmd = build_compare_cmd(job)
    assert cmd[cmd.index("--pdist-col") + 1] == "p_dist"


SYNLTR_HEADER = (
    "#name\tLTR_len\taln_len\tsubs\tti\ttv\traw_d\traw_T\tJC69_d\tJC69_T\tK2P_d\tK2P_T\n"
)
SYNLTR_ROWS = (
    "CP002687.1:60806-68224#LTR/Gypsy/CRM\t223\t201\t10\t3\t7\t0.049751\t829187\t0.051478\t1\t0.051481\t1\n"
    "CP002687.1:77033-77636#LTR/unknown/unknown\t116\t96\t0\t0\t0\t0.000000\t0\t0.000000\t0\t0.000000\t0\n"
)


def test_auto_reads_synltr_raw_d(tmp_path):
    p = tmp_path / "Atha_r1_ltr.tsv"
    p.write_text(SYNLTR_HEADER + SYNLTR_ROWS)
    assert read_tsv_metrics(str(p)) == (2, 7419 + 604, [0.049751, 0.0])


def test_auto_prefers_p_dist_to_raw_d(tmp_path):
    p = tmp_path / "both.tsv"
    p.write_text("#seq_id\traw_d\tp_dist\n" "c1:1-10\t0.5\t0.01\n")
    assert read_tsv_metrics(str(p))[2] == [0.01]


def test_auto_error_names_both_age_columns(tmp_path):
    p = tmp_path / "other_tool.tsv"
    p.write_text("#seq_id\tseq_len\tidentity\n" + ROWS)
    with pytest.raises(ValueError) as e:
        read_tsv_metrics(str(p))
    assert "p_dist" in str(e.value) and "raw_d" in str(e.value)


def test_cli_reports_a_bad_table_in_one_line(tmp_path, ltrquest_tsv):
    bad = tmp_path / "other_tool.tsv"
    bad.write_text("#seq_id\tseq_len\tidentity\n" + ROWS)
    fai = tmp_path / "g.fa.fai"
    fai.write_text("c1\t1000\t5\t60\t61\n")
    r = subprocess.run(
        [sys.executable, "-m", "printe.grid.compare_genomes", "--ref-tsv", ltrquest_tsv,
         "--exp-tsv", str(bad), "--ref-fasta", str(fai), "--exp-fasta", str(fai),
         "--alphas", "0", "0", "10", "1"],
        capture_output=True, text=True)
    assert r.returncode == 1
    assert "Traceback" not in r.stderr
    lines = [line for line in r.stderr.splitlines() if line.strip()]
    assert len(lines) == 1 and "raw_d" in lines[0] and str(bad) in lines[0]
