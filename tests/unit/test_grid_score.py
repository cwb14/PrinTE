"""printe-score / compare_genomes: the age-distribution distance has bins and a scale set by
the reference alone, runs that cannot be scored get the worst score with the reason, and a
reference that cannot set the scale is refused."""

import csv
import random
import subprocess
import sys

import pytest
from scipy.stats import wasserstein_distance

from printe.grid import build_composite_matrix as bcm
from printe.grid.compare_genomes import compute_distribution_distance as dist
from printe.grid.compare_genomes import read_tsv_metrics

# 50 bins of width 0.016 over [0.1, 0.9]; 0.52 lies inside bin 26, away from any edge
REF = [0.1, 0.52, 0.9]


def test_identical_samples_score_zero():
    ages = [0.0, 0.003, 0.01, 0.01, 0.02, 0.05]
    for metric in ("rms", "wasserstein", "ks"):
        assert dist(ages, list(ages), metric) == 0.0


def test_rms_bins_come_from_the_reference_with_an_underflow_and_an_overflow_bin():
    # A narrow reference: 50 bins of width 0.0002 over [0.1, 0.11]; 0.1053 lies inside bin 26.
    # p_ref = 1/3 in three bins. One run element outside the range leaves the other three in
    # their bins at 1/4 each and puts 1/4 in the under- or overflow bin, however far out it is:
    # sum (dp)^2 = 3 (1/12)^2 + (1/4)^2 = 1/12, d = sqrt((1/12) / 52) / sqrt(2 / 52) = sqrt(1/24)
    narrow = [0.1, 0.1053, 0.11]
    want = (1 / 24) ** 0.5
    for outside in (0.0, 0.05, 0.5, 0.9):
        assert dist(narrow, narrow + [outside], "rms") == pytest.approx(want, rel=1e-12)


def test_rms_when_reference_and_run_share_no_bin():
    # d = sqrt(sum (dp)^2 / 2): all of the run in the overflow bin against a third of the
    # reference in each of three bins gives sum (dp)^2 = 3 (1/3)^2 + 1 = 4/3
    assert dist(REF, [0.95, 0.97], "rms") == pytest.approx(((4 / 3) / 2) ** 0.5, rel=1e-12)
    assert dist([0.1, 0.1, 0.9, 0.9], [0.95], "rms") == pytest.approx(
        ((2 * 0.5 ** 2 + 1) / 2) ** 0.5, rel=1e-12)


def test_wasserstein_is_scaled_by_the_reference_range_only():
    for run in ([0.1, 0.52, 0.9, 1.0], [0.3, 0.35], [0.0, 0.0, 0.05]):
        assert dist(REF, run, "wasserstein") == pytest.approx(
            wasserstein_distance(REF, run) / 0.8, rel=1e-12)


def _ref_and_runs_a_b():
    """40 reference ages; run A = each age + 0.01; run B = run A plus one age of 0.5."""
    rng = random.Random(1)
    ref = [round(rng.uniform(0.0, 0.05), 5) for _ in range(40)]
    a = [round(x + 0.01, 5) for x in ref]
    return ref, a, a + [0.5]


def test_run_a_plus_one_age_of_0_5_scores_worse_than_run_a():
    ref, a, b = _ref_and_runs_a_b()
    for metric in ("rms", "wasserstein"):
        assert dist(ref, b, metric) > dist(ref, a, metric), metric


def test_a_reference_with_fewer_than_two_distinct_ages_is_refused():
    for ref in ([], [0.02], [0.02, 0.02, 0.02]):
        for metric in ("rms", "wasserstein", "ks"):
            with pytest.raises(ValueError, match="distinct"):
                dist(ref, [0.01, 0.03], metric)


def test_rms_is_the_default_distance(monkeypatch):
    from printe.grid import compare_genomes

    assert bcm.build_parser().get_default("dist_metric") == "rms"
    monkeypatch.setattr(sys, "argv", ["compare_genomes", "--ref-tsv", "r", "--exp-tsv", "e",
                                      "--ref-fasta", "r.fa", "--exp-fasta", "e.fa",
                                      "--alphas", "0", "0", "10", "1"])
    assert compare_genomes.parse_args().dist_metric == "rms"


# ---- tables and runs on disk -------------------------------------------------------------

HEADER = "#seq_id\tseq_len\tstatus\tltr5_start\tltr5_end\tltr3_start\tltr3_end\tp_dist\n"
REF_AGES = [0.0, 0.01, 0.02, 0.03, 0.05]
RUN = "insertion_rates_{}_deletion_rates_1e-12_solo_ratio_50_length_bias_1"
TSV = "gen100_LTR_depth0_clean_ltr.tsv"
FAI = "gen100_final.fasta.fai"
DONE = "Pipeline started at Tue\nPipeline completed at Tue\n"
STOPPED = ("Pipeline started at Tue\nConfidently above target. Stopping at generation 50.\n"
           "Pipeline completed at Tue\n")
ARGS = ["--ref-tsv", "ref.tsv", "--ref-fasta", "ref.fa.fai", "--gen-prefix", FAI,
        "--exp-tsv-name", TSV, "--alphas", "0", "0", "10", "1", "--pdist-col", "p_dist",
        "--output", "out.tsv"]


def _table(path, ages):
    """An LTR_peel table: seq_id chrom:start-end (1-based, closed), age in p_dist."""
    path.write_text(HEADER + "".join(
        f"c1:{1 + 10000 * i}-{5000 + 10000 * i}\t5000\tpass\t1\t2\t3\t5000\t{a}\n"
        for i, a in enumerate(ages)))


def _ref(root, ages=REF_AGES):
    _table(root / "ref.tsv", ages)
    (root / "ref.fa.fai").write_text("c1\t100000\t4\t60\t61\n")


def _run(root, ins, ages=None, genome=True, log=None):
    d = root / RUN.format(ins)
    d.mkdir()
    if genome:
        (d / FAI).write_text("c1\t90000\t4\t60\t61\n")
    if ages is not None:
        _table(d / TSV, ages)
    if log is not None:
        (d / "pipeline.log").write_text(log)
    return d


def _score(root, *args):
    return subprocess.run([sys.executable, "-m", "printe.grid.build_composite_matrix", *args],
                          cwd=root, capture_output=True, text=True)


def _rows(root):
    with open(root / "out.tsv") as f:
        return {row["insertion_rate"]: row for row in csv.DictReader(f, delimiter="\t")}


def test_a_run_without_ltr_ages_is_scored_as_the_worst_fit_and_says_why(tmp_path):
    _ref(tmp_path)
    _run(tmp_path, "1e-11", REF_AGES)
    _run(tmp_path, "2e-11", [0.04, 0.05, 0.05])
    lost = _run(tmp_path, "3e-11", [])                # every intact LTR-RT deleted
    na = _run(tmp_path, "4e-11", ["NA", "NA"])        # rows, but no age in any of them
    r = _score(tmp_path, *ARGS)
    assert r.returncode == 0, r.stderr
    rows = _rows(tmp_path)
    assert set(rows) == {"1e-11", "2e-11", "3e-11", "4e-11"}
    worst = max(float(rows[k]["Composite"]) for k in ("1e-11", "2e-11"))
    for k in ("3e-11", "4e-11"):
        assert float(rows[k]["Composite"]) == pytest.approx(worst + 0.1)
        assert rows[k]["exp_genome_size"] == "0"
    for d in (lost, na):
        assert any(d.name in line and "no LTR-RT ages" in line for line in r.stderr.splitlines())
    assert "Traceback" not in r.stderr


def test_compare_genomes_exits_3_when_the_run_has_no_ages(tmp_path):
    _ref(tmp_path)
    _table(tmp_path / "empty.tsv", [])
    r = subprocess.run([sys.executable, "-m", "printe.grid.compare_genomes",
                        "--ref-tsv", "ref.tsv", "--exp-tsv", "empty.tsv",
                        "--ref-fasta", "ref.fa.fai", "--exp-fasta", "ref.fa.fai",
                        "--alphas", "0", "0", "10", "1"],
                       cwd=tmp_path, capture_output=True, text=True)
    assert r.returncode == 3, r.stdout + r.stderr
    assert "no LTR-RT ages" in r.stderr and "empty.tsv" in r.stderr
    assert "Traceback" not in r.stderr


@pytest.mark.parametrize("ages", [[], ["NA"], [0.02, 0.02]], ids=["empty", "NA", "one_age"])
def test_a_reference_without_two_distinct_ages_is_refused_before_any_run(tmp_path, ages):
    _ref(tmp_path, ages)
    _run(tmp_path, "1e-11", REF_AGES)
    _run(tmp_path, "2e-11", [0.04, 0.05])
    r = _score(tmp_path, *ARGS)
    assert r.returncode != 0
    assert "ref.tsv" in r.stderr and "distinct" in r.stderr
    assert "failed for" not in r.stderr and "Could not parse" not in r.stderr
    assert "Traceback" not in r.stderr
    assert not (tmp_path / "out.tsv").exists()


def test_an_age_column_beyond_the_table_fails_with_a_message(tmp_path):
    t = tmp_path / "t.tsv"
    _table(t, [0.01, 0.02])
    with pytest.raises(ValueError, match="column 99") as e:
        read_tsv_metrics(str(t), 99)
    assert "8 columns" in str(e.value) and str(t) in str(e.value)
    headerless = tmp_path / "h.tsv"
    headerless.write_text("c1:1-100\ta\tb\t0.01\nc1:200-300\ta\tb\t0.02\n")
    with pytest.raises(ValueError, match="column 9"):
        read_tsv_metrics(str(headerless), 9)
    assert read_tsv_metrics(str(headerless), 4)[2] == [0.01, 0.02]


def test_score_refuses_an_age_column_beyond_the_reference_table(tmp_path):
    _ref(tmp_path)
    _run(tmp_path, "1e-11", REF_AGES)
    args = list(ARGS)
    args[args.index("--pdist-col") + 1] = "99"
    r = _score(tmp_path, *args)
    assert r.returncode != 0
    lines = [line for line in r.stderr.splitlines() if line.strip()]
    assert len(lines) == 1 and "column 99" in lines[0] and "ref.tsv" in lines[0]
    assert not (tmp_path / "out.tsv").exists()


def test_imputed_rows_carry_the_reference_values(tmp_path):
    _ref(tmp_path)
    _run(tmp_path, "1e-11", REF_AGES)
    _run(tmp_path, "2e-11", None)                     # not re-annotated: worst score
    r = _score(tmp_path, *ARGS)
    assert r.returncode == 0, r.stderr
    rows = _rows(tmp_path)
    scored, imputed = rows["1e-11"], rows["2e-11"]
    assert (scored["ref_ltr_rt_count"], scored["ref_cumulative_length"],
            scored["ref_genome_size"]) == ("5", "25000", "100000")
    for col in ("ref_ltr_rt_count", "ref_cumulative_length", "ref_genome_size"):
        assert imputed[col] == scored[col]
    for col in ("exp_ltr_rt_count", "exp_cumulative_length", "exp_genome_size"):
        assert imputed[col] == "0"


def test_runs_without_a_score_are_listed_with_the_reason(tmp_path):
    _ref(tmp_path)
    _run(tmp_path, "1e-11", REF_AGES, log=DONE)
    unannotated = _run(tmp_path, "2e-11", None, log=DONE)
    # a finished run with its final FASTA but no index, as the tutorial's Step 9 leaves the
    # runs it does not re-annotate
    unindexed = _run(tmp_path, "5e-11", None, genome=False, log=DONE)
    (unindexed / FAI.removesuffix(".fai")).write_text(">c1\nACGT\n")
    stopped = _run(tmp_path, "3e-11", None, genome=False, log=STOPPED)
    running = _run(tmp_path, "4e-11", None, genome=False, log="Pipeline started at Tue\n")
    r = _score(tmp_path, *ARGS)
    assert r.returncode == 0, r.stderr
    lines = r.stderr.splitlines()

    def said(d, why):
        return any(d.name in line and why in line for line in lines)

    assert said(unannotated, "not re-annotated") and not said(unannotated, "stopped early")
    assert said(unindexed, "not re-annotated")
    assert said(stopped, "stopped early")
    assert said(running, "not finished")
    assert len(_rows(tmp_path)) == 5


def test_a_fai_gen_prefix_names_the_table_after_the_fasta(tmp_path):
    """Without --exp-tsv-name, the table is the one scripts/discover_ltr.sh writes."""
    assert bcm.default_tsv_name("gen100_final.fasta.fai") == "gen100_depth0_clean_ltr.tsv"
    assert bcm.default_tsv_name("gen100_final.fasta") == "gen100_depth0_clean_ltr.tsv"
    _ref(tmp_path)
    for ins in ("1e-11", "2e-11"):
        _table(_run(tmp_path, ins) / "gen100_depth0_clean_ltr.tsv", REF_AGES)
    args = list(ARGS)
    i = args.index("--exp-tsv-name")
    del args[i:i + 2]
    r = _score(tmp_path, *args)
    assert r.returncode == 0, r.stderr
    assert all(row["exp_genome_size"] == "90000" for row in _rows(tmp_path).values())


def test_score_help_names_the_current_tools():
    out = subprocess.run([sys.executable, "-m", "printe.grid.build_composite_matrix", "--help"],
                         capture_output=True, text=True).stdout
    flat = " ".join(out.split())
    assert "_depth0_clean_ltr.tsv" in flat and "LTR_peel" in flat
    assert "Kmer2LTR_TSD_class_purge" not in flat and "ltrharvest" not in flat
    assert "(default: rms)" in flat


def test_score_in_a_folder_without_runs_names_the_pattern_and_the_folder(tmp_path):
    _ref(tmp_path)
    empty = tmp_path / "empty"
    empty.mkdir()
    r = subprocess.run([sys.executable, "-m", "printe.grid.build_composite_matrix",
                        "--ref-tsv", str(tmp_path / "ref.tsv"),
                        "--ref-fasta", str(tmp_path / "ref.fa.fai")],
                       cwd=empty, capture_output=True, text=True)
    assert r.returncode == 1
    assert r.stderr.strip() == (
        "ERROR: no folder matches --pattern "
        "'insertion_rates_*_deletion_rates_*_solo_ratio_*_length_bias_*' in "
        f"{empty.resolve()}. Run printe-score in the folder that holds the run folders "
        "(insertion_rates_*), or pass --pattern '<search folder>/insertion_rates_*'.")
