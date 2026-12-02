"""contour_plot: the best-5% statistics come from scored runs only, and a grid where some
parameters take one value (a Nextflow sweep with one solo ratio and one length bias) is
plotted over the parameters that vary."""

import os
import random
import subprocess
import sys

import pytest

COLUMNS = ["insertion_rate", "deletion_rate", "solo_ratio", "length_bias", "exp_genome_size",
           "Composite"]
# keeps the joblib work in these tests to one core on a shared machine
ENV = {**os.environ, "LOKY_MAX_CPU_COUNT": "1"}


def _matrix(path, rows):
    path.write_text("\t".join(COLUMNS) + "\n" +
                    "".join("\t".join(str(v) for v in row) + "\n" for row in rows))


def _contour(tmp_path, *extra):
    return subprocess.run([sys.executable, "-m", "printe.grid.contour_plot", "--input",
                           str(tmp_path / "cm.tsv"), "--output", str(tmp_path / "c.pdf"),
                           "--log_params", *extra],
                          capture_output=True, text=True, env=ENV)


def test_best_5_percent_comes_from_scored_runs_only(tmp_path):
    rng = random.Random(3)
    real = [(f"{rng.uniform(1, 9):.2f}e-12", f"{rng.uniform(1, 9):.2f}e-11",
             rng.choice(range(5, 96, 5)), rng.choice(range(0, 11)), 90000, composite)
            for composite in range(1, 21)]
    imputed = [(f"{rng.uniform(1, 9):.2f}e-12", f"{rng.uniform(1, 9):.2f}e-11",
                rng.choice(range(5, 96, 5)), rng.choice(range(0, 11)), 0, 20.1)
               for _ in range(80)]                      # runs without a score: the worst
    _matrix(tmp_path / "cm.tsv", real + imputed)
    r = _contour(tmp_path)
    assert r.returncode == 0, r.stdout + r.stderr
    best = r.stdout.split("Near-optimal parameter ranges", 1)[1].split("=====", 1)[0]
    # 5th percentile of the 20 scored runs' Composite 1..20, not of all 100 rows
    assert "threshold (5th percentile of Composite): 1.95" in best
    assert best.count("(n=1)") == 4 and "(n=5)" not in best


def test_a_sweep_with_one_solo_ratio_and_one_length_bias_is_plotted(tmp_path):
    rows = [(ins, dele, 50, 1, 90000, 1 + abs(i - 1) + abs(j - 1))
            for i, ins in enumerate(("1e-12", "3e-12", "9e-12"))
            for j, dele in enumerate(("1e-11", "3e-11", "9e-11"))]
    _matrix(tmp_path / "cm.tsv", rows)
    r = _contour(tmp_path)
    assert r.returncode == 0, r.stdout + r.stderr
    assert "Saved 1 contour plots" in r.stdout
    assert (tmp_path / "c.pdf").stat().st_size > 0
    skipped = [line for line in r.stdout.splitlines() if line.startswith("Skipping")]
    assert len(skipped) == 5 and all("one value" in line for line in skipped)


def test_a_grid_with_one_varying_parameter_stops_with_a_message(tmp_path):
    rows = [(ins, "1e-11", 50, 1, 90000, c) for ins, c in (("1e-12", 3), ("3e-12", 1),
                                                           ("9e-12", 2))]
    _matrix(tmp_path / "cm.tsv", rows)
    r = _contour(tmp_path)
    assert r.returncode != 0
    assert "Traceback" not in r.stderr
    assert "two parameters that vary" in r.stderr


# a free-threaded Python turns the GIL back on, with this warning, when matplotlib's PDF
# backend loads unicodedata2 on importing contour_plot
@pytest.mark.filterwarnings("ignore:The global interpreter lock:RuntimeWarning")
def test_the_sensitivity_model_uses_one_core(monkeypatch):
    """contour_plot has no thread setting, so its forests run on one core, not on every
    core of the machine."""
    import pandas as pd

    from printe.grid import contour_plot
    asked = []
    forest, permute = contour_plot.RandomForestRegressor, contour_plot.permutation_importance

    def spy_forest(**kw):
        asked.append(kw.get("n_jobs"))
        return forest(**{**kw, "n_jobs": 1, "n_estimators": 10})

    def spy_permute(*args, **kw):
        asked.append(kw.get("n_jobs"))
        return permute(*args, **{**kw, "n_jobs": 1, "n_repeats": 2})
    monkeypatch.setattr(contour_plot, "RandomForestRegressor", spy_forest)
    monkeypatch.setattr(contour_plot, "permutation_importance", spy_permute)
    rng = random.Random(5)
    df = pd.DataFrame([(rng.uniform(1, 9) * 1e-12, rng.uniform(1, 9) * 1e-11,
                        rng.choice(range(5, 96, 5)), rng.choice(range(0, 11)), 90000,
                        rng.uniform(0.1, 3)) for _ in range(40)], columns=COLUMNS)
    contour_plot.print_report(df, "Composite", "test", COLUMNS[:4])
    assert asked and set(asked) == {1}


TRAINING = ("round\tins\tdel\tsr\tk\tgenome_size\tsource\tdirection\tr2\tpi_lo\tpi_hi\tweight\r\n"
            "0\t1e-12\t1e-11\t5\t0\t1000\tcompleted\thit\t\t\t\t1.0\r\n")


def test_harvests_table_is_refused_in_one_line_naming_what_is_needed(tmp_path):
    """contour_plot draws printe-score's table; training_data.tsv goes to printe-grid map."""
    (tmp_path / "cm.tsv").write_text(TRAINING)
    r = _contour(tmp_path, "--metric", "genome_size")
    assert r.returncode == 1 and "Traceback" not in r.stderr
    assert r.stderr.strip().splitlines() == [
        f"contour_plot: error: {tmp_path / 'cm.tsv'} has no deletion_rate, insertion_rate, "
        "length_bias, solo_ratio column(s). It needs insertion_rate, deletion_rate, solo_ratio, "
        "length_bias and the --metric column (genome_size), as printe-score writes them (its "
        "--output, e.g. composite_matrix.tsv). This looks like printe-grid harvest's "
        "training_data.tsv: printe-grid map draws its runs' direction over insertion x "
        "deletion rate."]
