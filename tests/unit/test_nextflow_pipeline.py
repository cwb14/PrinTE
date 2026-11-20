"""The Nextflow pipeline end to end on the test profile. Needs nextflow (and Java).

The tasks run this checkout's PrinTE: PYTHONPATH makes the `printe` on PATH import the
package, and so find PrinTE.sh, from here."""

import csv
import math
import os
import re
import shutil
import subprocess
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[2]
NEXTFLOW = shutil.which("nextflow")

pytestmark = [
    pytest.mark.slow,
    pytest.mark.skipif(NEXTFLOW is None, reason="needs nextflow on PATH"),
]

# printe-score's table: the four swept parameters, then the measurements and scores.
COMPOSITE_HEADER = [
    "insertion_rate", "deletion_rate", "solo_ratio", "length_bias",
    "ref_ltr_rt_count", "exp_ltr_rt_count", "ref_cumulative_length", "exp_cumulative_length",
    "ref_genome_size", "exp_genome_size", "raw_distribution_distance",
    "d_sample_count", "d_cumulative_length", "d_genome_size", "d_distribution",
    "alpha_sample_count", "alpha_cumulative_length", "alpha_genome_size",
    "alpha_distribution", "Composite",
]
RUN_NAME = re.compile(r"^insertion_rates_(?P<ins>[^_]+)_deletion_rates_(?P<dele>[^_]+)"
                      r"_solo_ratio_(?P<sr>[^_]+)_length_bias_(?P<k>[^_]+)$")
LTR_HEADER = "#seq_id\tseq_len\tstatus\tltr5_start\tltr5_end\tltr3_start\tltr3_end\tp_dist\n"


def write_ltr_table(path, ages):
    """An LTR_peel-style table: one dated LTR-RT per age, 5 kb apart on chr1."""
    rows = [f"chr1:{1 + 6000 * i}-{5000 + 6000 * i}#LTR/Gypsy\t5000\tpass\t1\t400\t4601\t5000\t{a}\n"
            for i, a in enumerate(ages)]
    path.write_text(LTR_HEADER + "".join(rows))


def nextflow(cwd, *args):
    env = {**os.environ, "PYTHONPATH": str(REPO / "src"), "PRINTE_CACHE": str(cwd / "cache")}
    cap = cwd / "cap.config"
    cap.write_text("executor {\n    cpus = 4\n}\n")  # two 2-cpu tasks at a time
    return subprocess.run(
        [NEXTFLOW, "run", str(REPO), "-c", str(cap), "-ansi-log", "false", *args],
        cwd=cwd, env=env, capture_output=True, text=True, timeout=1800,
    )


def task_status(outdir):
    """{process: status} from the run's trace, e.g. {"SWEEP:SCORE": "CACHED"}."""
    with open(outdir / "pipeline_info" / "trace.txt") as f:
        return {row["name"].split(" (")[0]: row["status"]
                for row in csv.DictReader(f, delimiter="\t")}


def _explain(r, cwd):
    log = cwd / ".nextflow.log"
    tail = log.read_text()[-3000:] if log.is_file() else "(no .nextflow.log)"
    return f"exit {r.returncode}\n--- stdout ---\n{r.stdout[-3000:]}\n--- log ---\n{tail}"


def test_sweep_scores_each_annotated_run_and_draws_the_contour(tmp_path):
    ref_fa = tmp_path / "ref.fa"
    ref_fa.write_text(">chr1\n" + "ACGT" * 20000 + "\n")
    ref_tsv = tmp_path / "ref.tsv"
    write_ltr_table(ref_tsv, [0.01, 0.02, 0.03, 0.05, 0.08])
    outdir = tmp_path / "nf_results"
    sweep = ["-profile", "test,local", "--mode", "sweep", "--outdir", str(outdir),
             "--ref_tsv", str(ref_tsv), "--ref_fasta", str(ref_fa)]

    # First pass: nothing is annotated yet, so every run is simulated and none scored.
    r = nextflow(tmp_path, *sweep)
    assert r.returncode == 0, _explain(r, tmp_path)
    runs = sorted(p for p in (outdir / "simulations").iterdir() if RUN_NAME.match(p.name))
    assert len(runs) == 4
    assert not (outdir / "composite_matrix.tsv").exists()

    for run in runs:
        # Rates are per bp, as printe-grid runs them, and the library keeps only
        # LTR-RTs whose LTRs it can find.
        m = RUN_NAME.match(run.name)
        command = next(ln for ln in (run / "pipeline.log").read_text().splitlines()
                       if ln.startswith("Command:"))
        assert f" -F {m['ins']},{m['dele']} " in f"{command} ", command
        assert " --ex_LTR" in command and " -ir " not in command, command
        # Every sampled generation is published, not only the last.
        for gen in (100, 200):
            assert (run / f"gen{gen}_final.fasta").is_file()
            assert (run / f"gen{gen}_final.bed").is_file()

    # Annotate (plant a table beside each final genome), then pick up scoring. The last
    # run's table lists no LTR-RTs, so printe-score cannot score it.
    for i, run in enumerate(runs[:-1]):
        write_ltr_table(run / "ltr.tsv", [0.01 + 0.01 * i, 0.02, 0.04 + 0.01 * i])
    write_ltr_table(runs[-1] / "ltr.tsv", [])
    r = nextflow(tmp_path, *sweep, "-resume")
    assert r.returncode == 0, _explain(r, tmp_path)

    scored = [tuple(RUN_NAME.match(p.name).groups()) for p in runs[:-1]]
    unscored = tuple(RUN_NAME.match(runs[-1].name).groups())

    def check_scores():
        with open(outdir / "composite_matrix.tsv") as f:
            rows = list(csv.reader(f, delimiter="\t"))
        assert rows[0] == COMPOSITE_HEADER
        by_run = {tuple(row[:4]): float(row[-1]) for row in rows[1:]}
        assert all(run in by_run and math.isfinite(by_run[run]) for run in scored), by_run
        # The unscorable run is left out or ranked worst, never better than a scored one.
        if unscored in by_run:
            assert by_run[unscored] > max(by_run[run] for run in scored)
        assert set(by_run) <= set(scored) | {unscored}
        assert (outdir / "contour_plot.pdf").stat().st_size > 0

    check_scores()
    assert task_status(outdir)["SWEEP:SCORE"] == "COMPLETED"

    # The same command again: the runs reach SCORE in whatever order they finish, and
    # nothing has changed, so scoring and the contour come from the cache.
    r = nextflow(tmp_path, *sweep, "-resume")
    assert r.returncode == 0, _explain(r, tmp_path)
    status = task_status(outdir)
    assert status["SWEEP:SCORE"] == "CACHED" and status["SWEEP:CONTOUR"] == "CACHED", status

    # Tables kept in a subfolder of each run, named with --exp_tsv_name.
    for run in runs:
        (run / "annot").mkdir()
        (run / "ltr.tsv").rename(run / "annot" / "ltr.tsv")
    r = nextflow(tmp_path, *sweep, "--exp_tsv_name", "annot/ltr.tsv", "-resume")
    assert r.returncode == 0, _explain(r, tmp_path)
    assert task_status(outdir)["SWEEP:SCORE"] == "COMPLETED"
    check_scores()


@pytest.mark.parametrize("args, message", [
    (["--fasta", "genome.fa"], "--fasta and --bed go together"),
    (["--bed", "genome.bed"], "--fasta and --bed go together"),
    (["--mode", "sweeep"], "--mode must be simulate or sweep"),
])
def test_bad_arguments_are_refused_before_any_work(tmp_path, args, message):
    r = nextflow(tmp_path, "-profile", "test,local", "--outdir", str(tmp_path / "out"), *args)
    assert r.returncode != 0
    assert message in r.stdout + r.stderr, _explain(r, tmp_path)
    assert not (tmp_path / "work").exists() or not any((tmp_path / "work").iterdir())
