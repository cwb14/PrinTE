"""Whether a run finished comes from its pipeline.log (the run-status rule), and harvest,
scan_results, purge_intermediates and run_loop all go by it."""

import json
import os
import subprocess
import sys
from argparse import Namespace

import pytest

from printe.grid import grid_utils
from printe.grid import guided_search as gs

RUN = "insertion_rates_{}_deletion_rates_1e-9_solo_ratio_50_length_bias_1"
STARTED = "Pipeline started at Tue\n"
DONE = STARTED + "Pipeline completed at Tue\n"


def _proj(point, lo, hi, it=3, r2="0.9500"):
    return (f"Projection (iter {it}, n=4, 30% observed, R²={r2}): point={point}, "
            f"empirical 95% PI=[{lo}..{hi}]\n")


TOO_LARGE = (STARTED + _proj(1500, 1300, 1700) +
             "Empirical PI lower bound (1300 bp) exceeds maximum (1100 bp).\n"
             "Confidently above target. Stopping at generation 30.\n"
             "Pipeline completed at Tue\n")
# a hard breach as project_terminal prints it: the "point" is the projection clamped to the
# bounds, not the size the run reached
HARD_BREACH = (STARTED + _proj(116, 116, 116, r2="0.9876") +
               "Empirical PI lower bound (116 bp) exceeds maximum (250 bp).\n"
               "Confidently above target (hard breach). Stopping at iteration 3.\n")
CONTINUING = STARTED + _proj(1000, 800, 1200) + "Projection within bounds [900..1100]. Continuing.\n"


# ---- the rule ------------------------------------------------------------------------------

@pytest.mark.parametrize("log, status", [
    (None, "running_or_failed"),
    (STARTED, "running_or_failed"),
    (DONE, "completed"),
    (TOO_LARGE, "stopped_early"),
    (HARD_BREACH + "Pipeline completed at Tue\n", "stopped_early"),
    (HARD_BREACH + "Confidently above target. Stopping at generation 30.\n"
     "Pipeline completed at Tue\n", "stopped_early"),
    (TOO_LARGE + "=== Resumed at Wed\nGeneration 40\n", "running_or_failed"),
    (TOO_LARGE + "=== Resumed at Wed\nPipeline completed at Wed\n", "completed"),
    (DONE + "=== Resumed at Wed\nStopping at generation 50.\nPipeline completed at Wed\n",
     "stopped_early"),
], ids=["no_log", "started", "completed", "stopped", "hard_breach", "hard_breach_new_driver",
        "resumed_running", "resumed_completed", "completed_then_resumed_and_stopped"])
def test_run_status_rule(tmp_path, log, status):
    p = tmp_path / "pipeline.log"
    if log is not None:
        p.write_text(log)
    assert grid_utils.run_status(p) == status


def test_final_generation_is_the_largest_final_fasta(tmp_path):
    for name in ("gen50_final.fasta", "gen100_final.fasta", "gen200_final.fasta.fai",
                 "gen300_final.bed", "gen400_mut.txt"):
        (tmp_path / name).write_text("x")
    assert grid_utils.final_generation(tmp_path) == 100
    empty = tmp_path / "empty"
    empty.mkdir()
    assert grid_utils.final_generation(empty) is None


def test_final_generation_is_the_last_one_the_run_state_names(tmp_path):
    # gen300 is another run's, left in the folder: the run state names this run's last one.
    for name in ("gen100_final.fasta", "gen200_final.fasta", "gen300_final.fasta"):
        (tmp_path / name).write_text("x")
    state = tmp_path / "printe_state.tsv"
    state.write_text("# PrinTE run state, read by --continue\nformat\t1\nlast_gen\t200\n"
                     "option\t--fix\t5e-6,1e-6\n")
    assert grid_utils.final_generation(tmp_path) == 200
    # a run state at generation 0 (a run that never completed a step) has none
    state.write_text("format\t1\nlast_gen\t0\n")
    assert grid_utils.final_generation(tmp_path) is None
    # a state without last_gen (an earlier PrinTE's): the largest gen*_final.fasta
    state.write_text("format\t1\nmaster_seed\t7\n")
    assert grid_utils.final_generation(tmp_path) == 300


# ---- harvest ---------------------------------------------------------------------------------

def _fasta(path, n):
    path.write_text(">c\n" + "A" * n + "\n")


def _run(root, ins, log=None, fastas=(), trajectory=None):
    d = root / RUN.format(ins)
    d.mkdir()
    if log is not None:
        (d / "pipeline.log").write_text(log)
    for gen, n in fastas:
        _fasta(d / f"gen{gen}_final.fasta", n)
    if trajectory is not None:
        (d / "genome_size_trajectory.tsv").write_text(
            "iteration\tgenome_size_bp\n" + "".join(f"{i}\t{s}\n" for i, s in trajectory))
    return d


def _state(root, **kw):
    state = {"round": 1, "ge": 100, "mngs": 900, "mxgs": 1100, **kw}
    (root / "search_state.json").write_text(json.dumps(state))


def _harvest(ge=None):
    gs.cmd_harvest(Namespace(run_dir=".", ge=ge, mngs=None, mxgs=None))
    return {r["ins"]: r for r in gs.read_training_data("training_data.tsv")}


def test_a_final_genome_counts_only_once_the_log_says_the_run_completed(tmp_path, monkeypatch):
    """A final FASTA read while PrinTE is still writing it must not be measured, labeled or
    remembered: the run counts as completed only once pipeline.log says so."""
    monkeypatch.chdir(tmp_path)
    _state(tmp_path)
    d = _run(tmp_path, "1e-9", log=STARTED, fastas=[(100, 400)])
    _run(tmp_path, "2e-9", log=DONE, fastas=[(100, 1000)])
    first = _harvest()
    assert "1e-9" not in first
    with open(d / "gen100_final.fasta", "a") as f:     # the rest of the genome is written
        f.write("C" * 600 + "\n")
    os.utime(d / "gen100_final.fasta", (1000, 1000))    # ...before the table was written
    (d / "pipeline.log").write_text(DONE)
    second = _harvest()
    assert (second["1e-9"]["genome_size"], second["1e-9"]["direction"]) == (1000, "hit")
    assert second["1e-9"]["source"] == "completed"


def test_a_size_cached_before_the_run_completed_is_measured_again(tmp_path, monkeypatch):
    """A table written by an earlier harvest may hold the size of a final genome read while
    PrinTE was still writing it. A size is reused only from a table written after the run's
    pipeline.log last changed, so after the run completed."""
    monkeypatch.chdir(tmp_path)
    _state(tmp_path)
    d = _run(tmp_path, "1e-9", log=DONE, fastas=[(100, 1000)])
    os.utime(d / "gen100_final.fasta", (1000, 1000))
    table = tmp_path / "training_data.tsv"
    table.write_text("\t".join(gs._TSV_COLUMNS) + "\n"
                     "0\t1e-9\t1e-9\t50\t1\t400\tcompleted\ttoo_small\t\t\t\t1.0\n")
    os.utime(table, (2000, 2000))     # after the genome was written, before the log's last line
    row = _harvest()["1e-9"]
    assert (row["genome_size"], row["direction"]) == (1000, "hit")


def test_harvest_with_another_ge_measures_again(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    _state(tmp_path)
    a = _run(tmp_path, "1e-9", log=DONE, fastas=[(50, 950)])
    os.utime(a / "gen50_final.fasta", (1000, 1000))
    assert _harvest(ge=50)["1e-9"]["genome_size"] == 950
    measured = []
    real = gs.genome_bp
    monkeypatch.setattr(gs, "genome_bp", lambda p: measured.append(p.name) or real(p))
    assert _harvest(ge=50)["1e-9"]["genome_size"] == 950
    assert measured == ["gen50_final.fasta"]          # --ge 50 is not the search's ge (100)


def test_harvest_takes_a_completed_runs_size_from_its_final_generation_only(tmp_path, monkeypatch,
                                                                           capsys):
    """--ge 50 on a run that went on to generation 100 must not report generation 100's
    size as generation 50's, nor generation 50's snapshot as a finished genome."""
    monkeypatch.chdir(tmp_path)
    _state(tmp_path)
    d = _run(tmp_path, "1e-9", log=DONE, fastas=[(50, 500), (100, 1000)])
    for f in d.glob("*.fasta"):
        os.utime(f, (1000, 1000))
    assert _harvest()["1e-9"]["genome_size"] == 1000
    capsys.readouterr()
    rows = gs.harvest_results(tmp_path, ge=50, mngs=900, mxgs=1100, current_round=0,
                              known_sizes={("1e-9", "1e-9", 50, 1): 1000}, known_at=2000)
    assert rows == []
    err = capsys.readouterr().err
    assert d.name in err and "generation 100" in err


def test_a_stopped_run_is_labeled_from_its_log(tmp_path):
    """Its last snapshot is not a final genome, even when --ge names that generation."""
    _run(tmp_path, "1e-9", log=TOO_LARGE, fastas=[(30, 1450)])
    (row,) = gs.harvest_results(tmp_path, ge=30, mngs=900, mxgs=1100, current_round=0)
    assert (row["source"], row["direction"], row["genome_size"]) == ("projected", "too_large", 1500)
    assert (row["pi_lo"], row["pi_hi"], row["r2"]) == (1300, 1700, 0.95)


def test_a_hard_breach_is_harvested_at_the_size_the_run_reached(tmp_path):
    """project_terminal's breach line holds a clamped projection (116 bp "exceeds" 250 bp);
    the run's size when it stopped comes from genome_size_trajectory.tsv."""
    traj = [(0, 100), (1, 140), (2, 190), (3, 260)]
    _run(tmp_path, "1e-9", log=HARD_BREACH + "Pipeline completed at Tue\n", trajectory=traj)
    _run(tmp_path, "2e-9", log=HARD_BREACH + "Confidently above target. Stopping at generation "
         "30.\nPipeline completed at Tue\n", trajectory=traj)
    # no trajectory: the last snapshot's size; neither: skipped
    _run(tmp_path, "3e-9", log=HARD_BREACH + "Pipeline completed at Tue\n", fastas=[(30, 270)])
    _run(tmp_path, "4e-9", log=HARD_BREACH + "Pipeline completed at Tue\n")
    rows = {r["ins"]: r for r in gs.harvest_results(tmp_path, ge=100, mngs=200, mxgs=250,
                                                   current_round=0)}
    assert set(rows) == {"1e-9", "2e-9", "3e-9"}
    for ins, size in (("1e-9", 260), ("2e-9", 260), ("3e-9", 270)):
        assert (rows[ins]["direction"], rows[ins]["genome_size"]) == ("too_large", size)
        # an observed size: no interval or fit quality from the clamped projection, full weight;
        # still "projected", so it never enters the finished-size cache or step 9's selection
        assert (rows[ins]["r2"], rows[ins]["pi_lo"], rows[ins]["pi_hi"]) == ("", "", "")
        assert (rows[ins]["weight"], rows[ins]["source"]) == (1.0, "projected")


@pytest.mark.parametrize("stop_line, direction", [
    ("Confidently above target (hard breach). Stopping at iteration 3.\n", "too_large"),
    ("Confidently below target (hard breach). Stopping at iteration 3.\n", "too_small"),
    ("Confidently below target. Stopping at generation 30.\n", "too_small"),
], ids=["hard_breach_above", "hard_breach_below", "projection_below"])
def test_the_stop_line_alone_gives_the_direction(tmp_path, stop_line, direction):
    """The "Confidently above/below target" line that every early stop prints says which way
    the run left the band, with or without the bound line before it."""
    traj = [(0, 100), (1, 140), (2, 190), (3, 260)]
    _run(tmp_path, "1e-9", log=STARTED + _proj(116, 116, 116) + stop_line
         + "Pipeline completed at Tue\n", trajectory=traj)
    (row,) = gs.harvest_results(tmp_path, ge=100, mngs=200, mxgs=250, current_round=0)
    assert row["direction"] == direction


def test_harvest_names_every_folder_it_skips_and_why(tmp_path, capsys):
    running = _run(tmp_path, "1e-9", log=STARTED, fastas=[(30, 1000)])
    other_ge = _run(tmp_path, "2e-9", log=DONE, fastas=[(200, 1000)])
    no_log = _run(tmp_path, "3e-9")
    stopped = _run(tmp_path, "4e-9", log=STARTED + "Stopping at generation 30.\n")
    projected = _run(tmp_path, "5e-9", log=CONTINUING)
    rows = gs.harvest_results(tmp_path, ge=100, mngs=900, mxgs=1100, current_round=0)
    assert [r["ins"] for r in rows] == ["5e-9"]
    assert rows[0]["direction"] == "continuing"
    err = capsys.readouterr().err

    def said(d, why):
        return any(d.name in line and why in line for line in err.splitlines())

    assert said(running, "not finished") and said(no_log, "not finished")
    assert said(other_ge, "generation 200")
    assert said(stopped, "stopped early") and said(stopped, "no projection")
    assert projected.name not in err


def test_a_row_keeps_the_round_it_was_first_harvested_in(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    _state(tmp_path, round=1)                         # harvested after round 0 ran
    _run(tmp_path, "1e-9", log=CONTINUING)
    assert _harvest()["1e-9"]["round"] == 0
    _state(tmp_path, round=3)                         # two rounds later the run has finished
    (tmp_path / RUN.format("1e-9") / "pipeline.log").write_text(DONE)
    _fasta(tmp_path / RUN.format("1e-9") / "gen100_final.fasta", 1000)
    _run(tmp_path, "2e-9", log=DONE, fastas=[(100, 1000)])
    rows = _harvest()
    assert (rows["1e-9"]["round"], rows["1e-9"]["source"]) == (0, "completed")
    assert rows["2e-9"]["round"] == 2


def test_no_outside_the_bounds_warning_while_runs_are_still_running(tmp_path, monkeypatch, capsys):
    monkeypatch.chdir(tmp_path)
    _state(tmp_path)
    _run(tmp_path, "1e-9", log=CONTINUING)
    _run(tmp_path, "2e-9", log=CONTINUING)
    _harvest()
    assert "outside your parameter bounds" not in capsys.readouterr().out
    _run(tmp_path, "3e-9", log=DONE, fastas=[(100, 5000)])
    _run(tmp_path, "4e-9", log=TOO_LARGE)
    _harvest()                                        # every run that has an outcome: too_large
    assert "outside your parameter bounds" in capsys.readouterr().out


# ---- scan_results ----------------------------------------------------------------------------

def _scan(root, *extra):
    return subprocess.run([sys.executable, "-m", "printe.grid.scan_results", "--target-size",
                           "1000", "--dir", str(root), *extra], capture_output=True, text=True)


def test_scan_counts_only_runs_whose_log_says_they_completed(tmp_path):
    _run(tmp_path, "1e-9", log=DONE, fastas=[(100, 1000)])
    _run(tmp_path, "2e-9", log=TOO_LARGE, fastas=[(30, 1000)])
    _run(tmp_path, "3e-9", log=HARD_BREACH + "Pipeline completed at Tue\n", fastas=[(30, 1000)])
    _run(tmp_path, "4e-9", log=STARTED, fastas=[(30, 1000)])
    _run(tmp_path, "5e-9", fastas=[(30, 1000)])
    r = _scan(tmp_path)
    assert r.returncode == 0, r.stderr
    all_runs, rest = r.stdout.split("COMPLETE", 1)
    complete, ballpark = rest.split("BALLPARK", 1)
    assert "count = 5" in all_runs
    assert "count = 1" in complete and "min = 1e-09  max = 1e-09" in complete
    assert "count = 1" in ballpark


def test_scan_reports_a_bad_fai_in_one_line(tmp_path):
    d = _run(tmp_path, "1e-9", log=DONE, fastas=[(100, 1000)])
    fai = d / "gen100_final.fasta.fai"
    fai.write_text("c\tnot_a_number\t3\t1000\t1001\n")
    os.utime(d / "gen100_final.fasta", (1000, 1000))     # the index is newer, so it is used
    r = _scan(tmp_path)
    assert r.returncode != 0
    assert "Traceback" not in r.stderr
    lines = [line for line in r.stderr.splitlines() if line.strip()]
    assert len(lines) == 1 and str(fai) in lines[0]


# ---- purge_intermediates ---------------------------------------------------------------------

def _purge(root, ge):
    return subprocess.run([sys.executable, "-m", "printe.grid.purge_intermediates", "--run-dir",
                           str(root), "--ge", str(ge), "--execute"], capture_output=True, text=True)


def _gen_files(d, gen):
    for ext in ("fasta", "bed", "lib"):
        (d / f"gen{gen}_final.{ext}").write_text("x\n")


def test_purge_keeps_a_completed_runs_final_files_whatever_ge_says(tmp_path):
    d = _run(tmp_path, "1e-9", log=DONE)
    _gen_files(d, 10)
    _gen_files(d, 20)
    r = _purge(tmp_path, ge=10)                       # the run went on to generation 20
    assert r.returncode == 0, r.stderr
    assert all((d / f"gen20_final.{e}").exists() for e in ("fasta", "bed", "lib"))
    assert not (d / "gen10_final.fasta").exists()
    assert "1 finished, 0 stopped early" in r.stdout


def test_purge_goes_by_the_rule_for_stopped_and_resumed_runs(tmp_path):
    stopped = _run(tmp_path, "1e-9", log=HARD_BREACH + "Pipeline completed at Tue\n")
    _gen_files(stopped, 10)
    resumed = _run(tmp_path, "2e-9", log=DONE + "=== Resumed at Wed\nGeneration 20\n")
    _gen_files(resumed, 10)                           # extended with --continue, still running
    r = _purge(tmp_path, ge=10)
    assert r.returncode == 0, r.stderr
    assert not (stopped / "gen10_final.fasta").exists()
    assert all((resumed / f"gen10_final.{e}").exists() for e in ("fasta", "bed", "lib"))
    assert "0 finished, 1 stopped early, 1 in-progress" in r.stdout


def test_purge_removes_the_per_step_new_te_files(tmp_path):
    d = _run(tmp_path, "1e-9", log=DONE)
    _gen_files(d, 10)
    for name in ("gen5_newte.txt", "gen5_newte.fa", "gen10_newte.txt", "gen10_newte.fa"):
        (d / name).write_text("x\n")
    r = _purge(tmp_path, ge=10)
    assert r.returncode == 0, r.stderr
    assert sorted(f.name for f in d.glob("*newte*")) == []
    assert all((d / f"gen10_final.{e}").exists() for e in ("fasta", "bed", "lib"))


# ---- run_loop --------------------------------------------------------------------------------

def test_run_loop_counts_a_round_as_done_by_the_rule(tmp_path):
    from printe.grid import run_loop
    combos = [("1e-9", "1e-9", 50, 1), ("2e-9", "1e-9", 50, 1), ("3e-9", "1e-9", 50, 1)]
    _run(tmp_path, "1e-9", log=DONE)
    _run(tmp_path, "2e-9", log=HARD_BREACH + "Pipeline completed at Tue\n")
    _run(tmp_path, "3e-9", log=DONE + "=== Resumed at Wed\nGeneration 20\n")
    assert run_loop.round_progress(tmp_path, combos) == (3, 3, 2)


def test_run_loops_purge_step_runs(tmp_path):
    from printe.grid import run_loop
    d = _run(tmp_path, "1e-9", log=TOO_LARGE)
    _gen_files(d, 10)
    (tmp_path / "search_state.json").write_text(json.dumps({"ge": 100}))
    r = subprocess.run(run_loop.purge_cmd(), cwd=tmp_path, capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    assert not (d / "gen10_final.fasta").exists()
