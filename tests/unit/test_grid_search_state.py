"""printe-grid init/next: a search can be repeated from its state, its state files are never
left half-written, each round's array reads its own combos file, and bad settings are
refused before anything is written."""

import json
import os
import random
import shutil
import subprocess
import sys
from argparse import Namespace
from collections import Counter

import pytest

from printe.grid import guided_search as gs
from printe.grid.grid_utils import format_sci

# keeps the joblib work in these tests to one core on a shared machine
ENV = {**os.environ, "LOKY_MAX_CPU_COUNT": "1"}
INPUTS = ("P.sh", "b.bed", "g.fa", "lib.fa", "r.tsv")


def _grid(cwd, *args):
    return subprocess.run([sys.executable, "-m", "printe.grid.guided_search", *args],
                          cwd=cwd, capture_output=True, text=True, env=ENV)


def _init(root, *extra, seed="7"):
    root.mkdir(exist_ok=True)
    for name in INPUTS:
        (root / name).write_text("")
    args = ["init", "--samples", "6", "--printe-script", "P.sh", "--ge", "20", "--st", "10",
            "--mut", "7e-9", "--mxgs", "1100", "--mngs", "900", "--tstv", "2",
            "--threads", "2", "--bed", "b.bed", "--fasta", "g.fa", "--clean-lib", "lib.fa",
            "--ratios", "r.tsv", *extra]
    if seed is not None:
        args += ["--seed", seed]
    return _grid(root, *args)


def _state(root):
    return json.loads((root / "search_state.json").read_text())


def _training(root, n=40):
    """n harvested runs whose final size grows with ins/del, spread over the search space."""
    rng = random.Random(0)
    lines = ["\t".join(gs._TSV_COLUMNS)]
    for _ in range(n):
        ins, dele = 10 ** rng.uniform(-12, -11.3), 10 ** rng.uniform(-11, -10.2)
        sr, k = rng.choice(range(5, 96, 5)), rng.choice(range(0, 21, 2))
        size = int(1000 * (ins / 1e-12) / (dele / 1e-11) * (1 + sr / 1000))
        lines.append(f"0\t{format_sci(ins)}\t{format_sci(dele)}\t{sr}\t{k}\t{size}\tcompleted"
                     f"\thit\t\t\t\t1.0")
    (root / "training_data.tsv").write_text("\n".join(lines) + "\n")


def _next(root, *extra):
    r = _grid(root, "next", "--samples", "5", "--candidate-pool", "300", *extra)
    assert r.returncode == 0, r.stdout + r.stderr
    return r


# ---- repeatable rounds -------------------------------------------------------------------

def test_init_without_a_seed_draws_one_stores_it_and_repeats_with_it(tmp_path):
    r = _init(tmp_path / "a", seed=None)
    assert r.returncode == 0, r.stderr
    seed = _state(tmp_path / "a")["seed"]
    assert isinstance(seed, int) and str(seed) in r.stdout
    assert _init(tmp_path / "b", seed=str(seed)).returncode == 0
    assert _state(tmp_path / "b")["seed"] == seed
    first, again = ((tmp_path / d / "slurm_grid" / "combos.tsv").read_text() for d in "ab")
    assert first == again


def test_init_refuses_a_folder_that_already_holds_a_search(tmp_path):
    a = tmp_path / "a"
    assert _init(a).returncode == 0
    kept = {p.relative_to(a): p.read_bytes() for p in a.rglob("*") if p.is_file()}
    again = _init(a, seed="8")
    assert again.returncode != 0
    assert again.stderr.strip().splitlines() == [
        "printe-grid init: error: search_state.json already exists here; run init in a new "
        "folder or remove that file to start a new search"]
    assert again.stdout == ""
    assert {p.relative_to(a): p.read_bytes() for p in a.rglob("*") if p.is_file()} == kept
    assert _state(a)["seed"] == 7


def test_next_repeats_its_picks_from_the_same_state_and_round(tmp_path):
    a = tmp_path / "a"
    assert _init(a).returncode == 0
    _training(a)
    b = tmp_path / "b"
    shutil.copytree(a, b)
    _next(a)
    _next(b)
    picks = (a / "slurm_grid" / "combos.tsv").read_text()
    assert picks == (b / "slurm_grid" / "combos.tsv").read_text()
    _next(a)                                          # the next round draws other candidates
    assert (a / "slurm_grid" / "combos.tsv").read_text() != picks


def test_next_fits_its_forest_on_the_searchs_threads(tmp_path, monkeypatch):
    """--threads is the search's thread budget; the surrogate forest stays within it."""
    assert _init(tmp_path).returncode == 0              # --threads 2
    _training(tmp_path)
    monkeypatch.chdir(tmp_path)
    asked = []
    import sklearn.ensemble
    forest = sklearn.ensemble.RandomForestRegressor

    def spy(**kw):
        asked.append(kw.get("n_jobs"))
        return forest(**{**kw, "n_jobs": 1})
    monkeypatch.setattr(sklearn.ensemble, "RandomForestRegressor", spy)
    gs.cmd_next(Namespace(samples=3, explore_frac=0.15, alpha=None, alpha_decay=0.7,
                          candidate_pool=100, seed=None, no_launch_hint=False))
    assert asked == [2]


def test_next_keeps_its_forest_to_a_few_threads_when_the_runs_go_to_slurm():
    """With SLURM, next runs where sbatch works, often a shared login node."""
    state = {"printe_args": {"threads": 64}}
    assert gs.forest_threads(state, "slurm") == gs.LOGIN_NODE_THREADS == 4
    assert gs.forest_threads(state, "local") == 64
    assert gs.forest_threads({"printe_args": {"threads": 2}}, "slurm") == 2


def test_latin_hypercube_draws_each_solo_ratio_and_length_bias_equally_often():
    # 2090 draws: a multiple of the 19 solo ratios (5..95 by 5) and the 11 length biases
    # (0..20 by 2), so each stratum of the hypercube maps onto exactly one value
    combos = gs.lhs_sample(n=2090, ins_start=1e-12, ins_end=5e-12, del_start=1e-11,
                           del_end=6e-11, sr_start=5, sr_end=95, sr_step=5,
                           k_start=0, k_end=20, k_step=2, seed=7)
    assert Counter(c[2] for c in combos) == {sr: 110 for sr in range(5, 96, 5)}
    assert Counter(c[3] for c in combos) == {k: 190 for k in range(0, 21, 2)}


# ---- bookkeeping ------------------------------------------------------------------------

def test_state_does_not_carry_an_unused_completion_count(tmp_path):
    assert _init(tmp_path).returncode == 0
    assert "total_completions" not in _state(tmp_path)


def _refuse_rename(monkeypatch):
    def killed(*_args, **_kw):
        raise OSError("killed before the rename")
    monkeypatch.setattr(os, "replace", killed)


def test_the_state_is_never_left_half_written(tmp_path, monkeypatch):
    p = tmp_path / "search_state.json"
    gs.create_search_state(p, ge=20, mngs=900, mxgs=1100, alpha=0.5, printe_args={},
                           slurm_args={})
    before = p.read_text()
    _refuse_rename(monkeypatch)
    with pytest.raises(OSError, match="killed"):
        gs.create_search_state(p, ge=40, mngs=900, mxgs=1100, alpha=0.5, printe_args={},
                               slurm_args={})
    assert p.read_text() == before
    assert [f.name for f in tmp_path.iterdir()] == ["search_state.json"]


def test_the_training_table_is_never_left_half_written(tmp_path, monkeypatch):
    p = tmp_path / "training_data.tsv"
    row = {"round": 0, "ins": "1e-9", "del": "1e-9", "sr": 50, "k": 1, "genome_size": 1000,
           "source": "completed", "direction": "hit", "r2": "", "pi_lo": "", "pi_hi": "",
           "weight": 1.0}
    gs.write_training_data(p, [row])
    before = p.read_bytes()
    assert before.count(b"\r\n") == 2                 # rows end in CRLF, as csv writes them
    _refuse_rename(monkeypatch)
    with pytest.raises(OSError, match="killed"):
        gs.write_training_data(p, [{**row, "ins": "2e-9"}], append=True)
    assert p.read_bytes() == before
    assert [f.name for f in tmp_path.iterdir()] == ["training_data.tsv"]


# ---- one combos file per round ------------------------------------------------------------

def test_each_round_reads_its_own_combos_file(tmp_path):
    assert _init(tmp_path).returncode == 0
    grid = tmp_path / "slurm_grid"
    round0 = (grid / "combos_round_0.tsv").read_text()
    assert (grid / "combos.tsv").read_text() == round0          # the latest round, for people
    assert "slurm_grid/combos_round_0.tsv" in (grid / "submit_array.sh").read_text()
    _training(tmp_path)
    _next(tmp_path)
    assert (grid / "combos_round_0.tsv").read_text() == round0  # round 0's tasks still read it
    launcher = (grid / "submit_array.sh").read_text()
    assert "slurm_grid/combos_round_1.tsv" in launcher and "combos_round_0" not in launcher
    assert (grid / "combos.tsv").read_text() == (grid / "combos_round_1.tsv").read_text()
    assert _state(tmp_path)["rounds"][-1]["combos"] == "slurm_grid/combos_round_1.tsv"


def test_the_slurm_array_reads_its_rounds_combos_file(tmp_path):
    r = _init(tmp_path, "--scheduler", "slurm", "--slurm-no-probe")
    assert r.returncode == 0, r.stderr
    sbatch = (tmp_path / "slurm_grid" / "submit_array.sbatch").read_text()
    assert '--combo-file "slurm_grid/combos_round_0.tsv"' in sbatch


# ---- usage text ---------------------------------------------------------------------------

def test_usage_names_the_installed_command():
    r = subprocess.run([sys.executable, "-m", "printe.grid.guided_search"],
                       capture_output=True, text=True)
    assert r.returncode != 0
    assert "printe-grid {init|harvest|next|map}" in r.stderr and "guided_search.py" not in r.stderr
    doc = subprocess.run([sys.executable, "-m", "printe.grid.purge_intermediates", "--help"],
                         capture_output=True, text=True).stdout
    assert "printe-grid harvest" in doc and "guided_search.py" not in doc


# ---- input checks ------------------------------------------------------------------------------

@pytest.mark.parametrize("change, message", [
    (("--ge", "25"), "--ge 25 is not a multiple of --st 10"),
    (("--mngs", "1100"), "--mngs (1100) must be below --mxgs (1100)"),
    (("--mngs", "1200"), "--mngs (1200) must be below --mxgs (1100)"),
    (("--mut", "0"), "--mut must be a number above 0"),
    (("--mut", "fast"), "--mut must be a number above 0"),
    (("--ins-start", "0"), "--ins-start must be above 0"),
    (("--del-end=-1e-11",), "--del-end must be above 0"),
], ids=["ge_vs_st", "mngs_eq_mxgs", "mngs_gt_mxgs", "mut_zero", "mut_text", "ins_zero",
        "del_negative"])
def test_init_refuses_bad_settings_in_one_line(tmp_path, change, message):
    r = _init(tmp_path, *change)
    assert r.returncode != 0
    assert message in r.stderr and "Traceback" not in r.stderr
    assert not (tmp_path / "search_state.json").exists()
    assert not (tmp_path / "slurm_grid").exists()


SLURM_TIME_ERROR = ("--slurm-time '48h' is not a SLURM time; use minutes, MM:SS, HH:MM:SS, "
                    "D-HH, D-HH:MM or D-HH:MM:SS")


@pytest.mark.parametrize("scheduler", ["slurm", "local"])
def test_init_refuses_a_walltime_slurm_cannot_read_in_one_line(tmp_path, scheduler):
    r = _init(tmp_path, "--scheduler", scheduler, "--slurm-time", "48h", "--slurm-no-probe")
    assert r.returncode != 0
    assert r.stderr.strip().splitlines() == [f"printe-grid init: error: {SLURM_TIME_ERROR}"]
    assert not (tmp_path / "search_state.json").exists()
    assert not (tmp_path / "slurm_grid").exists()


def test_the_sbatch_plan_never_replaces_an_unreadable_walltime():
    from printe.grid import slurm_introspect as si
    from printe.grid import slurm_sbatch as sb
    req = sb.SbatchRequest(threads=4, n_combos=3, job_name="j", outdir="o", partition=None,
                           account=None, qos=None, cpus_per_task=None, mem=None, time="48h",
                           pack="off", combos_per_node=None, max_concurrent=None,
                           use_logical_cpus=False, no_probe=True, probe_timeout=5)
    with pytest.raises(ValueError, match=r"^--slurm-time '48h' is not a SLURM time; use minutes"):
        sb.plan_sbatch(si.ClusterProfile(), req)


def _run_folder(root, i, log):
    d = root / f"insertion_rates_{i}e-12_deletion_rates_1e-11_solo_ratio_5_length_bias_0"
    d.mkdir()
    (d / "pipeline.log").write_text(log)


def test_next_with_too_few_harvested_runs_says_what_became_of_the_runs(tmp_path):
    """init's 6 runs: 4 finished (one stopped early), 1 failed, 1 never started. Nothing of the
    search runs any more (local: no worker), so they failed, and 6 can never reach 30."""
    assert _init(tmp_path).returncode == 0
    _training(tmp_path, n=4)
    for i in (1, 2, 3):
        _run_folder(tmp_path, i, "Pipeline completed at today\n")
    _run_folder(tmp_path, 4, "Stopping at generation 10\nPipeline completed at today\n")
    _run_folder(tmp_path, 5, "Projection ...\n")
    r = _grid(tmp_path, "next", "--samples", "5", "--candidate-pool", "300")
    assert r.returncode != 0
    assert "Traceback" not in r.stderr
    assert r.stderr.strip().splitlines() == [
        "printe-grid next: error: training_data.tsv holds 4 harvested runs; the surrogate model "
        "needs at least 30.",
        "  This search launched 6 runs: 4 finished, 1 failed before finishing, 1 never started.",
        "  For why a run failed, see its pipeline.log and pipeline.error, and the task logs in "
        "slurm_logs/.",
        "  As it launched 6, this search cannot reach 30 runs: start a new search in a new "
        "folder with printe-grid init --samples 30 or more."]
    assert not (tmp_path / "slurm_grid" / "combos_round_1.tsv").exists()


def test_next_says_to_harvest_again_while_runs_are_still_going(tmp_path, monkeypatch):
    assert _init(tmp_path).returncode == 0
    _training(tmp_path, n=12)
    state = _state(tmp_path)
    state["total_sims_launched"] = 40
    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(gs, "_tasks_running", lambda *_a: 28)
    said = gs._too_few_runs(state, 12, "local").splitlines()
    assert said[1:] == ["  This search launched 40 runs: 0 finished, 40 have not finished "
                        "(28 task(s) still running or queued).",
                        "  Run printe-grid harvest again once more runs have finished."]


def test_init_notes_that_next_needs_30_runs(tmp_path):
    r = _init(tmp_path)                                     # --samples 6
    assert r.returncode == 0, r.stderr
    assert ("Note: printe-grid next (and run_loop) learns from at least 30 harvested runs, "
            "and this round has 6.") in r.stdout
    r = _init(tmp_path / "big", "--samples", "30")
    assert r.returncode == 0 and "Note: printe-grid next" not in r.stdout


@pytest.mark.parametrize("flags, error", [
    (("--sr-end", "150"), "--sr-end 150: the solo-LTR % (PrinTE -sr) must be from 0 to 100"),
    (("--sr-start", "-5"), "--sr-start -5: the solo-LTR % (PrinTE -sr) must be from 0 to 100"),
    (("--k-start", "-1"), "--k-start -1: the length bias (PrinTE -k) must be 0 or more"),
    (("--sr-start", "50", "--sr-end", "40"), "--sr-start 50 is above --sr-end 40"),
    (("--k-step", "0"), "--k-step must be 1 or more, got 0"),
])
def test_init_refuses_a_solo_ltr_or_length_bias_range_prinTE_cannot_run(tmp_path, flags, error):
    r = _init(tmp_path, *flags)
    assert r.returncode != 0
    assert r.stderr.strip().splitlines() == [f"printe-grid init: error: {error}"]
    assert not (tmp_path / "search_state.json").exists()


def test_next_under_run_loop_does_not_print_how_to_launch_the_round(tmp_path):
    assert _init(tmp_path).returncode == 0
    _training(tmp_path)
    assert "To run:" in _next(tmp_path).stdout
    out = _next(tmp_path, "--no-launch-hint").stdout
    assert "To run:" not in out and "To submit:" not in out and "Saved model" in out
    help_text = _grid(tmp_path, "next", "--help").stdout
    assert "--no-launch-hint" not in help_text


def test_harvest_outside_the_search_folder_says_where_to_run_it(tmp_path):
    search = tmp_path / "search"
    assert _init(search).returncode == 0
    elsewhere = tmp_path / "elsewhere"
    elsewhere.mkdir()
    r = _grid(elsewhere, "harvest")
    assert r.returncode != 0
    assert r.stderr.strip().splitlines() == [
        f"printe-grid harvest: error: there is no search_state.json in {elsewhere.resolve()}. "
        "Run harvest in the folder where you ran printe-grid init, or pass --run-dir <that "
        "folder> (to sort runs made without init, give --ge, --mngs and --mxgs instead)."]
    r = _grid(elsewhere, "harvest", "--run-dir", str(search))      # the search's own settings
    assert r.returncode == 0, r.stderr
    assert "Target range: [900 .. 1,100]" in r.stdout
    assert (search / "training_data.tsv").exists()
    assert not (elsewhere / "training_data.tsv").exists()
    r = _grid(elsewhere, "next")
    assert r.returncode != 0 and r.stderr.strip() == (
        f"printe-grid next: error: there is no search_state.json in {elsewhere.resolve()}. "
        "Run next in the folder where you ran printe-grid init.")


def test_help_and_harvest_do_not_load_numpy_scipy_or_sklearn():
    """They take up to a minute to import on a busy login node; only init and next need them."""
    code = ("import sys, printe.grid.guided_search as gs\n"
            "heavy = [m for m in sys.modules if m.split('.')[0] in ('numpy', 'scipy', 'sklearn')]\n"
            "print(heavy)")
    out = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True, env=ENV)
    assert out.returncode == 0, out.stderr
    assert out.stdout.strip() == "[]"


def test_next_refuses_a_saved_walltime_slurm_cannot_read_before_writing_anything(tmp_path):
    """A saved --slurm-time that SLURM cannot read is refused in one line before the round
    is drawn, as init refuses it."""
    assert _init(tmp_path, "--scheduler", "slurm", "--slurm-no-probe").returncode == 0
    state = _state(tmp_path)
    state["slurm_args"]["slurm_time"] = "48h"
    (tmp_path / "search_state.json").write_text(json.dumps(state))
    _training(tmp_path)
    before = sorted(p.name for p in (tmp_path / "slurm_grid").iterdir())
    r = _grid(tmp_path, "next", "--samples", "5", "--candidate-pool", "300")
    assert r.returncode != 0
    assert r.stderr.strip().splitlines() == [
        f"printe-grid next: error: search_state.json: {SLURM_TIME_ERROR}"]
    assert sorted(p.name for p in (tmp_path / "slurm_grid").iterdir()) == before


def test_init_without_printe_script_uses_the_one_printe_runs(tmp_path):
    # Users rarely know where PrinTE.sh lives; init finds the one the printe command runs.
    from pathlib import Path

    from printe._cli import _pipeline

    root = tmp_path / "search"
    root.mkdir()
    for name in INPUTS:
        (root / name).write_text("")
    r = _grid(root, "init", "--samples", "6", "--ge", "20", "--st", "10", "--mut", "7e-9",
              "--mxgs", "1100", "--mngs", "900", "--tstv", "2", "--threads", "2",
              "--bed", "b.bed", "--fasta", "g.fa", "--clean-lib", "lib.fa",
              "--ratios", "r.tsv", "--seed", "7")
    assert r.returncode == 0, r.stderr
    recorded = Path(_state(root)["printe_args"]["printe_script"])
    assert recorded.resolve() == _pipeline().resolve()
