"""run_loop runs guided_search as a module and recognizes this search's workers."""

import sys

import pytest

from printe.grid import run_loop


def test_guided_search_cmd_is_module_form():
    cmd = run_loop.guided_search_cmd("harvest", "--run-dir", ".")
    assert cmd == [sys.executable, "-m", "printe.grid.guided_search",
                   "harvest", "--run-dir", "."]


def _argv(combo):
    return ["python", "-m", "printe.grid.guided_search", "--run-one",
            "--combo-file", combo, "--combo-index", "3"]


def test_is_worker_matches_absolute_combo_file(tmp_path):
    combo = tmp_path / "slurm_grid" / "combos.tsv"
    assert run_loop.is_worker(_argv(str(combo)), combo)


def test_is_worker_rejects_other_search(tmp_path):
    mine = tmp_path / "a" / "slurm_grid" / "combos.tsv"
    other = tmp_path / "b" / "slurm_grid" / "combos.tsv"
    assert not run_loop.is_worker(_argv(str(other)), mine)


def test_is_worker_relative_combo_uses_process_cwd(tmp_path):
    mine = tmp_path / "a" / "slurm_grid" / "combos.tsv"
    argv = _argv("slurm_grid/combos.tsv")
    assert run_loop.is_worker(argv, mine, cwd=tmp_path / "a")
    assert not run_loop.is_worker(argv, mine, cwd=tmp_path / "b")


def test_is_worker_rejects_harvest_and_old_script_form(tmp_path):
    combo = tmp_path / "combos.tsv"
    assert not run_loop.is_worker(
        ["python", "-m", "printe.grid.guided_search", "harvest"], combo)
    assert not run_loop.is_worker(["python", "-m", "printe.grid.run_loop",
                                   "--run-one", "--combo-file", str(combo)], combo)


def test_count_live_workers_lists_only_the_current_users_processes(tmp_path, monkeypatch):
    """Other users' worker folders cannot be read (/proc/<pid>/cwd), so their searches
    must not be counted: ps lists only this user's processes."""
    import os
    import pwd
    import subprocess

    combo = tmp_path / "slurm_grid" / "combos.tsv"
    calls = []

    def fake_run(cmd, **kw):
        calls.append(cmd)
        out = f"  4242 python -m printe.grid.guided_search --run-one --combo-file {combo}\n"
        return subprocess.CompletedProcess(cmd, 0, stdout=out, stderr="")

    monkeypatch.setattr(run_loop.subprocess, "run", fake_run)
    assert run_loop.count_live_workers(combo) == 1
    (cmd,) = calls
    assert cmd[0] == "ps" and "-A" not in cmd
    assert cmd[cmd.index("-U") + 1] in (pwd.getpwuid(os.getuid()).pw_name, str(os.getuid()))


def test_a_worker_of_any_round_counts_for_its_own_search(tmp_path):
    """Each round's array reads its own combos_round_<N>.tsv in the search's slurm_grid/;
    a worker of any round counts for that search, and only for it."""
    latest = tmp_path / "a" / "slurm_grid" / "combos.tsv"
    assert run_loop.is_worker(_argv(str(tmp_path / "a" / "slurm_grid" / "combos_round_3.tsv")),
                              latest)
    assert run_loop.is_worker(_argv("slurm_grid/combos_round_0.tsv"), latest, cwd=tmp_path / "a")
    assert not run_loop.is_worker(
        _argv(str(tmp_path / "b" / "slurm_grid" / "combos_round_3.tsv")), latest)


def test_slurm_messages_name_the_command_to_run(monkeypatch):
    def missing(*_args, **_kw):
        raise FileNotFoundError("squeue")
    monkeypatch.setattr(run_loop.subprocess, "run", missing)
    for call in (lambda: run_loop.squeue_active("printe_grid"),
                 lambda: run_loop.sbatch_submit(".", "slurm_grid/submit_array.sbatch")):
        with pytest.raises(SystemExit) as e:
            call()
        assert "python -m printe.grid.run_loop" in str(e.value)
        assert "run_loop.py" not in str(e.value)


# ---- the end of the loop --------------------------------------------------------------------

def _loop(tmp_path, monkeypatch, scheduler, *argv):
    """run_loop's main in a search folder, its commands recorded instead of run: harvest
    finds no hit, next writes the round's launcher."""
    import json
    (tmp_path / "search_state.json").write_text(json.dumps({"slurm_args": {"scheduler": scheduler}}))
    (tmp_path / "slurm_grid").mkdir()
    for name in ("submit_array.sh", "submit_array.sbatch"):
        (tmp_path / "slurm_grid" / name).write_text("")
    (tmp_path / "slurm_grid" / "combos.tsv").write_text("ir\tdr\tsr\tlb\n")
    calls = []

    def run_cmd(label, cmd, cwd, capture_to=None):
        calls.append((label, cmd))
        return 0
    monkeypatch.setattr(run_loop, "run_cmd", run_cmd)
    monkeypatch.setattr(run_loop, "wait_for_inflight", lambda *_a, **_k: None)
    monkeypatch.setattr(run_loop, "reconcile_round_slurm", lambda *_a: None)
    monkeypatch.setattr(run_loop, "launch_round_slurm",
                        lambda *_a: calls.append(("round", ["sbatch"])))
    monkeypatch.setattr(run_loop.shutil, "which", lambda _tool: "/usr/bin/true")
    monkeypatch.setattr(run_loop.signal, "signal", lambda *_a: None)
    monkeypatch.setattr(sys, "argv", ["run_loop", "--run-dir", str(tmp_path), *argv])
    run_loop.main()
    return calls


@pytest.mark.parametrize("scheduler", ["local", "slurm"])
def test_the_last_round_launched_is_harvested_and_purged(tmp_path, monkeypatch, capsys, scheduler):
    """--max-rounds 1: round 0 is harvested, one round launched, and that round harvested and
    purged before the loop stops, so training_data.tsv holds it and its genomes are gone."""
    calls = _loop(tmp_path, monkeypatch, scheduler, "--max-rounds", "1")
    assert [label for label, _ in calls] == ["harvest", "purge", "next", "round",
                                             "harvest", "purge"]
    out = capsys.readouterr().out
    assert "Reached --max-rounds 1 with 0 of 200 hits; every round launched has been harvested" in out


def test_max_rounds_0_harvests_what_is_there_and_launches_nothing(tmp_path, monkeypatch):
    calls = _loop(tmp_path, monkeypatch, "local", "--max-rounds", "0", "--no-purge")
    assert [label for label, _ in calls] == ["harvest"]


def test_run_loop_asks_next_not_to_print_how_to_launch_the_round(tmp_path, monkeypatch):
    calls = _loop(tmp_path, monkeypatch, "local", "--max-rounds", "1")
    nxt = [cmd for label, cmd in calls if label == "next"]
    assert nxt and "--no-launch-hint" in nxt[0]
