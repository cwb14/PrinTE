"""The grid launcher must run the runner as a module, so it works from an
installed package (a container) where the .py file cannot import relatively."""

import subprocess
import sys
from argparse import Namespace

from printe.grid.grid_utils import write_local_array_script


def _args():
    return Namespace(
        threads=4, slurm_outdir="slurm_logs", clean_lib="lib_clean.fa", te_lib=None,
        printe_script="/opt/printe/PrinTE.sh", ge=20, st=10, mut=7e-9, tstv=2.0,
        mxgs=5000000, mngs=1000000, bed="b.bed", fasta="g.fa", ratios="r.tsv",
    )


def test_local_launcher_runs_runner_as_module(tmp_path):
    sh = tmp_path / "slurm_grid" / "submit_array.sh"
    runner = tmp_path / "site-packages" / "printe" / "grid" / "guided_search.py"
    write_local_array_script(sh, _args(), tmp_path / "combos.tsv", 2, runner, 2)
    text = sh.read_text()
    assert "python -m printe.grid.guided_search" in text
    assert f'python "{runner}"' not in text
    assert "/opt/printe/PrinTE.sh" in text


def test_sbatch_launcher_runs_runner_as_module(tmp_path):
    from printe.grid import slurm_sbatch as sb
    runner = tmp_path / "site-packages" / "printe" / "grid" / "guided_search.py"
    args = _args()
    for mode in ("single", "packed"):
        plan = _plan(sb, mode)
        text = sb.render_sbatch_script(plan, args, runner, tmp_path / "combos.tsv")
        assert "python -m printe.grid.guided_search" in text
        assert f'python "{runner}"' not in text


def _plan(sb, mode):
    return sb.SbatchPlan(
        mode=mode, combos_per_element=2, n_combos=4, n_elements=2,
        array_throttle=None, cpus_per_task=2, exclusive=False, mem_directive="",
        time_str="01:00:00", partition=None, account=None, qos=None, chunks=[],
        directives=["#SBATCH -J t"], header_comments=["test"], degraded=False)


def test_modules_import_and_run_under_dash_m():
    for mod in ("printe.grid.guided_search", "printe.grid.run_loop"):
        r = subprocess.run([sys.executable, "-m", mod, "--help"],
                           capture_output=True, text=True)
        assert r.returncode == 0, r.stderr


def test_local_launcher_fails_when_a_task_fails(tmp_path):
    # A container user who runs the printed launcher on the host has no `python` there:
    # every task fails at once, and the round must say so, not "All tasks complete".
    sh = tmp_path / "slurm_grid" / "submit_array.sh"
    write_local_array_script(sh, _args(), tmp_path / "combos.tsv", 2,
                             tmp_path / "guided_search.py", 2)
    fake = tmp_path / "bin"
    fake.mkdir()
    (fake / "python").write_text("#!/bin/sh\nexit 3\n")
    (fake / "python").chmod(0o755)
    env = {"PATH": f"{fake}:/usr/bin:/bin"}
    r = subprocess.run(["bash", str(sh)], cwd=tmp_path, capture_output=True, text=True, env=env)
    assert r.returncode == 1, r.stdout + r.stderr
    assert "2 of 2 task(s) failed" in r.stderr and "All tasks complete" not in r.stdout
    assert "task 0 failed; see slurm_logs/task_0.err" in r.stderr


def test_init_inside_the_image_says_to_launch_through_it(monkeypatch, tmp_path):
    from printe.grid import guided_search as gs
    monkeypatch.setenv("APPTAINER_CONTAINER", "/scratch/me/printe.sif")
    hint = gs._submit_hint("local", tmp_path / "slurm_grid" / "submit_array.sh")
    assert hint.startswith("nohup apptainer exec /scratch/me/printe.sif bash "), hint
    monkeypatch.delenv("APPTAINER_CONTAINER")
    monkeypatch.delenv("SINGULARITY_CONTAINER", raising=False)
    assert gs._submit_hint("local", tmp_path / "s.sh").startswith("nohup bash ")
