"""-profile conda builds its environment from environment.yml, which carries PrinTE's
dependencies but not PrinTE, so its tasks run the PrinTE of the pipeline's own
checkout: `printe` from nf/bin and the package from src/."""

import re
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[2]
VERSION = re.search(
    r'^__version__ = "([^"]+)"', (REPO / "src/printe/__init__.py").read_text(), re.MULTILINE
).group(1)
NEXTFLOW = shutil.which("nextflow")


def test_printe_runs_the_printe_sh_of_its_checkout(tmp_path):
    checkout = tmp_path / "checkout"
    (checkout / "nf" / "bin").mkdir(parents=True)
    shutil.copy2(REPO / "nf" / "bin" / "printe", checkout / "nf" / "bin" / "printe")
    (checkout / "PrinTE.sh").write_text(
        'printf "this checkout:"; for a in "$@"; do printf " [%s]" "$a"; done; echo\n')
    r = subprocess.run([str(checkout / "nf" / "bin" / "printe"), "-f", "my genome.fa", "-s", "7"],
                       capture_output=True, text=True, cwd=tmp_path,
                       env={"PATH": "/usr/bin:/bin", "HOME": str(tmp_path)})
    assert r.returncode == 0, r.stderr
    assert r.stdout == "this checkout: [-f] [my genome.fa] [-s] [7]\n"


def test_printe_needs_no_installed_package(tmp_path):
    # What the conda env gives: an interpreter without PrinTE. -S drops site-packages, so
    # an installed printe cannot be imported, only the checkout's src/ on PYTHONPATH.
    interpreter = tmp_path / "env_bin"
    interpreter.mkdir()
    (interpreter / "python").write_text(f'#!/bin/sh\nexec "{sys.executable}" -S "$@"\n')
    (interpreter / "python").chmod(0o755)
    env = {"PATH": f"{REPO / 'nf' / 'bin'}:{interpreter}:/usr/bin:/bin", "HOME": str(tmp_path)}
    bare = subprocess.run(["python", "-c", "import printe"], capture_output=True, cwd=tmp_path,
                          env=env)
    assert bare.returncode != 0, "the stand-in interpreter can import an installed printe"
    r = subprocess.run(["printe", "--version"], capture_output=True, text=True, cwd=tmp_path,
                       env=env)
    assert r.returncode == 0, r.stderr
    assert r.stdout.strip() == f"PrinTE {VERSION}"


@pytest.mark.skipif(NEXTFLOW is None, reason="needs nextflow on PATH")
def test_conda_profile_gives_tasks_this_checkout_and_a_writable_cache(tmp_path):
    r = subprocess.run([NEXTFLOW, "config", str(REPO), "-profile", "conda", "-flat"],
                       capture_output=True, text=True, cwd=tmp_path, check=True)
    env = dict(re.findall(r"^env\.(\w+) = '(.*)'$", r.stdout, re.MULTILINE))
    assert env.get("PATH") == f"{REPO}/nf/bin:$PATH"
    assert env.get("PYTHONPATH") == f"{REPO}/src"
    # A task exports it after activating the environment; ltr_mutator is built and Kmer2LTR
    # fetched there once, for all tasks, unless the user set PRINTE_CACHE.
    task = (f'export PRINTE_CACHE="{env["PRINTE_CACHE"]}"; mkdir -p "$PRINTE_CACHE/bin" '
            '&& touch "$PRINTE_CACHE/bin/probe" && printf %s "$PRINTE_CACHE"')
    conda_env = tmp_path / "conda_env"
    conda_env.mkdir()
    cache = subprocess.run(["bash", "-c", task], capture_output=True, text=True, check=True,
                           env={"PATH": "/usr/bin:/bin", "CONDA_PREFIX": str(conda_env)}).stdout
    assert Path(cache).parent == conda_env / "share"
    assert (Path(cache) / "bin" / "probe").is_file()
    own = tmp_path / "own_cache"
    kept = subprocess.run(["bash", "-c", task], capture_output=True, text=True, check=True,
                          env={"PATH": "/usr/bin:/bin", "CONDA_PREFIX": str(conda_env),
                               "PRINTE_CACHE": str(own)}).stdout
    assert kept == str(own)
    conda = re.search(r"^process\.conda = '(.*)'$", r.stdout, re.MULTILINE)
    assert conda and conda.group(1) == f"{REPO}/environment.yml"
