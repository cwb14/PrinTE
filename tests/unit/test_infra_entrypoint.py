"""The container runs printe for options, and a shell command or a program as given.

Nextflow's docker and AWS Batch executors start a task as `bash ...` or `/bin/bash ...`
on the image's own entrypoint, and with Fusion as `/usr/bin/fusion bash ...`, while
`docker run <image> --version` and `./printe.sif --version` must still run printe. These
tests run the Dockerfile's ENTRYPOINT and the Apptainer %runscript as the container would,
with the image's paths pointed at the scripts in containers/ and a stand-in printe on
PATH."""

import json
import os
import re
import stat
from pathlib import Path
from subprocess import run

import pytest

REPO = Path(__file__).resolve().parents[2]
ACTIVATOR = "/usr/local/bin/_entrypoint.sh"  # micromamba's: activate the env, exec "$@"

CASES = [
    (["--version"], "printe [--version]"),
    ([], "printe"),
    (["-f", "my genome.fa", "-ge", "10"], "printe [-f] [my genome.fa] [-ge] [10]"),
    (["-b"], "printe [-b]"),
    (["bash", "-c", "echo shell ran"], "shell ran"),
    (["/bin/bash", "-c", "echo shell ran"], "shell ran"),
    (["sh", "-c", "echo shell ran"], "shell ran"),
    (["/bin/sh", "-c", "echo shell ran"], "shell ran"),
    (["env", "X=1", "sh", "-c", "echo shell ran $X"], "shell ran 1"),
    (["/usr/bin/env", "X=1", "sh", "-c", "echo shell ran $X"], "shell ran 1"),
    # PrinTE's other commands run as given: ./printe.sif printe-benchmark ..., python -m ...
    (["printe", "--version"], "printe [--version]"),
    (["printe-benchmark", "-h"], "printe-benchmark [-h]"),
    (["printe-grid", "harvest"], "printe-grid [harvest]"),
    (["python", "-m", "printe.paths"], "python [-m] [printe.paths]"),
    (["Rscript", "x.R"], "Rscript [x.R]"),
    # an absolute path to a program runs it, as Fusion's launcher starts a task
    (["{launcher}", "bash", "-c", "echo shell ran"], "launcher: shell ran"),
    # an absolute path to anything else is an argument of printe
    (["{data}", "-ge", "10"], "printe [{data}] [-ge] [10]"),
    (["{folder}"], "printe [{folder}]"),
    (["{missing}"], "printe [{missing}]"),
]


def _copied_into_image():
    """{path in the image: file in this checkout} for what the Dockerfile copies from
    containers/."""
    found = {}
    for line in (REPO / "Dockerfile").read_text().splitlines():
        words = line.split()
        if words[:1] == ["COPY"]:
            paths = [w for w in words[1:] if not w.startswith("--")]
            for src in paths[:-1]:
                if src.startswith("containers/"):
                    found[paths[-1]] = REPO / src
    return found


@pytest.fixture
def image(tmp_path):
    """Stand-ins for the image: a printe that reports its arguments, an activator that
    runs its arguments, and the absolute paths the cases name: a launcher program that
    runs its arguments, a data file, a folder and a path that does not exist."""
    bin_dir = tmp_path / "bin"
    bin_dir.mkdir()
    for tool in ("printe", "printe-benchmark", "printe-grid", "python", "Rscript"):
        (bin_dir / tool).write_text(
            f'#!/bin/sh\nprintf {tool}\nfor a in "$@"; do printf " [%s]" "$a"; done\necho\n')
        (bin_dir / tool).chmod(0o755)
    activator = tmp_path / "activate.sh"
    activator.write_text('#!/bin/sh\nexec "$@"\n')
    launcher = tmp_path / "opt" / "launcher"
    launcher.parent.mkdir()
    launcher.write_text('#!/bin/sh\nprintf "launcher: "\nexec "$@"\n')
    for f in (bin_dir / "printe", activator, launcher):
        f.chmod(0o755)
    data = tmp_path / "my genome.fa"
    data.write_text(">chr1\nACGT\n")
    paths = {"{launcher}": str(launcher), "{data}": str(data), "{folder}": str(bin_dir),
             "{missing}": str(tmp_path / "no_such_program")}
    mapping = {ACTIVATOR: str(activator)}
    mapping.update({k: str(v) for k, v in _copied_into_image().items()})
    env = {"PATH": f"{bin_dir}:/usr/bin:/bin", "HOME": str(tmp_path)}
    return mapping, env, paths


def _fill(text, paths):
    for key, path in paths.items():
        text = text.replace(key, path)
    return text


def _entrypoint():
    lines = [ln for ln in (REPO / "Dockerfile").read_text().splitlines()
             if ln.startswith("ENTRYPOINT")]
    return json.loads(lines[-1].split(None, 1)[1])


@pytest.mark.parametrize("args, expected", CASES)
def test_docker_entrypoint(image, args, expected):
    mapping, env, paths = image
    argv = [mapping.get(word, word) for word in _entrypoint()]
    args = [_fill(a, paths) for a in args]
    r = run([*argv, *args], capture_output=True, text=True, env=env)
    assert r.returncode == 0, r.stderr
    assert r.stdout.strip() == _fill(expected, paths)


@pytest.mark.parametrize("args, expected", CASES)
def test_apptainer_runscript(image, tmp_path, args, expected):
    mapping, env, paths = image
    args = [_fill(a, paths) for a in args]
    expected = _fill(expected, paths)
    text = (REPO / "containers/printe.def").read_text()
    body = re.search(r"^%runscript\n(.*?)(?=^%|\Z)", text, re.MULTILINE | re.DOTALL).group(1)
    for in_image, local in mapping.items():
        body = body.replace(in_image, local)
    script = tmp_path / "runscript"
    script.write_text("#!/bin/sh\n" + body)
    r = run(["/bin/sh", str(script), *args], capture_output=True, text=True, env=env)
    assert r.returncode == 0, r.stderr
    assert r.stdout.strip() == expected


def test_entrypoint_script_is_executable_in_the_checkout():
    scripts = _copied_into_image().values()
    assert scripts, "the Dockerfile copies no entrypoint script from containers/"
    for f in scripts:
        assert os.stat(f).st_mode & stat.S_IXUSR, f"{f} is not executable"


def test_dockerfile_makes_the_entrypoint_executable_in_the_image():
    # The build context need not keep the exec bit (a zip download, a Windows checkout).
    copies = [ln.split() for ln in (REPO / "Dockerfile").read_text().splitlines()
              if ln.startswith("COPY") and "containers/" in ln]
    assert copies
    for words in copies:
        assert "--chmod=0755" in words, " ".join(words)


def test_dockerfile_asks_for_the_buildkit_frontend_that_copy_chmod_needs():
    lines = (REPO / "Dockerfile").read_text().splitlines()
    assert any(ln.startswith("COPY --chmod") for ln in lines)
    assert lines[0] == "# syntax=docker/dockerfile:1"
