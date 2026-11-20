"""Package metadata and the conda recipe.

pyproject states the license as an SPDX expression; the conda package carries what a
default run needs (the reference libraries, the R scripts, the tools PrinTE calls)
and points PRINTE_DATA at them when the environment is activated."""

import os
import re
import shutil
import subprocess
import sys
from importlib.metadata import PackageNotFoundError, version
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[2]
PYPROJECT = (REPO / "pyproject.toml").read_text()
META = (REPO / "conda/meta.yaml").read_text()


def _section(text, name, indent):
    """Lines of a YAML block `name:` at the given indent, up to the next key there."""
    m = re.search(rf"^{' ' * indent}{name}:\n((?:{' ' * indent}[ -].*\n|\s*\n)*)",
                  text, re.MULTILINE)
    return m.group(1) if m else ""


def _requirements(kind):
    """Package names listed under requirements/<kind>, with their selector comments."""
    block = _section(_section(META, "requirements", 0), kind, 2)
    return {m.group(1): (m.group(2) or "") for m in
            re.finditer(r"^\s*-\s*([A-Za-z0-9][\w.\-]*)[^#\n]*(#.*)?$", block, re.MULTILINE)}


# --- pyproject.toml ---------------------------------------------------------------

def test_license_is_an_spdx_expression_with_its_file():
    assert re.search(r'^license = "GPL-3.0-or-later"$', PYPROJECT, re.MULTILINE)
    assert re.search(r'^license-files = \["LICENSE"\]$', PYPROJECT, re.MULTILINE)
    assert "License ::" not in PYPROJECT, "the license classifier is deprecated with SPDX"


def test_python_classifiers_run_from_the_required_version_to_the_newest_one_tested():
    floor = int(re.search(r'^requires-python = ">=3\.(\d+)"$', PYPROJECT, re.MULTILINE).group(1))
    listed = sorted(int(v) for v in
                    re.findall(r'"Programming Language :: Python :: 3\.(\d+)"', PYPROJECT))
    assert listed == list(range(floor, listed[-1] + 1)), listed
    ci = REPO / ".github" / "workflows" / "ci.yml"
    if ci.exists():
        matrix = re.search(r"^\s*python: \[(.*)\]$", ci.read_text(), re.MULTILINE).group(1)
        tested = sorted(int(v) for v in re.findall(r"3\.(\d+)", matrix))
        assert tested[0] == floor and tested[-1] == listed[-1], (tested, listed)


def test_build_backend_understands_spdx_licenses():
    requires = re.search(r"^requires = \[(.*)\]$", PYPROJECT, re.MULTILINE).group(1)
    assert '"setuptools>=77"' in requires
    assert "setuptools >=77" in _section(_section(META, "requirements", 0), "host", 2)


def _setuptools_77():
    try:
        return int(version("setuptools").split(".")[0]) >= 77
    except PackageNotFoundError:
        return False


@pytest.mark.skipif(not _setuptools_77(), reason="needs setuptools >= 77")
def test_wheel_metadata_carries_the_spdx_license(tmp_path):
    # The metadata step writes an egg-info next to the sources, so build from a copy.
    src = tmp_path / "src_tree"
    for rel in ("pyproject.toml", "README.md", "LICENSE", "PrinTE.sh", "src/printe/__init__.py"):
        (src / rel).parent.mkdir(parents=True, exist_ok=True)
        shutil.copy(REPO / rel, src / rel)
    out = tmp_path / "meta"
    out.mkdir()
    code = ("import sys, setuptools.build_meta as b; "
            "print(b.prepare_metadata_for_build_wheel(sys.argv[1]))")
    r = subprocess.run([sys.executable, "-c", code, str(out)], cwd=src,
                       capture_output=True, text=True, check=True)
    metadata = (out / r.stdout.strip().splitlines()[-1] / "METADATA").read_text()
    assert "License-Expression: GPL-3.0-or-later" in metadata
    assert "License-File: LICENSE" in metadata
    assert "Classifier: License ::" not in metadata


# --- conda recipe -----------------------------------------------------------------

def test_recipe_installs_the_tools_printe_calls():
    run_deps = _requirements("run")
    for tool in ("mafft", "trimal", "git"):  # Kmer2LTR's aligners; git fetches Kmer2LTR
        assert tool in run_deps, f"{tool} missing from requirements/run"


def test_recipe_brings_openmp_on_macos():
    for kind in ("host", "run"):
        reqs = _requirements(kind)
        assert "llvm-openmp" in reqs, f"llvm-openmp missing from requirements/{kind}"
        assert "[osx]" in reqs["llvm-openmp"]


def test_recipe_and_container_tests_check_the_mutators_interface_version():
    api = re.search(r'^MUTATOR_API="(.*)"$', (REPO / "PrinTE.sh").read_text(), re.MULTILINE).group(1)
    check = f'test "$(ltr_mutator -version)" = "{api}"'
    assert check in _section(_section(META, "test", 0), "commands", 2)
    container = (REPO / "containers" / "printe.def").read_text()
    assert check in container.split("%test", 1)[1]


def test_recipe_test_runs_a_burn_in():
    test_block = _section(META, "test", 0)
    for fixture in ("tiny_TE.lib", "tiny_cds.fa", "tiny_ratios.tsv"):
        assert f"tests/data/{fixture}" in _section(test_block, "source_files", 2)
    commands = _section(test_block, "commands", 2)
    assert "--burnin_only" in commands
    assert "test -s burnin.fasta" in commands


@pytest.fixture
def built_prefix(tmp_path):
    """Run conda/build.sh as conda-build would, with stand-ins for the compiler and pip."""
    prefix = tmp_path / "prefix"
    tools = tmp_path / "tools"
    tools.mkdir()
    cxx = tools / "cxx"
    cxx.write_text('#!/bin/bash\nwhile [ $# -gt 0 ]; do [ "$1" = -o ] && touch "$2"; shift; done\n')
    python = tools / "python"
    python.write_text('#!/bin/bash\necho "$@" > "$(dirname "$0")/pip_args"\n')
    for f in (cxx, python):
        f.chmod(0o755)
    env = {**os.environ, "PREFIX": str(prefix), "CXX": str(cxx), "PYTHON": str(python),
           "CXXFLAGS": "", "LDFLAGS": ""}
    subprocess.run(["bash", str(REPO / "conda/build.sh")], cwd=REPO, env=env, check=True,
                   capture_output=True, text=True)
    return prefix


def test_build_script_ships_data_and_r_beside_printe_sh(built_prefix):
    share = built_prefix / "share" / "printe"
    assert (built_prefix / "bin" / "ltr_mutator").is_file()
    for sub in ("data", "R"):
        for f in (REPO / sub).iterdir():
            if f.is_file():
                assert (share / sub / f.name).stat().st_size == f.stat().st_size, f


def test_activating_the_environment_points_printe_at_its_data(built_prefix):
    hooks = built_prefix / "etc" / "conda"
    env = {**os.environ, "CONDA_PREFIX": str(built_prefix), "PRINTE_DATA": ""}
    show = '. "$1"; printf "%s" "${PRINTE_DATA-unset}"'
    on = subprocess.run(["sh", "-c", show, "sh", str(hooks / "activate.d" / "printe.sh")],
                        env=env, capture_output=True, text=True, check=True).stdout
    assert on == str(built_prefix / "share" / "printe" / "data")
    off = subprocess.run(["sh", "-c", show, "sh", str(hooks / "deactivate.d" / "printe.sh")],
                         env={**env, "PRINTE_DATA": on}, capture_output=True, text=True,
                         check=True).stdout
    assert off == "unset"
    found = subprocess.run([sys.executable, "-m", "printe.paths", "TAIR10.cds.fa.gz"],
                           env={**env, "PRINTE_DATA": on, "PYTHONPATH": str(REPO / "src")},
                           capture_output=True, text=True, check=True).stdout.strip()
    assert found == str(built_prefix / "share" / "printe" / "data" / "TAIR10.cds.fa.gz")
