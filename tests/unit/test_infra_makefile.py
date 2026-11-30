"""Makefile targets that touch files: fetch-data keeps only a verified download, and
clean removes the built mutator and nothing outside the checkout.

Each test copies the Makefile into an empty directory, so its targets act there and
never on this checkout."""

import hashlib
import os
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[2]

# ltr-db.fa.gz is attached to the v1.0.0 release only.
LTRDB_URL = "https://github.com/cwb14/PrinTE/releases/download/v1.0.0/ltr-db.fa.gz"
LTRDB_SHA256 = "6d653594ca08c78b3433d940bdd47c36e3fdd335352daecdb5a77c9c10cfa91e"

MAKE = shutil.which("make")

pytestmark = pytest.mark.skipif(MAKE is None, reason="needs make")


def make(root, *args, env=None):
    return subprocess.run([MAKE, "--no-print-directory", "-C", str(root), *args],
                          capture_output=True, text=True, env=env)


@pytest.fixture
def checkout(tmp_path):
    root = tmp_path / "checkout"
    (root / "data").mkdir(parents=True)
    (root / "src/printe").mkdir(parents=True)
    shutil.copy(REPO / "Makefile", root / "Makefile")
    shutil.copy(REPO / "src/printe/__init__.py", root / "src/printe")  # the version
    return root


def test_fetch_data_downloads_the_v1_0_0_asset_and_checks_it():
    r = make(REPO, "-n", "fetch-data")
    assert r.returncode == 0, r.stderr
    assert LTRDB_URL in r.stdout
    assert LTRDB_SHA256 in r.stdout
    assert "ltr-db.fa.gz.part" in r.stdout


@pytest.mark.skipif(shutil.which("curl") is None, reason="needs curl")
def test_fetch_data_keeps_a_download_whose_checksum_matches(checkout, tmp_path):
    asset = tmp_path / "asset.fa.gz"
    asset.write_bytes(b">ltr1\nACGTACGT\n" * 50)
    sha = hashlib.sha256(asset.read_bytes()).hexdigest()
    r = make(checkout, "fetch-data", f"LTRDB_URL=file://{asset}", f"LTRDB_SHA256={sha}")
    assert r.returncode == 0, r.stdout + r.stderr
    assert (checkout / "data/ltr-db.fa.gz").read_bytes() == asset.read_bytes()
    assert not (checkout / "data/ltr-db.fa.gz.part").exists()


@pytest.mark.skipif(shutil.which("curl") is None, reason="needs curl")
def test_fetch_data_refuses_a_download_whose_checksum_differs(checkout, tmp_path):
    asset = tmp_path / "asset.fa.gz"
    asset.write_bytes(b"not the database\n")
    kept = checkout / "data/ltr-db.fa.gz"
    kept.write_bytes(b"an earlier, verified copy\n")
    r = make(checkout, "fetch-data", f"LTRDB_URL=file://{asset}", f"LTRDB_SHA256={'0' * 64}")
    assert r.returncode != 0
    assert "checksum" in (r.stdout + r.stderr).lower()
    assert kept.read_bytes() == b"an earlier, verified copy\n"
    assert not (checkout / "data/ltr-db.fa.gz.part").exists()


def test_fetch_data_names_the_missing_checksum_tool(checkout, tmp_path):
    # Only what the recipe needs besides a checksum tool, so neither sha256sum nor
    # shasum can be found.
    tools = tmp_path / "tools"
    tools.mkdir()
    for name in ("curl", "sed", "uname", "rm", "mv"):
        if shutil.which(name):
            (tools / name).symlink_to(shutil.which(name))
    asset = tmp_path / "asset.fa.gz"
    asset.write_bytes(b">ltr1\nACGT\n")
    sha = hashlib.sha256(asset.read_bytes()).hexdigest()
    r = make(checkout, "fetch-data", f"LTRDB_URL=file://{asset}", f"LTRDB_SHA256={sha}",
             env={"PATH": str(tools), "HOME": str(tmp_path)})
    assert r.returncode != 0
    assert "sha256sum or shasum" in r.stderr, r.stderr
    assert "failed its checksum" not in r.stderr
    assert not (checkout / "data/ltr-db.fa.gz").exists()
    assert not (checkout / "data/ltr-db.fa.gz.part").exists()


def _can_build_mutator():
    """What the Makefile's ltr_mutator rule needs: g++ (make's default C++ compiler)
    with OpenMP, and on macOS an OpenMP library: the conda environment's, else
    Homebrew's libomp."""
    if sys.platform == "darwin":
        conda = os.environ.get("CONDA_PREFIX")
        if conda and (Path(conda) / "include" / "omp.h").is_file():
            return True
        brew = shutil.which("brew")
        if brew is None:
            return False
        r = subprocess.run([brew, "--prefix", "libomp"], capture_output=True, text=True)
        return r.returncode == 0 and (Path(r.stdout.strip()) / "include" / "omp.h").is_file()
    return shutil.which("g++") is not None


@pytest.mark.skipif(not _can_build_mutator(), reason="cannot build ltr_mutator here")
def test_the_built_mutator_appears_only_once_complete(checkout, tmp_path):
    # Tasks that share a PRINTE_CACHE build the mutator on first use, as PrinTE.sh does
    # (make -B ... MUTATOR=<cache>/bin/ltr_mutator), and a task that finds it there runs
    # it, even while another task's build is still writing it. So the compiler must write
    # somewhere else and the target must appear by a rename. A stand-in compiler records
    # where it was told to write and whether the target existed by then, so the check
    # does not depend on timing.
    (checkout / "src/printe/cpp").mkdir()
    shutil.copy(REPO / "src/printe/cpp/ltr_mutator.cpp", checkout / "src/printe/cpp")
    mutator = checkout / "cache" / "bin" / "ltr_mutator"
    record = tmp_path / "compiler_calls"
    cxx = tmp_path / "cxx"
    cxx.write_text(f"""#!/bin/bash
while [ $# -gt 0 ]; do [ "$1" = -o ] && out=$2; shift; done
printf '#!/bin/sh\\nexit 0\\n' > "$out"
chmod +x "$out"
printf '%s %s\\n' "$out" "$([ -e {mutator} ] && echo target_exists || echo target_absent)" >> {record}
""")
    cxx.chmod(0o755)
    r = make(checkout, "-s", "-B", "ltr-mutator", f"MUTATOR={mutator}", f"CXX={cxx}")
    assert r.returncode == 0, r.stdout + r.stderr
    (written,) = [ln.split() for ln in record.read_text().splitlines()]
    assert written[0] != str(mutator) and written[0].startswith(str(mutator)), written
    assert written[1] == "target_absent", written
    assert mutator.read_text() == "#!/bin/sh\nexit 0\n"
    assert os.access(mutator, os.X_OK)
    assert [p.name for p in mutator.parent.iterdir()] == ["ltr_mutator"]


def test_clean_ignores_a_prefix_set_in_the_environment(checkout, tmp_path):
    elsewhere = tmp_path / "prefix" / "bin"
    elsewhere.mkdir(parents=True)
    (elsewhere / "my_other_tool").write_text("keep\n")
    (elsewhere / "ltr_mutator").write_text("not built by this checkout\n")
    r = make(checkout, "clean", env={**os.environ, "PREFIX": str(tmp_path / "prefix")})
    assert r.returncode == 0, r.stderr
    assert (elsewhere / "my_other_tool").read_text() == "keep\n"
    assert (elsewhere / "ltr_mutator").exists()


def test_clean_removes_the_built_mutator_and_nothing_else_in_bin(checkout):
    bin_dir = checkout / "bin"
    bin_dir.mkdir()
    (bin_dir / "ltr_mutator").write_text("built\n")
    (bin_dir / "notes.txt").write_text("keep\n")
    assert make(checkout, "clean").returncode == 0
    assert not (bin_dir / "ltr_mutator").exists()
    assert (bin_dir / "notes.txt").read_text() == "keep\n"

    (bin_dir / "notes.txt").unlink()
    (bin_dir / "ltr_mutator").write_text("built\n")
    assert make(checkout, "clean").returncode == 0
    assert not bin_dir.exists()
