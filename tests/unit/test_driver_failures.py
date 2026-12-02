"""A step that fails says why on the terminal, not only in pipeline.error: the last lines it
wrote (its error output, or its output when it wrote no error), where the rest is, and, when
it ran out of memory, how much memory PrinTE needs and how to pick the run up. A step that
succeeds with a warning shows the warning once.

The steps here are stand-ins, in a copy of the package whose other modules are links to this
checkout's, so each run takes a moment."""

import os
import re
import shutil
import subprocess
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[2]
DATA = REPO / "tests" / "data"
FIXTURES = ("tiny_TE.lib", "tiny_cds.fa", "tiny_ratios.tsv")
BURNIN = ("-sz", "20kb", "-cn", "1", "-P", "4", "-itp", "10", "-c", "tiny_cds.fa",
          "-cl", "tiny_TE.lib", "-r", "tiny_ratios.tsv", "-t", "1", "-s", "7", "--burnin_only")
# Passes PrinTE's probe of the mutator and mutates nothing.
API3_STUB = '#!/bin/sh\n[ "$1" = -version ] && echo "ltr_mutator api 3"\nexit 0\n'
FASTA = ">chr1\n" + "ACGT" * 75 + "\n"
BED = "chr1\t10\t40\tgene1\tNA\t+\nchr1\t60\t160\tCopia1#LTR/Copia~LTRlen:20\tACGTA\t+\n"
START = ("-f", "start.fa", "-b", "start.bed", "-cl", "tiny_TE.lib", "-r", "tiny_ratios.tsv",
         "-F", "5e-6,1e-6", "-m", "1e-5", "-ge", "100", "-st", "100", "-t", "1", "-s", "7")
MEMORY = "PrinTE needs about 4 times the genome's size in memory"
BARE_KILLED = re.compile(r"line \d+: +\d+ Killed", re.M)


def checkout(tmp_path, **standins):
    """A copy of PrinTE.sh beside a package whose modules link to this checkout's, except
    the stand-ins: module name -> what it does when run (python -m). The rest of the module
    is the real one, which other steps import from."""
    root = tmp_path / "checkout"
    pkg = root / "src" / "printe"
    pkg.mkdir(parents=True)
    shutil.copy(REPO / "PrinTE.sh", root / "PrinTE.sh")
    for entry in (REPO / "src" / "printe").iterdir():
        if entry.name != "__pycache__" and entry.stem not in standins:
            (pkg / entry.name).symlink_to(entry)
    for name, body in standins.items():
        real = (REPO / "src" / "printe" / f"{name}.py").read_text()
        guard = 'if __name__ == "__main__":'
        assert real.count(guard) == 1, name
        run = "".join(f"    {line}\n" for line in (body or "pass").splitlines())
        (pkg / f"{name}.py").write_text(real.replace(guard, "if False:") + f"\n\n{guard}\n{run}")
    stub = tmp_path / "stub_mutator"
    stub.write_text(API3_STUB)
    stub.chmod(0o755)
    return root


def printe(root, cwd, *args):
    e = {k: v for k, v in os.environ.items() if k not in ("PRINTE_CACHE", "PRINTE_MUTATOR_DIR")}
    e["PRINTE_MUTATOR"] = str(root.parent / "stub_mutator")
    p = subprocess.run(["bash", str(root / "PrinTE.sh"), *map(str, args)], cwd=cwd,
                       capture_output=True, text=True, timeout=300, env=e)
    p.out = p.stdout + p.stderr
    return p


@pytest.fixture
def rundir(tmp_path):
    d = tmp_path / "run"
    d.mkdir()
    for name in FIXTURES:
        shutil.copy(DATA / name, d / name)
    return d


FAILS = {
    "error_on_stderr": ("import sys\nsys.exit('Error: the CDS file has no sequences.')\n",
                        "Error: the CDS file has no sequences."),
    "error_on_stdout": ("print('Reading the CDS...')\nprint('Error: the CDS file has no sequences.')\n"
                        "raise SystemExit(1)\n", "Error: the CDS file has no sequences."),
    "traceback": ("def main():\n    raise ValueError('a bad value in the CDS file')\nmain()\n",
                  "ValueError: a bad value in the CDS file"),
}


@pytest.mark.parametrize("case", sorted(FAILS))
def test_a_failed_step_says_why_on_the_terminal(tmp_path, rundir, case):
    body, reason = FAILS[case]
    root = checkout(tmp_path, synthetic_genome=body)
    p = printe(root, rundir, *BURNIN)
    assert p.returncode == 1
    assert "Error running synthetic_genome.py (exit 1):" in p.stderr, p.out
    assert reason in p.stderr, p.out
    assert p.stderr.rstrip().endswith("(full details: pipeline.error)"), p.stderr
    err = (rundir / "pipeline.error").read_text()
    assert "Error running synthetic_genome.py (exit 1)" in err, err
    if case != "error_on_stdout":
        assert reason in err
    assert not (rundir / ".printe.lock").exists()  # the folder is free for the next run


OUT_OF_MEMORY = {
    "killed": "import os, signal\nos.kill(os.getpid(), signal.SIGKILL)\n",
    "MemoryError": "raise MemoryError()\n",
    "numpy": "class _ArrayMemoryError(MemoryError):\n    pass\n"
             "raise _ArrayMemoryError('Unable to allocate 8.00 GiB for an array')\n",
    "openblas": "import sys\nsys.stderr.write('OpenBLAS : Memory allocation still failed after 10 "
                "retries, giving up.\\n')\nsys.exit(1)\n",
}


@pytest.mark.parametrize("case", sorted(OUT_OF_MEMORY))
def test_a_step_that_ran_out_of_memory_says_so(tmp_path, rundir, case):
    root = checkout(tmp_path, shared_ltr_inserter=OUT_OF_MEMORY[case])
    p = printe(root, rundir, *BURNIN)
    assert p.returncode == 1
    assert "Error running shared_ltr_inserter.py" in p.stderr and "ran out of memory" in p.stderr, p.out
    assert MEMORY in p.stderr and "docs/troubleshooting.md#how-much-memory-do-i-need" in p.stderr
    # a burn-in has nothing to continue from
    assert "run the same command again" in p.stderr and "--continue" not in p.stderr, p.stderr
    assert not BARE_KILLED.search(p.stderr), p.stderr
    assert "ran out of memory" in (rundir / "pipeline.error").read_text()


def test_a_step_out_of_memory_in_phase_2_says_to_continue(tmp_path, rundir):
    (rundir / "start.fa").write_text(FASTA)
    (rundir / "start.bed").write_text(BED)
    root = checkout(tmp_path, nest_inserter="raise MemoryError()\n")
    p = printe(root, rundir, *START)
    assert p.returncode == 1
    assert "Error running nest_inserter.py for generation 100 (exit 1)" in p.stderr, p.out
    assert MEMORY in p.stderr and "with --continue added" in p.stderr, p.stderr


def test_a_step_that_succeeds_shows_its_warnings_once(tmp_path, rundir):
    root = checkout(
        tmp_path,
        synthetic_genome="import sys\nprint('Warning: only 3 CDS in the file', file=sys.stderr)\n"
                         "print('warning: an internal note', file=sys.stderr)\n",
        shared_ltr_inserter="import sys\nprint('Warning: only 3 CDS in the file', file=sys.stderr)\n"
                            "print('Warning: the library has no LINEs', file=sys.stderr)\n")
    p = printe(root, rundir, *BURNIN)
    assert p.returncode == 0, p.out
    assert p.stderr.count("Warning: only 3 CDS in the file\n") == 1, p.stderr
    assert "Warning: the library has no LINEs\n" in p.stderr
    assert "internal note" not in p.out
    # pipeline.error keeps every line, as before
    assert (rundir / "pipeline.error").read_text().count("Warning: only 3 CDS in the file") == 2
    assert not (rundir / ".printe.lock").exists()


def test_a_flood_of_warnings_is_cut_short(tmp_path, rundir):
    body = "import sys\nfor i in range(40):\n    print(f'Warning: odd row {i}', file=sys.stderr)\n"
    root = checkout(tmp_path, synthetic_genome=body, shared_ltr_inserter="")
    p = printe(root, rundir, *BURNIN)
    assert p.returncode == 0, p.out
    shown = [ln for ln in p.stderr.splitlines() if ln.startswith("Warning: odd row")]
    assert len(shown) == 5, p.stderr
    assert "(35 more warnings in pipeline.error)" in p.stderr, p.stderr


def test_the_start_checks_warnings_reach_the_terminal(tmp_path, rundir):
    # a TE of a superfamily the ratios file (-r) lacks, which births can never copy
    (rundir / "start.fa").write_text(FASTA)
    (rundir / "start.bed").write_text(BED + "chr1\t200\t250\tx#DNA/Weird\tNA\t+\n")
    root = checkout(tmp_path, nest_inserter="raise SystemExit(3)\n")
    p = printe(root, rundir, *START)
    assert "te_classify check --bed start.bed --fasta start.fa --ratios tiny_ratios.tsv" in p.stdout
    shown = [ln for ln in p.stderr.splitlines() if ln.startswith("Warning:")]
    assert len(shown) == 1 and "DNA/Weird" in shown[0], p.stderr
    assert "DNA/Weird" in (rundir / "pipeline.error").read_text()
