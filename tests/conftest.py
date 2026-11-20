import os
import re
import shutil
import subprocess
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[1]
DATA = Path(__file__).resolve().parent / "data"
FIXTURES = ("tiny_TE.lib", "tiny_cds.fa", "tiny_ratios.tsv")


def _this_checkout_first():
    """Put this checkout's src/ first on PYTHONPATH for every subprocess a test starts.

    A relative entry, such as the PYTHONPATH=src that `make test` sets, would be read
    against each child's own working directory, so a child running in a tmp folder would
    import whichever printe is installed. Relative entries are made absolute against the
    directory pytest started in; empty ones (the child's own folder) are dropped.
    """
    entries = [str(REPO / "src")]
    for entry in os.environ.get("PYTHONPATH", "").split(os.pathsep):
        if entry and os.path.abspath(entry) not in entries:
            entries.append(os.path.abspath(entry))
    os.environ["PYTHONPATH"] = os.pathsep.join(entries)


_this_checkout_first()


def usable_cpus():
    """The CPUs this process may run on, which is what caps ltr_mutator's -threads: the
    affinity mask on Linux (which Slurm and taskset set), every CPU on macOS."""
    try:
        return len(os.sched_getaffinity(0))
    except AttributeError:
        return os.cpu_count() or 1


@pytest.fixture(scope="session")
def repo():
    return REPO


@pytest.fixture
def tiny_lib():
    return DATA / "tiny_TE.lib"


@pytest.fixture
def tiny_cds():
    return DATA / "tiny_cds.fa"


@pytest.fixture
def tiny_ratios():
    return DATA / "tiny_ratios.tsv"


# Stands in for Kmer2LTR: dates every LTR-RT it is given, in Kmer2LTR's table layout.
KMER2LTR_STUB = '''import sys
a = sys.argv[1:]
fasta, out = a[a.index("-i") + 1], a[a.index("-o") + 1]
names = [ln[1:].split()[0] for ln in open(fasta) if ln.startswith(">")]
cols = ["LTR_RT_name", "LTR_LEN", "ALN_LEN", "substitutions", "transitions",
        "transversions", "raw_d", "raw_T", "JC69_d", "JC69_T", "K2P_d", "K2P_T"]
with open(out, "w") as o:
    o.write("\\t".join(cols) + "\\n")
    for i, name in enumerate(names):
        d = 0.002 * (1 + i % 5)
        o.write("\\t".join([name, "300", "300", "1", "1", "0"] + [str(d), str(d * 1e6)] * 3) + "\\n")
'''

# Where PrinTE builds and fetches things. A developer's own setting must not steer the
# tests, so run_printe drops these unless a test passes its own env.
LOCATION_VARS = ("PRINTE_CACHE", "PRINTE_MUTATOR_DIR")


def run_printe(cwd, *args, timeout=1800, env=None):
    """Invoke PrinTE.sh in cwd. On failure, surface pipeline.error - that is where
    the actual traceback lands, and a bare exit code says nothing useful."""
    if env is None:
        env = {k: v for k, v in os.environ.items() if k not in LOCATION_VARS}
    proc = subprocess.run(
        ["bash", str(REPO / "PrinTE.sh"), *(str(a) for a in args)],
        cwd=str(cwd), capture_output=True, text=True, timeout=timeout, env=env,
    )
    if proc.returncode != 0:
        err = cwd / "pipeline.error"
        raise AssertionError(
            f"PrinTE.sh exited {proc.returncode}\n"
            f"--- stderr ---\n{proc.stderr[-2000:]}\n"
            f"--- pipeline.error ---\n"
            f"{err.read_text()[-2000:] if err.is_file() else '(not written)'}"
        )
    return proc


def _seed_dir(d):
    for name in FIXTURES:
        shutil.copy(DATA / name, d / name)
    return d


# What pipeline.error may hold after a run that succeeded: the start and resume banners,
# warnings, the mutator's note that it has fewer threads than requested, and the notices of
# a free-threaded Python that loads a module needing the GIL (with any indented lines that
# continue them). Anything else means something went wrong.
_ALLOWED_ERROR_LINES = (
    re.compile(r"^Pipeline started at "),
    re.compile(r"^=== Resumed at .* ===$"),
    re.compile(r"^[Ww]arning:"),
    re.compile(r"^Requested \d+ threads, but only \d+ available\. Using \d+\.$"),
)
_GIL_NOTICE = "RuntimeWarning: The global interpreter lock"


def unexpected_error_lines(text):
    """The lines of a successful run's pipeline.error that are none of the allowed kinds."""
    bad, in_notice = [], False
    for line in text.splitlines():
        if _GIL_NOTICE in line:
            in_notice = True
            continue
        if in_notice and line[:1].isspace():
            continue
        in_notice = False
        if not any(p.search(line) for p in _ALLOWED_ERROR_LINES):
            bad.append(line)
    return bad


def log_steps(log):
    """{generation: (step seed, the log text of that step)} from a pipeline.log."""
    parts = re.split(r"^----- Generation (\d+) using seed (\d+) -----$", log, flags=re.M)
    return {int(g): (int(s), body) for g, s, body in zip(parts[1::3], parts[2::3], parts[3::3])}


def commands(text):
    """The commands a stretch of pipeline.log ran, in order."""
    return [ln[len("Running: "):] for ln in text.splitlines() if ln.startswith("Running: ")]


@pytest.fixture
def rundir(tmp_path):
    return _seed_dir(tmp_path)


@pytest.fixture(scope="session")
def burnin_run(tmp_path_factory):
    """One burn-in shared across the read-only tests that inspect its output."""
    d = _seed_dir(tmp_path_factory.mktemp("burnin"))
    run_printe(
        d, "--burnin_only", "-sz", "60kb", "-cn", "1", "-P", "4", "-itp", "10",
        "-cl", "tiny_TE.lib", "-c", "tiny_cds.fa", "-r", "tiny_ratios.tsv",
        "-t", "2", "-s", "42",
    )
    return d
