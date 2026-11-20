"""PrinTE.sh checks its command line and its working folder before doing any work.

Every run here is refused, or prints help or the version, before the simulation
starts, so none of them takes more than a moment.
"""

import gzip
import os
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

from printe import _cli

REPO = Path(__file__).resolve().parents[2]
DATA = REPO / "tests" / "data"
FIXTURES = ("tiny_TE.lib", "tiny_cds.fa", "tiny_ratios.tsv")
TINY = ("-sz", "20kb", "-cn", "1", "-P", "4", "-itp", "10",
        "-cl", "tiny_TE.lib", "-c", "tiny_cds.fa", "-r", "tiny_ratios.tsv", "-t", "1", "-s", "7")
FINISHED_LOG = "Pipeline started at Mon\nCommand: PrinTE.sh -ge 100 -st 100\nPipeline completed at Mon\n"
FINISHED_ERR = "Pipeline started at Mon\n"


def printe(cwd, *args, env=None):
    e = {k: v for k, v in os.environ.items() if k not in ("PRINTE_CACHE", "PRINTE_MUTATOR_DIR")}
    e["PRINTE_MUTATOR"] = shutil.which("true")  # passes the mutator check; nothing here mutates
    e.update(env or {})
    proc = subprocess.run(["bash", str(REPO / "PrinTE.sh"), *map(str, args)], cwd=cwd,
                          capture_output=True, text=True, timeout=300, env=e)
    proc.out = proc.stdout + proc.stderr
    return proc


@pytest.fixture
def rundir(tmp_path):
    for name in FIXTURES:
        shutil.copy(DATA / name, tmp_path / name)
    return tmp_path


@pytest.fixture
def finished(rundir):
    """A folder holding a finished run's logs."""
    (rundir / "pipeline.log").write_text(FINISHED_LOG)
    (rundir / "pipeline.error").write_text(FINISHED_ERR)
    return rundir


def logs_untouched(d):
    return ((d / "pipeline.log").read_text() == FINISHED_LOG
            and (d / "pipeline.error").read_text() == FINISHED_ERR)


def no_work_done(d, planted=()):
    return not any((d / n).exists() for n in ("burnin.fasta", "backbone.fa", "lib.txt")
                   if n not in planted)


# --- logs survive a command that never starts ------------------------------------

def test_unknown_option_keeps_a_finished_runs_logs(finished):
    p = printe(finished, *TINY, "-ge", "100", "-st", "100", "--bogus")
    assert p.returncode != 0
    assert "Unknown option: --bogus" in p.out
    assert logs_untouched(finished)


def test_help_after_other_options_keeps_the_logs(finished):
    p = printe(finished, "-ge", "100", "-h")
    assert p.returncode == 0
    assert "--generation_end" in p.stdout
    assert logs_untouched(finished)


def test_invalid_options_keep_the_logs(finished):
    p = printe(finished, *TINY, "-ge", "250", "-st", "100")
    assert p.returncode != 0
    assert "multiple of" in p.out
    assert logs_untouched(finished)


@pytest.mark.parametrize("flag", ["-v", "--version"])
def test_version_anywhere_on_the_line(finished, flag):
    p = printe(finished, "-ge", "100", "-st", "100", flag)
    assert p.returncode == 0, p.out
    assert p.stdout.startswith("PrinTE "), p.stdout
    assert logs_untouched(finished)


# --- option values ---------------------------------------------------------------

@pytest.mark.parametrize("opt,value", [
    ("-ge", "3e5"), ("-ge", "300.0"), ("-ge", "0"), ("-ge", "abc"), ("-ge", "-100"),
    ("-ge", "000"), ("-st", "0"), ("-st", "1e2"), ("-st", "+50"),
])
def test_generations_must_be_positive_whole_numbers(rundir, opt, value):
    args = {"-ge": "100", "-st": "50"}
    args[opt] = value
    p = printe(rundir, *TINY, "-ge", args["-ge"], "-st", args["-st"])
    assert p.returncode != 0
    name = "--generation_end" if opt == "-ge" else "--step"
    assert name in p.out and "positive whole number" in p.out, p.out
    assert no_work_done(rundir)


def test_generation_end_must_be_a_multiple_of_step(rundir):
    p = printe(rundir, *TINY, "-ge", "250", "-st", "100")
    assert p.returncode != 0
    assert "multiple of" in p.out and "250" in p.out and "100" in p.out, p.out
    assert no_work_done(rundir)


def test_leading_zeros_are_read_as_decimal(rundir):
    # read as octal, 010 would be 8, which divides 24
    p = printe(rundir, *TINY, "-ge", "24", "-st", "010")
    assert p.returncode != 0
    assert "multiple of" in p.out and "-st 10)" in p.out, p.out
    assert no_work_done(rundir)


@pytest.mark.parametrize("value", ["abc", "-3", "4.5", "1e3", "0x10"])
def test_seed_must_be_a_non_negative_whole_number(rundir, value):
    args = [a for a in TINY if a not in ("-s", "7")]
    p = printe(rundir, *args, "-s", value, "-ge", "100", "-st", "100")
    assert p.returncode != 0
    assert "--seed" in p.out, p.out
    assert no_work_done(rundir)


@pytest.mark.parametrize("value", ["5e-6", "a,b", "1e-6,2e-6,3e-6", ",1e-6", "1e-6,"])
def test_fix_needs_an_insertion_and_a_deletion_rate(rundir, value):
    p = printe(rundir, *TINY, "-ge", "100", "-st", "100", "-F", value)
    assert p.returncode != 0
    assert "--fix" in p.out, p.out
    assert no_work_done(rundir)


@pytest.mark.parametrize("opt,value", [
    ("-mxgs", "Mb"), ("-mxgs", "1.5X"), ("-mxgs", "0"), ("-mngs", "-5M"), ("-mngs", "1e9"),
    ("-mxgs", "1,000"), ("-mngs", "G"),
])
def test_bad_size_bounds_fail_before_any_work(rundir, opt, value):
    p = printe(rundir, *TINY, "-ge", "100", "-st", "100", opt, value)
    assert p.returncode != 0
    name = "--max_size" if opt == "-mxgs" else "--min_size"
    assert name in p.out, p.out
    assert no_work_done(rundir)


def test_min_size_above_max_size_fails_before_any_work(rundir):
    p = printe(rundir, *TINY, "-ge", "100", "-st", "100", "-mxgs", "1G", "-mngs", "1.5G")
    assert p.returncode != 0
    assert "--min_size" in p.out and "1500000000" in p.out, p.out
    assert no_work_done(rundir)


@pytest.mark.parametrize("extra", [["-f", "g.fa", "-b", "g.bed"], ["--continue"]])
def test_burnin_only_refuses_options_that_skip_the_burnin(rundir, extra):
    (rundir / "g.fa").write_text(">c\nACGT\n")
    (rundir / "g.bed").write_text("c\t0\t2\tgene1\tNA\t+\n")
    p = printe(rundir, *TINY, "--burnin_only", *extra)
    assert p.returncode != 0
    assert "--burnin_only" in p.out, p.out
    assert no_work_done(rundir)


def test_help_names_the_installed_command():
    p = printe(REPO, "-h")
    assert p.returncode == 0
    assert "printe [options]" in p.stdout
    assert "PrinTE.sh" not in p.stdout
    assert "data/TAIR10.cds.fa.gz" in p.stdout


def with_value(args, opt, value):
    """args with opt set to value, replacing the value it already has."""
    args = list(args)
    if opt in args:
        args[args.index(opt) + 1] = value
    else:
        args += [opt, value]
    return args


@pytest.mark.parametrize("opt,name", [("-b", "g.bed"), ("-r", "my_ratios.tsv"), ("-mb", "bins.tsv")])
def test_only_fasta_inputs_may_be_named_without_their_gz(rundir, opt, name):
    # PrinTE decompresses FASTA inputs only, so a BED or a table must exist as named
    (rundir / "g.fa").write_text(">c\nACGT\n")
    with gzip.open(rundir / f"{name}.gz", "wt") as f:
        f.write("c\t0\t2\tgene1\tNA\t+\n")
    args = with_value(TINY, opt, name)
    if opt == "-b":
        args = with_value(args, "-f", "g.fa")
    p = printe(rundir, *args, "-ge", "100", "-st", "100")
    assert p.returncode != 0
    assert f"{name}: no such file" in p.out, p.out
    assert no_work_done(rundir)


def test_a_fasta_input_may_be_named_without_its_gz(rundir):
    with gzip.open(rundir / "cds.fa.gz", "wb") as f:
        f.write((DATA / "tiny_cds.fa").read_bytes())
    p = printe(rundir, *with_value(TINY, "-c", "cds.fa"), "--burnin_only")
    assert p.returncode == 0, p.out
    assert (rundir / "burnin.fasta").is_file()


def test_missing_input_is_named_before_any_work(rundir):
    p = printe(rundir, *[a if a != "tiny_TE.lib" else "missing.lib" for a in TINY],
               "-ge", "100", "-st", "100")
    assert p.returncode != 0
    assert "missing.lib" in p.out, p.out
    assert no_work_done(rundir)


# --- --continue checks the folder it resumes ---------------------------------------

def _generation(d, gen, exts=("fasta", "bed", "lib")):
    for ext in exts:
        shutil.copy(DATA / ("tiny_TE.lib" if ext != "bed" else "tiny_ratios.tsv"),
                    d / f"gen{gen}_final.{ext}")


def test_continue_refuses_a_half_written_generation(finished):
    _generation(finished, 100)
    _generation(finished, 200, exts=("fasta",))
    p = printe(finished, *TINY, "-ge", "300", "-st", "100", "--continue")
    assert p.returncode != 0
    assert "gen200_final.bed" in p.out and "gen200_final.lib" in p.out, p.out
    assert not (finished / "gen300_final.fasta").exists()
    assert logs_untouched(finished)


def test_continue_refuses_a_step_that_misses_the_last_generation(finished):
    _generation(finished, 300)
    p = printe(finished, *TINY, "-ge", "600", "-st", "200", "--continue")
    assert p.returncode != 0
    assert "300" in p.out and "--step" in p.out, p.out
    assert logs_untouched(finished)


# --- inputs that PrinTE itself writes or deletes in the run folder -----------------

@pytest.mark.parametrize("args,planted", [
    (["-cl", "lib.fa"], "lib.fa"),                                   # removed after step 1
    (["-i", "lib.fa"], "lib.fa"),                                    # truncated by step (B)
    (["-i", "lib_clean.fa"], "lib_clean.fa"),                        # rewritten by step (C)
    (["-cl", "gen100_final.lib"], "gen100_final.lib"),               # rewritten at gen 100
    (["-cl", "tiny_TE.lib", "-f", "backbone.fa", "-b", "g.bed"], "backbone.fa"),
], ids=["cl-lib.fa", "i-lib.fa", "i-lib_clean.fa", "cl-gen100-lib", "f-backbone"])
def test_inputs_printe_overwrites_are_refused(rundir, args, planted):
    shutil.copy(DATA / "tiny_TE.lib", rundir / planted)
    (rundir / "g.bed").write_text("c\t0\t2\tgene1\tNA\t+\n")
    before = (rundir / planted).read_bytes()
    rest = [a for a in TINY if a not in ("-cl", "tiny_TE.lib")]
    p = printe(rundir, *rest, *args, "-ge", "100", "-st", "100")
    assert p.returncode != 0
    assert planted in p.out and "writes or deletes" in p.out, p.out
    assert (rundir / planted).read_bytes() == before
    assert no_work_done(rundir, planted=(planted,))


def test_input_reached_through_a_symlink_printe_writes_is_refused(rundir, tmp_path_factory):
    shared = tmp_path_factory.mktemp("shared") / "TE.lib"
    shutil.copy(DATA / "tiny_TE.lib", shared)
    (rundir / "lib.fa").symlink_to(shared)
    rest = [a for a in TINY if a not in ("-cl", "tiny_TE.lib")]
    p = printe(rundir, *rest, "-i", str(shared), "-ge", "100", "-st", "100")
    assert p.returncode != 0
    assert "lib.fa" in p.out and "writes or deletes" in p.out, p.out
    assert shared.read_bytes() == (DATA / "tiny_TE.lib").read_bytes()


@pytest.mark.parametrize("name", ["lib_clean.fa", "lib.fa"])
def test_clean_library_a_burnin_only_run_never_touches_is_allowed(rundir, name):
    # lib_clean.fa is the documented reuse; Nextflow stages a library under its own name
    shutil.copy(DATA / "tiny_TE.lib", rundir / name)
    rest = [a for a in TINY if a not in ("-cl", "tiny_TE.lib")]
    p = printe(rundir, *rest, "-cl", name, "--burnin_only")
    assert p.returncode == 0, p.out
    assert (rundir / "burnin.fasta").is_file()
    assert (rundir / name).read_bytes() == (DATA / "tiny_TE.lib").read_bytes()


# --- the installed `printe` launcher ------------------------------------------------

@pytest.fixture
def exec_call(monkeypatch):
    seen = {}

    def fake_execv(path, argv):
        seen["path"], seen["argv"], seen["PATH"] = path, argv, os.environ["PATH"]
        raise SystemExit(0)

    monkeypatch.setattr(os, "execv", fake_execv)
    monkeypatch.setattr(sys, "argv", ["printe", "-ge", "100", "-st", "100"])
    return seen


def test_launcher_puts_its_own_python_first_on_path(exec_call, monkeypatch):
    monkeypatch.setenv("PATH", "/usr/bin:/bin")
    with pytest.raises(SystemExit):
        _cli.main()
    assert exec_call["PATH"].split(os.pathsep)[0] == os.path.dirname(sys.executable)
    assert exec_call["argv"][1:] == [str(_cli._pipeline()), "-ge", "100", "-st", "100"]


def test_launcher_runs_the_bash_found_on_path(exec_call, monkeypatch):
    monkeypatch.setattr(shutil, "which", lambda name, *a, **k: "/opt/tools/bin/bash")
    with pytest.raises(SystemExit):
        _cli.main()
    assert exec_call["path"] == "/opt/tools/bin/bash"


def test_launcher_falls_back_to_bin_bash(exec_call, monkeypatch):
    monkeypatch.setattr(shutil, "which", lambda name, *a, **k: None)
    with pytest.raises(SystemExit):
        _cli.main()
    assert exec_call["path"] == "/bin/bash"


# --- the script itself ---------------------------------------------------------------

def test_script_calls_the_env_python_only():
    # python3 can be a different interpreter from the `python` holding the package.
    src = (REPO / "PrinTE.sh").read_text()
    assert "python3" not in src
    # the size bounds are compared in bases, so the names say so
    assert "max_bytes" not in src and "min_bytes" not in src


# --- the test harness ------------------------------------------------------------------

def test_subprocesses_import_this_checkout(tmp_path):
    # with PYTHONPATH=src (as `make test` sets it) a child running in another folder would
    # otherwise import whichever printe is installed
    out = subprocess.run([sys.executable, "-c", "import printe; print(printe.__file__)"],
                         cwd=tmp_path, capture_output=True, text=True, check=True).stdout
    assert Path(out.strip()).resolve().is_relative_to((REPO / "src").resolve()), out
