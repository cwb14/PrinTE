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


def stopped_run(d):
    """d as a run stopped after generation 100 leaves it, and a snapshot of every file."""
    (d / "printe_state.tsv").write_text(
        "# PrinTE run state, read by --continue\nformat\t1\nversion\t1.0.4\nmaster_seed\t7\n"
        "step\t100\nbirth_N0\t12\nstart_fasta\tburnin.fasta\nstart_bed\tburnin.bed\n"
        "last_gen\t100\noption\t--clean_lib\ttiny_TE.lib\n")
    for name in ("burnin.fasta", "burnin.bed", "gen100_final.fasta", "gen100_final.bed",
                 "gen100_final.lib", "gen100_cutpaste_debt.tsv", "gen100_mut.txt"):
        (d / name).write_text(f"{name} as the run left it\n")
    return {p.name: p.read_bytes() for p in d.iterdir()}


@pytest.mark.parametrize("opt,nxt", [("-t", "--continue"), ("-sz", "-cn"), ("-cl", "-r"),
                                     ("-F", "--continue"), ("-md", "--postproc"), ("-s", "-x")])
def test_an_option_never_takes_the_next_option_as_its_value(finished, opt, nxt):
    # -t --continue once read "--continue" as the thread count, ran as a fresh run and
    # deleted the state of the run in the folder.
    before = stopped_run(finished)
    p = printe(finished, "-ge", "300", "-st", "100", "-s", "7", opt, nxt)
    assert p.returncode != 0
    assert p.out == f"Error: {opt} needs a value, not the option '{nxt}'.\n", p.out
    assert {q.name: q.read_bytes() for q in finished.iterdir()} == before


@pytest.mark.parametrize("args,message", [
    (("-sz",), "Error: -sz needs a value.\n"),
    (("-r", ""), "Error: -r needs a value.\n"),
    (("-i", "-weird.fa"), "Error: -i needs a value, not '-weird.fa', which reads as an option; "
                          "give a file whose name starts with a dash as ./-weird.fa.\n"),
], ids=["last_word", "empty", "dash_file"])
def test_a_missing_value_stops_before_anything_is_touched(finished, args, message):
    p = printe(finished, *TINY, "-ge", "100", "-st", "100", *args)
    assert p.returncode != 0 and p.out == message, p.out
    assert logs_untouched(finished)


@pytest.mark.parametrize("opt,value,name,what", [
    ("-t", "0", "--threads", "a whole number above 0"),
    ("-t", "2.5", "--threads", "a whole number above 0"),
    ("-cn", "two", "--chr_number", "a whole number above 0"),
    ("-pgs", "1.5", "--pergen_select", "a whole number above 0"),
    ("-cb", "-1", "--chromatin_buffer", "a whole number, 0 or more"),
    ("-m", "0", "--mutation_rate", "a number above 0"),
    ("-ir", "abc", "--insert_rate", "a number, 0 or more"),
    ("-dr", "-1e-3", "--delete_rate", "a number, 0 or more"),
    ("-TsTv", "1e", "--TsTv", "a number, 0 or more"),
    ("-k", "x", "--k", "a number"),
    ("-sr", "150", "--solo_rate", "a number from 0 to 100"),
    ("-P", "101", "--cds_percent", "a number from 0 to 100"),
    ("-md", "k2p", "--model", "raw, K2P or JC69"),
    ("-sz", "100M", "--size", "a genome size such as 500kb"),
    ("-sz", "0Mb", "--size", "a genome size such as 500kb"),
])
def test_every_value_is_checked_before_the_logs(finished, opt, value, name, what):
    # a bad -md or -pgs once skipped LTR-RT dating with exit 0; a bad -sz failed after the
    # TE library was processed
    p = printe(finished, *with_value(TINY, opt, value), "-ge", "100", "-st", "100")
    assert p.returncode != 0
    assert p.out.startswith(f"Error: {name} (") and what in p.out and p.out.count("\n") == 1, p.out
    assert logs_untouched(finished)


@pytest.mark.parametrize("paper,name", [
    ("-TiTv", "--TsTv"), ("--TiTv", "--TsTv"), ("--tk", "--TE_mut_k"),
    ("--tmx", "--TE_mut_Mmax"), ("--mxgs", "--max_size"), ("--mngs", "--min_size"),
    ("--st", "--step"),
])
def test_an_option_spelled_as_in_the_paper_is_accepted(finished, paper, name):
    # the paper writes -TiTv 10, --tk, --tmx, --mxgs, --mngs and --st; a bad value shows that
    # each spelling reached its option instead of stopping as an unknown one
    p = printe(finished, *TINY, "-ge", "100", "-st", "100", paper, "x")
    assert p.returncode != 0
    assert p.out.startswith(f"Error: {name} ("), p.out
    assert logs_untouched(finished)


def test_good_values_in_every_notation_pass_the_checks(rundir):
    # 1.3E-8 (as Groovy writes it), a negative length bias and a thread count with a
    # leading zero all pass; the run then stops at the missing library, before any work.
    args = with_value(with_value(with_value(TINY, "-t", "02"), "-cl", "missing.lib"), "-k", "-2")
    p = printe(rundir, *args, "-m", "1.3E-8", "-TsTv", "2", "-sr", "100", "-md", "JC69",
               "-ge", "100", "-st", "100")
    assert p.returncode != 0
    assert "missing.lib" in p.out and "must be" not in p.out, p.out
    assert no_work_done(rundir)


def test_every_option_value_goes_through_take():
    # A value option assigned "$2" directly would take the next option as its value.
    src = (REPO / "PrinTE.sh").read_text()
    loop = src.split('while [[ $# -gt 0 ]]; do\n  key="$1"', 1)[1].split("\ndone\n", 1)[0]
    assert '"$2"' not in loop
    assert loop.count('take ') >= 40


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


# ---- messages a first-time user meets: each says what to do next ----

def test_continue_in_a_folder_without_a_run_says_so(tmp_path):
    p = printe(tmp_path, "-ge", "400", "-st", "100", "-F", "1e-9,1e-9", "--continue")
    assert p.returncode == 1
    assert "there is no PrinTE run in this folder" in p.stderr
    assert "folder of the run you want to extend" in p.stderr
    assert list(tmp_path.iterdir()) == []


def test_missing_generations_name_the_fix_without_the_whole_help(rundir):
    p = printe(rundir, *TINY)
    assert p.returncode == 1
    assert "give -ge" in p.stderr and "--burnin_only" in p.stderr
    assert len(p.out.splitlines()) <= 2, p.out          # no help text scrolling the error away
    assert no_work_done(rundir)


def test_a_size_with_a_space_is_refused_before_any_work(rundir):
    args = with_value(TINY, "-sz", "20 kb")
    p = printe(rundir, "--burnin_only", *args)
    assert p.returncode == 1
    assert "no spaces inside the value" in p.stderr
    assert no_work_done(rundir)
