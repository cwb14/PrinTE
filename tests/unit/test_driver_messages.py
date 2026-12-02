"""The mistakes a careful first-time user makes get one plain message on the terminal that
says what went wrong and what to do, before any log or file of the folder is touched: an
unwritable folder, a folder another run is using, options that contradict each other or
would be ignored, a burn-in that cannot be built, rates in the wrong units, and command
lines written as other tools take them. None of these runs does any work."""

import os
import shutil
import signal
import socket
import subprocess
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[2]
DATA = REPO / "tests" / "data"
FIXTURES = ("tiny_TE.lib", "tiny_cds.fa", "tiny_ratios.tsv")
LIB = ("-cl", "tiny_TE.lib", "-r", "tiny_ratios.tsv", "-t", "1", "-s", "7")
BURNIN = ("-sz", "20kb", "-cn", "1", "-P", "4", "-itp", "10", "-c", "tiny_cds.fa")
EARLIER_LOG = "Pipeline started at Mon\nPipeline completed at Mon\n"
EARLIER_ERR = "Pipeline started at Mon\n"
LOCK = ".printe.lock"


def printe(cwd, *args):
    e = {k: v for k, v in os.environ.items() if k not in ("PRINTE_CACHE", "PRINTE_MUTATOR_DIR")}
    e["PRINTE_MUTATOR"] = shutil.which("true")  # passes the mutator check; nothing here mutates
    p = subprocess.run(["bash", str(REPO / "PrinTE.sh"), *map(str, args)], cwd=cwd,
                       capture_output=True, text=True, timeout=300, env=e)
    p.out = p.stdout + p.stderr
    return p


@pytest.fixture
def rundir(tmp_path):
    for name in FIXTURES:
        shutil.copy(DATA / name, tmp_path / name)
    return tmp_path


@pytest.fixture
def earlier(rundir):
    """A folder holding the logs of an earlier run."""
    (rundir / "pipeline.log").write_text(EARLIER_LOG)
    (rundir / "pipeline.error").write_text(EARLIER_ERR)
    return rundir


def untouched(d):
    return ((d / "pipeline.log").read_text() == EARLIER_LOG
            and (d / "pipeline.error").read_text() == EARLIER_ERR
            and not (d / LOCK).exists() and not list(d.glob("printe_tmp.*")))


def one_line(p):
    return p.returncode == 1 and p.stdout == "" and p.stderr.count("\n") == 1


# --- the folder ----------------------------------------------------------------------------

@pytest.mark.skipif(hasattr(os, "geteuid") and os.geteuid() == 0, reason="root writes anywhere")
def test_an_unwritable_folder_is_named_before_anything_is_written(rundir):
    rundir.chmod(0o555)
    try:
        p = printe(rundir, *BURNIN, *LIB, "--burnin_only")
    finally:
        rundir.chmod(0o755)
    assert one_line(p), p.out
    assert f"cannot write in {rundir}" in p.stderr, p.stderr
    assert "PrinTE writes into the folder you run it from" in p.stderr
    assert "Permission denied" not in p.out


@pytest.mark.skipif(hasattr(os, "geteuid") and os.geteuid() == 0, reason="root writes anywhere")
def test_a_log_that_cannot_be_written_is_named(earlier):
    (earlier / "pipeline.log").chmod(0o444)
    p = printe(earlier, *BURNIN, *LIB, "--burnin_only")
    assert one_line(p) and "cannot write pipeline.log in" in p.stderr, p.out
    assert untouched(earlier)


def lock(d, pid, host):
    (d / LOCK).mkdir()
    (d / LOCK / "owner").write_text(f"{pid} {host}\n")


def test_a_folder_another_run_is_using_is_refused(earlier):
    sleeper = subprocess.Popen(["sleep", "60"])
    try:
        lock(earlier, sleeper.pid, socket.gethostname())
        p = printe(earlier, *BURNIN, *LIB, "--burnin_only")
    finally:
        sleeper.kill()
        sleeper.wait()
    assert one_line(p), p.out
    assert (f"another PrinTE run (PID {sleeper.pid}, host {socket.gethostname()}) is using this "
            "folder; wait for it or use another folder") in p.stderr, p.stderr
    # the lock is that run's: it stays, and so do the logs
    assert (earlier / LOCK / "owner").is_file()
    shutil.rmtree(earlier / LOCK)
    assert untouched(earlier)


def test_a_lock_left_by_a_run_on_another_computer_says_how_to_clear_it(earlier):
    lock(earlier, 12345, "some-other-node")
    p = printe(earlier, *BURNIN, *LIB, "--burnin_only")
    assert p.returncode == 1 and "(PID 12345, host some-other-node)" in p.stderr, p.out
    assert f"delete {LOCK}" in p.stderr, p.stderr
    assert (earlier / LOCK).is_dir()


def test_a_lock_whose_run_is_gone_is_taken_over_and_removed(rundir):
    gone = subprocess.Popen(["true"])
    gone.wait()
    lock(rundir, gone.pid, socket.gethostname())
    p = printe(rundir, *BURNIN, *LIB, "-ge", "100", "-st", "100", "-cl", "missing.lib")
    assert p.returncode == 1 and "missing.lib: no such file" in p.stderr, p.out
    assert "another PrinTE run" not in p.out
    assert not (rundir / LOCK).exists()


def _printe_with_squeue(cwd, tmp_path, squeue_says, *args):
    """printe with a stand-in squeue that answers every query with SQUEUE_SAYS."""
    fake = tmp_path / "fake_slurm"
    fake.mkdir()
    (fake / "squeue").write_text(f"#!/bin/sh\necho '{squeue_says}'\n")
    (fake / "squeue").chmod(0o755)
    e = {k: v for k, v in os.environ.items()
         if k not in ("PRINTE_CACHE", "PRINTE_MUTATOR_DIR", "SLURM_JOB_ID")}
    e["PRINTE_MUTATOR"] = shutil.which("true")
    e["PATH"] = f"{fake}:{e['PATH']}"
    p = subprocess.run(["bash", str(REPO / "PrinTE.sh"), *map(str, args)], cwd=cwd,
                       capture_output=True, text=True, timeout=300, env=e)
    p.out = p.stdout + p.stderr
    return p


def test_a_lock_from_a_slurm_job_that_is_gone_is_taken_over(rundir, tmp_path):
    # A job killed outright on another node leaves its lock; its resubmission must not stall.
    (rundir / LOCK).mkdir()
    (rundir / LOCK / "owner").write_text("12345 some-other-node 999999\n")
    p = _printe_with_squeue(rundir, tmp_path, "slurm_load_jobs error: Invalid job id specified",
                            *BURNIN, *LIB, "-ge", "100", "-st", "100", "-cl", "missing.lib")
    assert p.returncode == 1 and "missing.lib: no such file" in p.stderr, p.out
    assert "another PrinTE run" not in p.out
    assert not (rundir / LOCK).exists()


def test_a_lock_from_a_slurm_job_still_running_is_respected(rundir, tmp_path):
    (rundir / LOCK).mkdir()
    (rundir / LOCK / "owner").write_text("12345 some-other-node 999999\n")
    p = _printe_with_squeue(rundir, tmp_path, "999999", *BURNIN, *LIB, "--burnin_only")
    assert p.returncode == 1 and "(PID 12345, host some-other-node)" in p.stderr, p.out
    assert (rundir / LOCK).is_dir()


def test_an_interrupted_run_leaves_no_lock(rundir):
    # stopped while it checks the starting genome, before its logs are written
    (rundir / "g.fa").write_text(">c\n" + "ACGT" * 2_000_000 + "\n")
    (rundir / "g.bed").write_text("c\t0\t100\tgene1\tNA\t+\n")
    e = {k: v for k, v in os.environ.items() if k not in ("PRINTE_CACHE", "PRINTE_MUTATOR_DIR")}
    proc = subprocess.Popen(["bash", str(REPO / "PrinTE.sh"), "-f", "g.fa", "-b", "g.bed", *LIB,
                             "-F", "1e-9,1e-9", "-ge", "100", "-st", "100"], cwd=rundir, env=e,
                            stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    for _ in range(100):
        if (rundir / LOCK / "owner").is_file():
            break
        subprocess.run(["sleep", "0.05"])
    proc.send_signal(signal.SIGTERM)
    proc.wait(timeout=60)
    assert not (rundir / LOCK).exists()


# --- the starting genome, checked before the logs ----------------------------------------------

FASTA = ">chr1\n" + "ACGT" * 75 + "\n"
BED = "chr1\t10\t40\tgene1\tNA\t+\nchr1\t60\t160\tCopia1#LTR/Copia~LTRlen:20\tACGTA\t+\n"
START = ("-F", "1e-9,1e-9", "-ge", "100", "-st", "100")


def test_a_start_bed_that_fails_its_check_keeps_an_earlier_runs_logs(earlier):
    (earlier / "g.fa").write_text(FASTA)
    (earlier / "g.bed").write_text(BED + "chrX\t0\t10\tgene2\tNA\t+\n")
    p = printe(earlier, "-f", "g.fa", "-b", "g.bed", *LIB, *START)
    assert p.returncode == 1
    assert "Error: g.bed:3: chromosome 'chrX' is not in g.fa" in p.stderr, p.out
    assert untouched(earlier)


@pytest.mark.parametrize("given,message", [
    (("-f", "g.bed", "-b", "g.fa"), "did you swap --fasta and --bed?"),
    (("-f", "g.fa", "-b", "g.fa"), "--bed g.fa is a FASTA file"),
    (("-f", "g.bed", "-b", "g.bed"), "--fasta g.bed is not a FASTA file"),
], ids=["swapped", "fasta_as_bed", "bed_as_fasta"])
def test_a_fasta_and_a_bed_given_the_wrong_way_round_are_named(earlier, given, message):
    (earlier / "g.fa").write_text("\n" + FASTA)  # the first line that is not empty counts
    (earlier / "g.bed").write_text(BED)
    p = printe(earlier, *given, *LIB, *START)
    assert one_line(p) and message in p.stderr, p.out
    assert untouched(earlier)


def test_a_gzipped_start_is_read_for_the_swap_check(earlier):
    import gzip
    with gzip.open(earlier / "g.bed.gz", "wt") as f:
        f.write(BED)
    with gzip.open(earlier / "g.fa.gz", "wt") as f:
        f.write(FASTA)
    p = printe(earlier, "-f", "g.bed.gz", "-b", "g.fa.gz", *LIB, *START)
    assert one_line(p) and "did you swap --fasta and --bed?" in p.stderr, p.out


# --- options that contradict each other or would be ignored ----------------------------------

def test_fasta_without_bed_is_one_line(earlier):
    (earlier / "g.fa").write_text(FASTA)
    p = printe(earlier, "-f", "g.fa", *LIB, *START)
    assert one_line(p), p.out
    assert p.stderr.rstrip().endswith("(printe -h lists every option)"), p.stderr
    assert untouched(earlier)


@pytest.mark.parametrize("opts", [("-sz", "1Mb"), ("-cn", "2"), ("-P", "5"), ("-itp", "10"),
                                  ("-ftp", "5"), ("-N", "10"), ("-mb", "bins.tsv")])
def test_burnin_options_with_a_starting_genome_are_refused(earlier, opts):
    (earlier / "g.fa").write_text(FASTA)
    (earlier / "g.bed").write_text(BED)
    p = printe(earlier, "-f", "g.fa", "-b", "g.bed", *opts, *LIB, *START)
    assert one_line(p), p.out
    assert opts[0] in p.stderr and "--fasta/--bed" in p.stderr, p.stderr
    assert untouched(earlier)


@pytest.mark.parametrize("rate", ["-ir", "-dr", "-br"])
def test_fixed_and_variable_rates_together_are_refused(earlier, rate):
    p = printe(earlier, *BURNIN, *LIB, "-F", "1e-9,1e-9", rate, "1e-8", "-ge", "100", "-st", "100")
    assert one_line(p), p.out
    assert "-F" in p.stderr and rate in p.stderr and "not both" in p.stderr, p.stderr
    assert untouched(earlier)


# --- the burn-in's composition ---------------------------------------------------------------

@pytest.mark.parametrize("opts,named", [
    (("-P", "60", "-itp", "60"), "-P 60 + -itp 60 + -ftp 0 (the default) = 120%"),
    (("-itp", "50", "-ftp", "60"), "-itp 50 + -ftp 60 = 110%"),
    (("-P", "85"), "-P 85 + -itp 20 (the default) + -ftp 0 (the default) = 105%"),
    (("-P", "40", "-itp", "40", "-ftp", "20"), "-P 40 + -itp 40 + -ftp 20 = 100%"),
], ids=["P_itp", "itp_ftp", "P_and_default_itp", "exactly_100"])
def test_a_burnin_of_more_than_the_whole_genome_is_refused(earlier, opts, named):
    rest = ("-sz", "20kb", "-cn", "1", "-c", "tiny_cds.fa")
    p = printe(earlier, *rest, *opts, *LIB, "--burnin_only")
    assert one_line(p), p.out
    assert named in p.stderr, p.stderr
    assert untouched(earlier)


@pytest.mark.parametrize("opts", [("-P", "4", "-itp", "10"), ("-N", "100", "-itp", "99"),
                                  ("-P", "40", "-itn", "10", "-ftp", "59")])
def test_a_burnin_that_fits_passes_the_composition_check(rundir, opts):
    p = printe(rundir, "-sz", "20kb", "-cn", "1", "-c", "missing_cds.fa", *opts, *LIB,
               "--burnin_only")
    assert p.returncode == 1 and "missing_cds.fa: no such file" in p.stderr, p.out


# --- rates in the wrong units ------------------------------------------------------------------

@pytest.mark.parametrize("rates,named", [
    (("-F", "1e-3,0"), "-F 1e-3"),
    (("-F", "2e-4,1e-4"), "-F 2e-4"),
    (("-ir", "2"), "-ir 2"),
    (("-br", "1.5"), "-br 1.5"),
])
def test_a_rate_no_run_can_get_through_is_refused(earlier, rates, named):
    p = printe(earlier, *BURNIN, *LIB, *rates, "-ge", "100", "-st", "100")
    assert one_line(p), p.out
    assert named in p.stderr and "per generation" in p.stderr, p.stderr
    if rates[0] == "-F":
        assert "-F is per bp per generation; typical values are 1e-12 to 1e-9" in p.stderr
    assert untouched(earlier)


# Every documented recipe and every test's rates pass: the README check, the -h examples, the
# simulator and grid-search guides, the tutorial's FULL=1 search (rates up to 1e-9 with
# snapshots of 445,000 generations), and the fastest rates of the end-to-end tests.
@pytest.mark.parametrize("rates,st", [
    (("-F", "1e-9,1e-9"), "10000"),
    (("-F", "3e-11,5e-11"), "100000"),
    (("-F", "7e-11,1e-11"), "100000"),
    (("-F", "1e-9,1e-9"), "54000"),
    (("-F", "1e-9,1e-17"), "445000"),
    (("-F", "1e-9,1e-9"), "500000"),
    (("-F", "1e-5,5e-6"), "100"),
    (("-F", "5e-6,1e-6"), "300"),
    (("-F", "0,1e-3"), "100"),
    (("-ir", "1e-6", "-dr", "4e-6"), "10000"),
    (("-ir", "1.1e-6", "-dr", "4e-6", "-br", "1e-7"), "10000"),
    (("-ir", "3e-2", "-dr", "6e-3", "-br", "2e-3"), "100"),
    (("-ir", "1e-3", "-dr", "1e-3", "-br", "5e-2"), "100"),
    (("-dr", "1"), "100"),
], ids=lambda v: "_".join(v) if isinstance(v, tuple) else v)
def test_documented_rates_pass_the_rate_check(rundir, rates, st):
    p = printe(rundir, *BURNIN, *LIB, *rates, "-ge", st, "-st", st, "-cl", "missing.lib")
    assert p.returncode == 1 and "missing.lib: no such file" in p.stderr, p.out
    assert "per generation" not in p.out, p.out


# --- command lines written as other tools take them ---------------------------------------------

@pytest.mark.parametrize("args,message", [
    (("-F", "1e-9", "1e-9"), "-F takes one value, the insertion and deletion rates joined by a "
                             "comma: -F 1e-9,1e-9"),
    (("-F", "1e-9,", "1e-9"), "-F 1e-9,1e-9"),
    (("--generation_end=1000",), "--generation_end 1000, with a space"),
    (("-st=100",), "-st 100, with a space"),
    (("-o", "run1"), "PrinTE writes into the folder it runs from"),
    (("--outdir", "run1"), "PrinTE writes into the folder it runs from"),
    (("genome.fa",), "give the genome with -f and its annotation with -b"),
    (("-t", "4", "8"), "'8' follows -t 4"),
    (("--bogus",), "Unknown option: --bogus (printe -h lists every option)"),
], ids=["F_space", "F_comma_space", "equals", "equals_short", "o", "outdir", "bare_file",
        "two_values", "unknown"])
def test_a_command_line_written_for_another_tool_says_how_to_write_it(earlier, args, message):
    p = printe(earlier, "-ge", "100", "-st", "100", *args)
    assert one_line(p), p.out
    assert message in p.stderr, p.stderr
    assert untouched(earlier)


def test_mkdir_and_cd_are_named_for_an_output_folder(earlier):
    p = printe(earlier, "-o", "run1", "-ge", "100", "-st", "100")
    assert "mkdir run1 && cd run1" in p.stderr, p.stderr


def test_continue_alone_shows_the_command_to_type(earlier):
    (earlier / "burnin.fasta").write_text(">c\nACGT\n")  # a run's folder, without its state
    p = printe(earlier, "--continue")
    assert one_line(p), p.out
    assert "printe -ge <new last generation> -st <the run's step> --continue" in p.stderr
    assert untouched(earlier)


def test_continue_alone_in_a_run_folder_fills_in_the_runs_step(earlier):
    (earlier / "printe_state.tsv").write_text(
        "# PrinTE run state, read by --continue\nformat\t1\nversion\t1.0.4\nmaster_seed\t7\n"
        "step\t100\nbirth_N0\t12\nstart_fasta\tburnin.fasta\nstart_bed\tburnin.bed\n"
        "last_gen\t300\n")
    p = printe(earlier, "--continue")
    assert one_line(p), p.out
    assert "printe -ge 400 -st 100 -s 7 --continue" in p.stderr, p.stderr


def test_printe_alone_suggests_a_start_that_makes_te_events():
    p = printe(REPO)
    assert p.returncode == 0
    assert "printe -f genome.fasta -b genome.bed -i my_TE.lib -F 1e-9,1e-9 -ge 20000 -st 10000" \
        in p.stdout, p.stdout
