"""--continue: a run resumed after a step equals the same run done in one go, byte for byte,
with births and cut-and-paste debt active, from a burn-in and from --fasta/--bed; the run state
(printe_state.tsv) that --continue reads; and a purged run folder that can still resume."""

import hashlib
import os
import re
import shutil
import subprocess
import sys

import pytest

from tests.conftest import REPO, _seed_dir, commands, log_steps, run_printe, unexpected_error_lines

# Superfamily weights with the cut-and-paste families common, so that deletions (uniform over
# the TEs: -k 0 turns the length bias off) often excise intact cut-and-paste elements, whose
# debt the next step repays.
CP_RATIOS = (
    "# class\tsuperfamily\tintact\tfragmented\ttransposition\n"
    "DNA\tDTC\t0.2\t0.2\tcutpaste\nDNA\tDTM\t0.2\t0.2\tcutpaste\n"
    "MITE\tDTC\t0.1\t0.1\tcutpaste\nMITE\tDTM\t0.1\t0.1\tcutpaste\n"
    "DNA\tHelitron\t0.1\t0.1\tcopypaste\nLINE\tunknown\t0.1\t0.1\tcopypaste\n"
    "LTR\tCopia\t0.1\t0.1\tcopypaste\nLTR\tunknown\t0.1\t0.1\tcopypaste\n"
)
GENOME = ("-sz", "60kb", "-cn", "2", "-P", "10", "-itp", "15", "-ftp", "5",
          "-cl", "tiny_TE.lib", "-c", "tiny_cds.fa", "-r", "cp_ratios.tsv", "-t", "2", "-s", "7")
# Variable rates with births. Over seeds 1-10 every run owes 1-10 cut-and-paste elements at
# generation 100 and has born TEs in every later step (expected 3.2-6.2 a step).
EVOLVE = ("-pb", "3000", "-k", "0", "-ir", "3e-2", "-dr", "6e-3", "-br", "2e-3", "-m", "1e-5",
          "-st", "100", "--no_postproc")
# What the comparison leaves out: the logs, which carry dates, and the figures, which carry
# their creation time.
NOT_COMPARED = ("pipeline.log", "pipeline.error")


def md5(path):
    return hashlib.md5(path.read_bytes()).hexdigest()


def text(path):
    return path.read_text()


def folder(path):
    path.mkdir(parents=True)
    _seed_dir(path)
    (path / "cp_ratios.tsv").write_text(CP_RATIOS)
    return path


def outputs(d):
    return sorted(p.name for p in d.iterdir()
                  if p.is_file() and p.suffix != ".pdf" and p.name not in NOT_COMPARED)


def assert_same_outputs(straight, resumed):
    assert outputs(straight) == outputs(resumed)
    for name in outputs(straight):
        assert md5(straight / name) == md5(resumed / name), name


def state(d):
    return dict(ln.split("\t", 1) for ln in text(d / "printe_state.tsv").splitlines()
                if not ln.startswith("#"))


def assert_births_and_debt_cross_the_resume(d):
    """The debt owed at generation 100 is repaid by the first resumed step, and every resumed
    step has born TEs; the resumed segment reuses the run's N0 instead of counting again."""
    assert (d / "gen100_cutpaste_debt.tsv").read_text().strip(), "no debt at the resume point"
    resumed = text(d / "pipeline.log").split("=== Resumed at ")[-1]
    n0 = state(d)["birth_N0"]
    assert f"TEs in the starting genome (N0 for --birth_rate): {n0}, from printe_state.tsv" in resumed
    assert not [c for c in commands(resumed) if "te_classify survey" in c]
    steps = log_steps(resumed)
    assert sorted(steps) == [200, 300]
    assert " --debt_in gen100_cutpaste_debt.tsv " in commands(steps[200][1])[1]
    assert re.search(r"^Cut-and-paste relocation: [1-9]\d* excised element\(s\) -> \d+ re-inserted",
                     steps[200][1], re.M)
    for _gen, (_seed, body) in steps.items():
        assert int(re.search(r"^Number of born TEs to insert: (\d+)", body, re.M).group(1)) > 0
    assert unexpected_error_lines(text(d / "pipeline.error")) == []


@pytest.mark.slow
def test_a_run_resumed_from_a_burnin_equals_the_run_done_in_one_go(tmp_path):
    straight = folder(tmp_path / "straight")
    run_printe(straight, *GENOME, *EVOLVE, "-ge", "300")
    resumed = folder(tmp_path / "resumed")
    run_printe(resumed, *GENOME, *EVOLVE, "-ge", "100")
    run_printe(resumed, *GENOME, *EVOLVE, "-ge", "300", "--continue")
    assert_same_outputs(straight, resumed)
    assert_births_and_debt_cross_the_resume(resumed)

    # A run folder of an earlier PrinTE has no printe_state.tsv, and its last step's debt is
    # in ./cutpaste_debt.tsv: --continue counts N0 from the burn-in again and repays that
    # debt in its first step, says both, and writes the state file.
    earlier = folder(tmp_path / "earlier")
    run_printe(earlier, *GENOME, *EVOLVE, "-ge", "100")
    (earlier / "printe_state.tsv").unlink()
    (earlier / "gen100_cutpaste_debt.tsv").rename(earlier / "cutpaste_debt.tsv")
    run_printe(earlier, *GENOME, *EVOLVE, "-ge", "200", "--continue")
    log = text(earlier / "pipeline.log").split("=== Resumed at ")[-1]
    assert ("No printe_state.tsv in this folder: counting the TEs of burnin.bed for "
            "--birth_rate (N0) and writing printe_state.tsv.") in log
    assert "Cut-and-paste debt left by an earlier PrinTE: cutpaste_debt.tsv, repaid in this step." in log
    assert " --debt_in cutpaste_debt.tsv " in commands(log_steps(log)[200][1])[1]
    def without_last_gen(d):
        return [ln for ln in text(d / "printe_state.tsv").splitlines() if not ln.startswith("last_gen\t")]
    assert without_last_gen(earlier) == without_last_gen(straight)
    assert state(earlier)["last_gen"] == "200"
    for name in ("gen200_final.fasta", "gen200_final.bed", "gen200_cutpaste_debt.tsv"):
        assert md5(earlier / name) == md5(straight / name), name


@pytest.mark.slow
def test_a_run_resumed_from_fasta_and_bed_equals_the_run_done_in_one_go(tmp_path):
    # The starting genome is a burn-in made with the same weights, in a folder of its own.
    source = folder(tmp_path / "source")
    run_printe(source, "--burnin_only", *GENOME)
    runs = {}
    for name in ("straight", "resumed"):
        d = folder(tmp_path / name)
        shutil.copy(source / "burnin.fasta", d / "start.fa")
        shutil.copy(source / "burnin.bed", d / "start.bed")
        runs[name] = d
    # the starting genome, with the options of GENOME a run from it reads (not the burn-in's)
    start = ("-f", "start.fa", "-b", "start.bed", "-cl", "tiny_TE.lib", "-r", "cp_ratios.tsv",
             "-t", "2", "-s", "7")
    bound = ("-mxgs", "1G")  # a bound no run reaches: its size anchor is generation 0
    run_printe(runs["straight"], *start, *EVOLVE, *bound, "-ge", "300")
    run_printe(runs["resumed"], *start, *EVOLVE, *bound, "-ge", "100")
    # resumed without --fasta/--bed: the run state names the starting genome
    run_printe(runs["resumed"], *GENOME, *EVOLVE, *bound, "-ge", "300", "--continue")
    assert_same_outputs(runs["straight"], runs["resumed"])
    assert_births_and_debt_cross_the_resume(runs["resumed"])
    assert (state(runs["resumed"])["start_fasta"], state(runs["resumed"])["start_bed"]) == (
        "start.fa", "start.bed")
    resumed = text(runs["resumed"] / "pipeline.log").split("=== Resumed at ")[-1]
    size = len("".join(ln for ln in text(source / "burnin.fasta").splitlines()
                       if not ln.startswith(">")))
    assert f"Hard-breach anchor (iteration 0): {size} bp from start.fa\n" in resumed


# --- the run state --continue reads -------------------------------------------------------

STATE = ("# PrinTE run state, read by --continue\nformat\t1\nversion\t1.0.4\nmaster_seed\t7\n"
         "step\t100\nbirth_N0\t12\nstart_fasta\tburnin.fasta\nstart_bed\tburnin.bed\n")
LOG = "Pipeline started at Mon\nPipeline completed at Mon\n"
ARGS = ("-cl", "tiny_TE.lib", "-r", "tiny_ratios.tsv", "-ge", "200", "--continue")


def printe(cwd, *args):
    env = {k: v for k, v in os.environ.items()
           if k not in ("PRINTE_CACHE", "PRINTE_MUTATOR_DIR", "PRINTE_MUTATOR")}
    p = subprocess.run(["bash", str(REPO / "PrinTE.sh"), *map(str, args)], cwd=cwd,
                       capture_output=True, text=True, timeout=300, env=env)
    p.out = p.stdout + p.stderr
    return p


@pytest.fixture
def stopped_run(rundir):
    """A folder as a run that finished generation 100 leaves it."""
    for ext in ("fasta", "bed", "lib"):
        (rundir / f"gen100_final.{ext}").write_text("as the run left it\n")
    (rundir / "burnin.bed").write_text("as the run left it\n")
    (rundir / "printe_state.tsv").write_text(STATE)
    (rundir / "pipeline.log").write_text(LOG)
    (rundir / "pipeline.error").write_text(LOG.splitlines()[0] + "\n")
    return rundir


def untouched(d):
    return (text(d / "pipeline.log") == LOG and not (d / "gen200_final.fasta").exists()
            and text(d / "printe_state.tsv") == STATE)


@pytest.mark.parametrize("given, message", [
    (("-st", "100", "-s", "8"), "resume it with -s 7, not 8."),
    (("-st", "100"), "resume it with -s 7, not 42."),
    (("-st", "50", "-s", "7"), "resume it with -st 100, not 50."),
], ids=["another_seed", "default_seed", "another_step"])
def test_continue_keeps_the_seed_and_step_the_run_started_with(stopped_run, given, message):
    p = printe(stopped_run, *ARGS, *given)
    assert p.returncode != 0
    assert p.out.count("\n") == 1 and message in p.out, p.out
    assert untouched(stopped_run)


def test_continue_refuses_a_run_state_it_cannot_read(stopped_run):
    (stopped_run / "printe_state.tsv").write_text(STATE.replace("format\t1", "format\t2"))
    p = printe(stopped_run, *ARGS, "-st", "100", "-s", "7")
    assert p.returncode != 0
    assert "printe_state.tsv is not a run state this PrinTE can read" in p.out, p.out
    assert not (stopped_run / "gen200_final.fasta").exists()


def test_continue_without_a_run_state_needs_the_starting_genome(stopped_run):
    for name in ("printe_state.tsv", "burnin.bed"):
        (stopped_run / name).unlink()
    p = printe(stopped_run, *ARGS, "-st", "100", "-s", "7")
    assert p.returncode != 0
    assert "Pass the --fasta and --bed the run started from." in p.out, p.out
    assert text(stopped_run / "pipeline.log") == LOG


def resumed(d):
    """--continue got past its checks: it opened its segment of the logs."""
    return "=== Resumed at " in text(d / "pipeline.log")


def test_a_seed_written_with_leading_zeros_is_the_same_seed(stopped_run):
    (stopped_run / "printe_state.tsv").write_text(STATE.replace("master_seed\t7", "master_seed\t007"))
    p = printe(stopped_run, *ARGS, "-st", "100", "-s", "8")
    assert p.returncode != 0 and "resume it with -s 7, not 8." in p.out, p.out
    printe(stopped_run, *ARGS, "-st", "100", "-s", "7")
    assert resumed(stopped_run)


def test_continue_refuses_start_files_other_than_the_runs(stopped_run):
    (stopped_run / "printe_state.tsv").write_text(
        STATE.replace("burnin.fasta", "start.fa").replace("burnin.bed", "start.bed"))
    for name in ("start.fa", "start.bed", "other.fa", "other.bed"):
        (stopped_run / name).write_text("a genome\n")
    p = printe(stopped_run, *ARGS, "-st", "100", "-s", "7", "-f", "other.fa", "-b", "other.bed")
    assert p.returncode != 0 and p.out.count("\n") == 1, p.out
    assert "start.fa" in p.out and "start.bed" in p.out, p.out
    assert text(stopped_run / "pipeline.log") == LOG
    # the same files, however named, are the run's
    printe(stopped_run, *ARGS, "-st", "100", "-s", "7", "-f", "./start.fa", "-b",
           str(stopped_run / "start.bed"))
    assert resumed(stopped_run)


def test_a_run_state_that_is_not_a_file_is_refused(stopped_run):
    (stopped_run / "printe_state.tsv").unlink()
    (stopped_run / "printe_state.tsv").mkdir()
    p = printe(stopped_run, *ARGS, "-st", "100", "-s", "7")
    assert p.returncode != 0 and "printe_state.tsv is not a regular file" in p.out, p.out
    assert text(stopped_run / "pipeline.log") == LOG


def test_an_incomplete_generation_is_redone_exactly(stopped_run):
    (stopped_run / "gen100_final.lib").unlink()
    p = printe(stopped_run, *ARGS, "-st", "100", "-s", "7")
    assert p.returncode != 0 and "generation 100 is incomplete (no gen100_final.lib)" in p.out
    assert "need not match" not in p.out
    assert "redoes it exactly as an uninterrupted run" in p.out, p.out


# --- the last completed generation and the settings the run state keeps -------------------

AT_100 = STATE + "last_gen\t100\n"


def resumed_log(d):
    return text(d / "pipeline.log").split("=== Resumed at ")[-1]


def test_the_run_state_names_the_runs_last_generation(stopped_run):
    # gen200 and gen300 are another run's, left in the folder: the run resumes after its own
    # generation 100 (it said "already at generation 300" and stopped).
    (stopped_run / "printe_state.tsv").write_text(AT_100)
    for gen in (200, 300):
        for ext in ("fasta", "bed", "lib"):
            (stopped_run / f"gen{gen}_final.{ext}").write_text("another run's\n")
    (stopped_run / "gen300_final.fasta.fai").write_text("another run's\n")
    p = printe(stopped_run, *ARGS, "-st", "100", "-s", "7")
    assert "already at generation" not in p.out, p.out
    log = resumed_log(stopped_run)
    assert ("Not this run's completed generations (past generation 100 or off its step: a step "
            "that was cut off, or another run's): gen200_final.fasta gen300_final.fasta.") in log
    assert not (stopped_run / "gen300_final.fasta.fai").exists()


def test_a_run_state_naming_missing_files_says_to_start_again(stopped_run):
    (stopped_run / "printe_state.tsv").write_text(AT_100)
    (stopped_run / "gen100_final.lib").unlink()
    p = printe(stopped_run, *ARGS, "-st", "100", "-s", "7")
    assert p.returncode != 0 and p.out.count("\n") == 1, p.out
    assert ("generation 100 is this run's last completed one (printe_state.tsv), but "
            "gen100_final.lib is gone (purged or deleted); start the run again without "
            "--continue.") in p.out
    assert text(stopped_run / "pipeline.log") == LOG


def test_a_burnin_that_never_finished_is_not_resumed(stopped_run):
    (stopped_run / "printe_state.tsv").write_text(STATE.replace("birth_N0\t12\n", "") + "last_gen\t0\n")
    p = printe(stopped_run, *ARGS, "-st", "100", "-s", "7")
    assert p.returncode != 0 and "this run's burn-in did not finish" in p.out, p.out
    assert text(stopped_run / "pipeline.log") == LOG


def test_kept_settings_fill_in_the_options_not_given(stopped_run):
    (stopped_run / "printe_state.tsv").write_text(
        AT_100 + "option\t--TE_lib\t\noption\t--clean_lib\ttiny_TE.lib\n"
        "option\t--TE_ratio\ttiny_ratios.tsv\noption\t--mutation_rate\t1e-5\n"
        "option\t--insert_rate\t1e-8\noption\t--fix\t5e-6,1e-6\n")
    # neither -cl, -r nor -F given; -m given anew
    printe(stopped_run, "-ge", "200", "-st", "100", "-s", "7", "-m", "2e-5", "--continue")
    log = resumed_log(stopped_run)
    assert ("Settings kept from printe_state.tsv: --clean_lib tiny_TE.lib --TE_ratio "
            "tiny_ratios.tsv --insert_rate 1e-8 --fix 5e-6,1e-6\n") in log, log
    assert "Settings changed from the run's: --mutation_rate 2e-5 (was 1e-5);\n" in log, log
    assert re.search(r"^Input --clean_lib: .*/tiny_TE\.lib$", log, re.M), log


def test_a_variable_rate_given_on_continue_leaves_the_fixed_rates(stopped_run):
    (stopped_run / "printe_state.tsv").write_text(
        AT_100 + "option\t--insert_rate\t1e-8\noption\t--fix\t5e-6,1e-6\n")
    printe(stopped_run, *ARGS, "-st", "100", "-s", "7", "-ir", "1e-2")
    log = resumed_log(stopped_run)
    assert ("Settings changed from the run's: --insert_rate 1e-2 (was 1e-8); --fix unset (was "
            "5e-6,1e-6): variable rates;\n") in log, log


def test_a_kept_setting_this_printe_does_not_know_refuses_the_state(stopped_run):
    (stopped_run / "printe_state.tsv").write_text(AT_100 + "option\t--future_option\t1\n")
    p = printe(stopped_run, *ARGS, "-st", "100", "-s", "7")
    assert p.returncode != 0 and p.out.count("\n") == 1, p.out
    assert "keeps settings this PrinTE does not know (--future_option)" in p.out, p.out
    assert text(stopped_run / "pipeline.log") == LOG


def test_a_bad_kept_value_names_where_it_came_from(stopped_run):
    (stopped_run / "printe_state.tsv").write_text(AT_100 + "option\t--mutation_rate\tabc\n")
    p = printe(stopped_run, *ARGS, "-st", "100", "-s", "7")
    assert p.returncode != 0 and p.out.count("\n") == 1, p.out
    assert ("--mutation_rate (-m) must be a number above 0, such as 1.3e-8 (got 'abc') (kept from "
            "printe_state.tsv; pass --mutation_rate (-m) to change it).") in p.out, p.out
    assert text(stopped_run / "pipeline.log") == LOG


@pytest.mark.slow
def test_a_run_resumed_without_its_options_equals_the_run_done_in_one_go(tmp_path):
    # The resume gives only what a resume needs: no library, ratios, rates, mutation or
    # deletion settings. They once fell back to PrinTE's defaults.
    straight = folder(tmp_path / "straight")
    run_printe(straight, *GENOME, *EVOLVE, "-ge", "300")
    resumed = folder(tmp_path / "resumed")
    run_printe(resumed, *GENOME, *EVOLVE, "-ge", "100")
    run_printe(resumed, "-st", "100", "-s", "7", "-t", "2", "-ge", "300", "--no_postproc", "--continue")
    assert_same_outputs(straight, resumed)
    log = resumed_log(resumed)
    assert "Settings kept from printe_state.tsv: --clean_lib tiny_TE.lib --TE_ratio cp_ratios.tsv " in log
    assert "=== TE Library Processing ===" not in log


@pytest.mark.slow
def test_settings_changed_on_a_continue_are_kept_by_the_next(tmp_path):
    d = folder(tmp_path / "run")
    run_printe(d, *GENOME, *EVOLVE, "-ge", "100")
    resume = ("-st", "100", "-s", "7", "-t", "2", "--no_postproc", "--continue")
    run_printe(d, *resume, "-ge", "200", "-ir", "1e-2")
    run_printe(d, *resume, "-ge", "300")
    steps = log_steps(resumed_log(d))
    assert " --rate 1e-2 " in commands(steps[300][1])[1]
    assert re.search(r"^option\t--insert_rate\t1e-2$", text(d / "printe_state.tsv"), re.M)


# --- a purged run folder ------------------------------------------------------------------

@pytest.mark.slow
def test_a_purged_run_can_still_be_resumed(tmp_path):
    # printe-grid purge keeps what --continue needs: the final generation, its debt and
    # the run state; the per-step scratch files of a --keep_temps run go.
    d = folder(tmp_path / "insertion_rates_5e-6_deletion_rates_1e-6_solo_ratio_95_length_bias_10")
    args = (*GENOME, "-F", "5e-6,1e-6", "-m", "1e-5", "-st", "100", "--no_postproc")
    run_printe(d, *args, "-ge", "200", "--keep_temps")
    unpurged = tmp_path / "unpurged"
    shutil.copytree(d, unpurged)
    p = subprocess.run([sys.executable, "-m", "printe.grid.purge_intermediates", "--run-dir",
                        str(tmp_path), "--ge", "200", "--execute"], capture_output=True, text=True)
    assert p.returncode == 0, p.stderr
    left = {f.name for f in d.iterdir()}
    # the mutation reports stay: the mutator adds them up when the run is resumed
    for name in ("gen200_final.fasta", "gen200_final.bed", "gen200_final.lib",
                 "gen200_cutpaste_debt.tsv", "printe_state.tsv", "pipeline.log",
                 "gen100_mut.txt", "gen200_mut.txt"):
        assert name in left, name
    scratch = [n for n in left if re.match(r"gen\d+_(mut\.fa|nest\.|newte\.)|gen100_final\.", n)]
    assert scratch == [], scratch
    for x in (d, unpurged):
        run_printe(x, *args, "-ge", "300", "--continue")
    accumulated = [re.search(r"^Accumulated Mutations / site: +(\S+)$", text(x / "gen300_mut.txt"),
                             re.M).group(1) for x in (d, unpurged)]
    assert accumulated[0] == accumulated[1], accumulated
    assert md5(d / "gen300_final.fasta") == md5(unpurged / "gen300_final.fasta")


SLOW_MUTATOR = """#!/bin/sh
# Passes PrinTE's check, then stands in for a long mutation step: it marks that the step
# has started and waits to be interrupted.
case "$1" in
  -version) echo "ltr_mutator api 3" ;;
  "") exit 0 ;;
  *) touch "{marker}"; sleep 120 ;;
esac
"""


@pytest.mark.slow
def test_an_interrupted_run_says_how_to_pick_up(tmp_path):
    # Ctrl-C reaches the whole process group; the stopped step leaves its traceback or
    # nothing, so PrinTE itself must tell the user what to do, on the terminal and in the logs.
    import signal
    import time

    (tmp_path / "run").mkdir()
    d = _seed_dir(tmp_path / "run")
    (d / "cp_ratios.tsv").write_text(CP_RATIOS)
    marker = tmp_path / "step_started"
    mutator = tmp_path / "ltr_mutator"
    mutator.write_text(SLOW_MUTATOR.format(marker=marker))
    mutator.chmod(0o755)
    env = {k: v for k, v in os.environ.items() if k not in ("PRINTE_CACHE", "PRINTE_MUTATOR_DIR")}
    env["PRINTE_MUTATOR"] = str(mutator)
    proc = subprocess.Popen(["bash", str(REPO / "PrinTE.sh"), *GENOME, *EVOLVE, "-ge", "200"],
                            cwd=d, env=env, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                            text=True, start_new_session=True)
    deadline = time.time() + 300
    while not marker.exists() and proc.poll() is None and time.time() < deadline:
        time.sleep(0.2)
    assert marker.exists(), "the run never reached its first mutation step"
    os.killpg(proc.pid, signal.SIGINT)
    out, err = proc.communicate(timeout=60)
    assert proc.returncode == 130, out[-1000:] + err[-1000:]
    tip = "To pick up where it stopped, run the same command again with --continue added"
    assert tip in err, err[-1000:]
    for log in ("pipeline.log", "pipeline.error"):
        assert "=== Interrupted at " in text(d / log) and tip in text(d / log), log
