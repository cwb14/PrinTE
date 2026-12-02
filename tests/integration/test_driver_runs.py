"""End-to-end behavior of PrinTE.sh on tiny genomes: resuming, logs, seeds, run-folder
hygiene, early stops, the grid's command line, compressed inputs, paths with spaces and
post-processing."""

import gzip
import hashlib
import os
import random
import re
import shlex
import shutil
import subprocess
import sys
from pathlib import Path
from types import SimpleNamespace

import pytest

from printe.grid.grid_utils import build_printe_cmd, final_generation, run_status
from tests.conftest import (
    KMER2LTR_STUB,
    LOCATION_VARS,
    REPO,
    _seed_dir,
    commands,
    log_steps,
    run_printe,
    unexpected_error_lines,
)

pytestmark = pytest.mark.slow

DATA = REPO / "tests" / "data"
GENOME = ("-sz", "60kb", "-cn", "2", "-P", "5", "-itp", "12", "-ftp", "5",
          "-cl", "tiny_TE.lib", "-c", "tiny_cds.fa", "-r", "tiny_ratios.tsv")
FIXED = ("-F", "5e-6,1e-6", "-m", "1e-5")
VAR = ("-ir", "1e-2", "-dr", "1e-2", "-m", "1e-5")
RUN = ("-st", "100", "-t", "2", "-s", "7")

KMER2LTR_FAILS = "import sys\nsys.exit('Kmer2LTR stand-in: failing on purpose')\n"


def md5(path):
    return hashlib.md5(Path(path).read_bytes()).hexdigest()


def text(path):
    return Path(path).read_text()


def env_with(**extra):
    env = {k: v for k, v in os.environ.items() if k not in (*LOCATION_VARS, "PRINTE_MUTATOR")}
    env.update({k: str(v) for k, v in extra.items()})
    return env


def printe(cwd, *args, env=None, script=REPO / "PrinTE.sh"):
    """Run PrinTE.sh without raising, for runs that are meant to fail."""
    proc = subprocess.run(["bash", str(script), *map(str, args)], cwd=str(cwd), capture_output=True,
                          text=True, timeout=900, env=env or env_with())
    proc.out = proc.stdout + proc.stderr
    return proc


def logged_seed_lists(log):
    return [[int(s) for s in m.split()]
            for m in re.findall(r"^Seed list for Phase 2 iterations: (.*)$", log, re.M)]


def step_seeds(base, k):
    """Step seeds as the driver defines them: distinct draws from [1, 2**31 - 1)."""
    rng, out = random.Random(base), []
    while len(out) < k:
        s = rng.randrange(1, 2**31 - 1)
        if s not in out:
            out.append(s)
    return out


@pytest.fixture
def built_mutator(repo):
    exe = repo / "bin" / "ltr_mutator"
    if not os.access(exe, os.X_OK):
        pytest.skip("needs a built ltr_mutator (make ltr-mutator)")
    return exe


def fresh(path):
    path.mkdir(parents=True)
    return _seed_dir(path)


def kmer2ltr_cache(factory, body):
    cache = factory.mktemp("cache") / "ca che"  # a space on the path to Kmer2LTR.py too
    (cache / "Kmer2LTR").mkdir(parents=True)
    (cache / "Kmer2LTR" / "Kmer2LTR.py").write_text(body)
    return cache


# --- --continue ---------------------------------------------------------------------

def straight_and_continued(factory, rates):
    """One straight 300-generation run, and the same run done as 200 + --continue to 300."""
    straight = _seed_dir(factory.mktemp("straight"))
    run_printe(straight, *GENOME, *rates, *RUN, "-ge", "300")
    cont = _seed_dir(factory.mktemp("cont"))
    run_printe(cont, *GENOME, *rates, *RUN, "-ge", "200")
    first = SimpleNamespace(log=text(cont / "pipeline.log"), err=text(cont / "pipeline.error"))
    run_printe(cont, *GENOME, *rates, *RUN, "-ge", "300", "--continue")
    return SimpleNamespace(straight=straight, cont=cont, first=first)


@pytest.fixture(scope="module")
def continued(tmp_path_factory):
    return straight_and_continued(tmp_path_factory, FIXED)


def assert_same_genomes(runs):
    for gen in (100, 200, 300):
        for ext in ("fasta", "bed"):
            name = f"gen{gen}_final.{ext}"
            assert md5(runs.straight / name) == md5(runs.cont / name), name
    assert md5(runs.straight / "gen300_final.lib") == md5(runs.cont / "gen300_final.lib")


def test_continue_gives_the_same_genome_as_a_straight_run(continued):
    assert_same_genomes(continued)


def test_the_last_steps_cutpaste_debt_is_kept_for_continue(continued):
    # each step writes the debt of the cut-and-paste elements it excised, which the next
    # step repays; the folder keeps them for --continue
    for gen in (100, 200, 300):
        assert (continued.straight / f"gen{gen}_cutpaste_debt.tsv").is_file()
    assert not (continued.straight / "cutpaste_debt.tsv").exists()


def test_continue_appends_to_both_logs_under_a_banner(continued):
    log, err = text(continued.cont / "pipeline.log"), text(continued.cont / "pipeline.error")
    assert log.startswith(continued.first.log)
    assert err.startswith(continued.first.err)
    banners = [ln for ln in log.splitlines() if ln.startswith("=== Resumed")]
    assert len(banners) == 1, banners
    assert "Pipeline completed at" in log.split(banners[0])[1]
    assert any(ln.startswith("=== Resumed") for ln in err.splitlines())


def test_report_after_continue_has_every_generation_once(continued):
    report = text(continued.cont / "pipeline.report")
    assert [ln.split("\t")[0] for ln in report.splitlines()[1:]] == ["100", "200", "300"]
    assert report == text(continued.straight / "pipeline.report")


def test_step_seeds_are_distinct_wide_and_prefix_stable(continued):
    [seeds] = logged_seed_lists(text(continued.straight / "pipeline.log"))
    assert len(set(seeds)) == len(seeds) == 3, seeds
    assert all(1 <= s < 2**31 - 1 for s in seeds), seeds
    assert seeds == step_seeds(7, 3)
    # the 200-generation segment used the first two of them
    assert logged_seed_lists(text(continued.cont / "pipeline.log")) == [seeds[:2], seeds]


def test_every_step_runs_with_its_own_seed(continued):
    # Step i (generation i x st) uses the i-th seed of the list, in every command it runs.
    for d in (continued.straight, continued.cont):
        log = text(d / "pipeline.log")
        seeds = logged_seed_lists(log)[-1]
        steps = log_steps(log)
        assert sorted(steps) == [100, 200, 300]
        for gen, (seed, body) in steps.items():
            assert seed == seeds[gen // 100 - 1], (d.name, gen, seed, seeds)
            cmds = commands(body)
            seeded = [c for c in cmds if re.search(r"(-seed|--seed) \d+", c)]
            assert len(seeded) == 5, (gen, cmds)  # mutate, insert, partial, excise, library
            for c in seeded:
                assert {int(s) for s in re.findall(r"(?:-seed|--seed) (\d+)", c)} == {seed}, c


def test_log_opens_with_the_runs_provenance(continued):
    log = text(continued.straight / "pipeline.log")
    head = log.split("\n=== ")[0]
    assert head.startswith("Pipeline started at ")
    assert re.search(r"^PrinTE version: \d+\.\d+", head, re.M), head
    assert re.search(r"^Command: .*PrinTE\.sh .*-ge 300", head, re.M), head
    # only the words that need quoting are quoted, and the line runs as typed
    command = re.search(r"^Command: (.*)$", head, re.M).group(1)
    assert " -F 5e-6,1e-6 " in command, command
    assert shlex.split(command) == [str(REPO / "PrinTE.sh"), *GENOME, *FIXED, *RUN, "-ge", "300"]
    assert re.search(r"^Host: \S", head, re.M), head
    for name in ("tiny_TE.lib", "tiny_cds.fa", "tiny_ratios.tsv"):
        assert str((continued.straight / name).resolve()) in head, name
    assert re.search(r"^Seed: 7$", head, re.M), head
    assert re.search(r"^Seed list for Phase 2 iterations: \d+ \d+ \d+$", head, re.M), head
    assert re.search(r"^ltr_mutator: /\S", head, re.M), head


def test_resume_banner_starts_its_own_line_after_a_cut_off_log(rundir):
    run_printe(rundir, *GENOME, *FIXED, *RUN, "-ge", "100")
    cut = "Running: python -m printe.nest_inserter --genome gen200"
    for name in ("pipeline.log", "pipeline.error"):
        with open(rundir / name, "a") as f:
            f.write(cut)  # the run was killed in the middle of writing a line
    run_printe(rundir, *GENOME, *FIXED, *RUN, "-ge", "200", "--continue")
    for name in ("pipeline.log", "pipeline.error"):
        lines = text(rundir / name).splitlines()
        assert cut in lines, name
        assert sum(ln.startswith("=== Resumed at ") for ln in lines) == 1, name


def test_seed_with_leading_zeros_is_read_as_decimal(tmp_path):
    runs = {}
    for seed in ("042", "42"):
        d = fresh(tmp_path / seed)
        run_printe(d, *GENOME, *FIXED, "-ge", "100", "-st", "100", "-t", "2", "-s", seed)
        runs[seed] = d
    lists = [logged_seed_lists(text(d / "pipeline.log")) for d in runs.values()]
    assert lists[0] == lists[1] and lists[0][0], lists
    assert md5(runs["042"] / "gen100_final.fasta") == md5(runs["42"] / "gen100_final.fasta")


def bases(fasta):
    return len("".join(ln.strip() for ln in text(fasta).splitlines() if not ln.startswith(">")))


def test_continue_keeps_the_hard_breach_anchor_without_the_start_files(rundir):
    bound = ("-mxgs", "1G")
    run_printe(rundir, *GENOME, *FIXED, *RUN, "-ge", "100", *bound)
    size = bases(rundir / "burnin.fasta")
    assert re.search(rf"^start_bp\t{size}$", text(rundir / "printe_state.tsv"), re.M)
    (rundir / "burnin.fasta").unlink()
    run_printe(rundir, *GENOME, *FIXED, *RUN, "-ge", "200", *bound, "--continue")
    resumed = text(rundir / "pipeline.log").split("=== Resumed at ")[-1]
    assert f"Hard-breach anchor (iteration 0): {size} bp from burnin.fasta\n" in resumed
    # a run state written before the anchor was kept in it, and no start FASTA: one warning
    state = rundir / "printe_state.tsv"
    state.write_text("".join(ln + "\n" for ln in text(state).splitlines()
                             if not ln.startswith("start_bp")))
    run_printe(rundir, *GENOME, *FIXED, *RUN, "-ge", "300", *bound, "--continue")
    warned = [ln for ln in text(rundir / "pipeline.error").split("=== Resumed at ")[-1].splitlines()
              if "hard-breach anchor" in ln]
    assert len(warned) == 1 and warned[0].startswith("Warning: "), warned


def test_continue_gives_new_tes_flagged_by_an_earlier_printe_their_partial_mutation(
        rundir, tmp_path_factory):
    args = (*GENOME, "-F", "5e-6,1e-6", "-m", "1e-4", *RUN)
    run_printe(rundir, *args, "-ge", "100")
    # as an earlier PrinTE left the folder: six-column BEDs with a bare new_TE on the TEs of
    # the last step, and no run state or new-TE report
    rows = [ln.split("\t")[:6] for ln in text(rundir / "gen100_final.bed").splitlines()]
    flagged = {i for i, r in enumerate(rows) if "#" in r[3] and ";" not in r[3]}
    flagged = set(sorted(flagged)[:3])
    (rundir / "gen100_final.bed").write_text("".join(
        "\t".join(r + (["new_TE"] if i in flagged else [])) + "\n" for i, r in enumerate(rows)))
    for name in ("printe_state.tsv", "gen100_newte.txt"):
        (rundir / name).unlink()
    unflagged = tmp_path_factory.mktemp("unflagged")
    shutil.copytree(rundir, unflagged, dirs_exist_ok=True)
    run_printe(rundir, *args, "-ge", "200", "--continue", "--keep_temps")
    log = text(rundir / "pipeline.log").split("=== Resumed at ")[-1]
    partial = next(c for c in commands(log) if "-out_prefix gen100_newte" in c)
    assert re.search(r"-fasta gen100_final\.fasta +-bed +gen100_final\.bed .* -mode 4 "
                     r"+-new_gen 100 .* -seed 7 ", partial), partial
    assert re.search(r"^New TEs:  3$", text(rundir / "gen100_newte.txt"), re.M)
    before, after = read_fasta(rundir / "gen100_final.fasta"), read_fasta(rundir / "gen100_newte.fa")
    spans = [(r[0], int(r[1]), int(r[2])) for i, r in enumerate(rows) if i in flagged]
    changed = [(c, k) for c in before for k, (a, b) in enumerate(zip(before[c], after[c])) if a != b]
    assert changed and all(any(c == sc and s <= k < e for sc, s, e in spans) for c, k in changed)
    step = commands(log.split("----- Generation 200 ")[1])
    assert " -fasta gen100_newte.fa " in step[0] and " -mode 0 " in step[0], step[0]
    # The step after the pass reads the BED without the flags the pass consumed, so nothing
    # warns that they were dropped, and it gives what it gives on that BED written without
    # them, next to the genome the pass wrote.
    assert "new_TE" not in text(rundir / "pipeline.error")
    assert " --bed gen100_final.bed " not in step[1], step[1]
    shutil.copy(rundir / "gen100_newte.fa", unflagged / "gen100_final.fasta")
    (unflagged / "gen100_final.bed").write_text("".join("\t".join(r) + "\n" for r in rows))
    run_printe(unflagged, *args, "-ge", "200", "--continue")
    for name in ("gen200_final.fasta", "gen200_final.bed", "gen200_final.lib", "gen200_cutpaste_debt.tsv"):
        assert md5(rundir / name) == md5(unflagged / name), name


def test_continue_removes_what_an_interrupted_step_left(rundir):
    run_printe(rundir, *GENOME, *FIXED, *RUN, "-ge", "200")
    # stopped after generation 200's library was written, before the step tidied up
    shutil.copy(rundir / "gen200_final.lib", rundir / "gen100_final.lib")
    (rundir / "gen200_final.fasta.fai").write_text("chr1\t1\t6\t60\t61\n")
    (rundir / "gen200_final.lib.tmp").write_text(">half a rec")
    run_printe(rundir, *GENOME, *FIXED, *RUN, "-ge", "300", "--continue")
    for name in ("gen100_final.lib", "gen200_final.fasta.fai", "gen200_final.lib.tmp"):
        assert not (rundir / name).exists(), name
    removed = [ln for ln in text(rundir / "pipeline.log").splitlines()
               if ln.startswith("Removed what an interrupted step left: ")]
    assert len(removed) == 1 and "gen100_final.lib" in removed[0], removed


EXTRACT_CUT_OFF = '''import sys
a = sys.argv[1:]
with open(a[a.index("--out_fasta") + 1], "w") as fh:
    fh.write(">half\\nACG")
sys.exit("extract_intact_TEs stand-in: killed while writing")
'''


def test_an_interrupted_library_is_never_taken_for_a_finished_one(tmp_path, built_mutator):
    checkout = tmp_path / "checkout"
    checkout.mkdir()
    shutil.copy(REPO / "PrinTE.sh", checkout / "PrinTE.sh")
    shutil.copytree(REPO / "src", checkout / "src",
                    ignore=shutil.ignore_patterns("__pycache__", "*.egg-info"))
    (checkout / "src" / "printe" / "extract_intact_TEs.py").write_text(EXTRACT_CUT_OFF)
    run = fresh(tmp_path / "run")
    p = printe(run, *GENOME, *FIXED, *RUN, "-ge", "100", env=env_with(PRINTE_MUTATOR=built_mutator),
               script=checkout / "PrinTE.sh")
    assert p.returncode != 0 and "Error running extract_intact_TEs.py for generation 100" in p.out
    assert not (run / "gen100_final.lib").exists()
    # The run state still names generation 0 as the last completed one, so --continue redoes
    # step 100 over what it left, exactly as an uninterrupted run.
    assert re.search(r"^last_gen\t0$", text(run / "printe_state.tsv"), re.M)
    p = printe(run, *GENOME, *FIXED, *RUN, "-ge", "200", "--continue",
               env=env_with(PRINTE_MUTATOR=built_mutator))
    assert p.returncode == 0, p.out
    resumed = text(run / "pipeline.log").split("=== Resumed at ")[-1]
    assert re.search(r"^Not this run's completed generations .*: gen100_final\.fasta\.", resumed, re.M)
    straight = fresh(tmp_path / "straight")
    printe(straight, *GENOME, *FIXED, *RUN, "-ge", "200", env=env_with(PRINTE_MUTATOR=built_mutator))
    for name in ("gen100_final.fasta", "gen100_final.bed", "gen200_final.fasta",
                 "gen200_final.bed", "gen200_final.lib"):
        assert md5(run / name) == md5(straight / name), name


PROJECT_TERMINAL_FAILS = "raise RuntimeError('project_terminal stand-in: failing on purpose')\n"


def test_a_failed_size_check_stops_the_run(tmp_path, built_mutator):
    checkout = tmp_path / "checkout"
    checkout.mkdir()
    shutil.copy(REPO / "PrinTE.sh", checkout / "PrinTE.sh")
    shutil.copytree(REPO / "src", checkout / "src",
                    ignore=shutil.ignore_patterns("__pycache__", "*.egg-info"))
    (checkout / "src" / "printe" / "project_terminal.py").write_text(PROJECT_TERMINAL_FAILS)
    run = fresh(tmp_path / "run")
    p = printe(run, *GENOME, *FIXED, *RUN, "-ge", "200", "-mxgs", "1G",
               env=env_with(PRINTE_MUTATOR=built_mutator), script=checkout / "PrinTE.sh")
    assert p.returncode != 0
    err, log = text(run / "pipeline.error"), text(run / "pipeline.log")
    assert "failing on purpose" in err, err[-2000:]
    assert "Error running project_terminal for generation 100 (exit 1)" in err, err[-2000:]
    # the terminal names the step and shows why it failed
    assert "Error running project_terminal for generation 100 (exit 1):" in p.stderr, p.out[-2000:]
    assert "RuntimeError: project_terminal stand-in: failing on purpose" in p.stderr, p.out[-2000:]
    assert "Pipeline completed at" not in log
    assert (run / "gen100_final.lib").is_file() and not (run / "gen200_final.fasta").exists()


# --- a fresh run in a folder that held an earlier one ------------------------------

def _accumulated(d, gen):
    return re.search(r"Accumulated Mut(?:at)?ions / site:\s*(\S+)", text(d / f"gen{gen}_mut.txt")).group(1)


def test_fresh_run_in_a_used_folder_matches_a_clean_folder(tmp_path):
    args = (*GENOME, *VAR, "-ge", "100", "-st", "100", "-t", "2", "-s", "11")
    clean = fresh(tmp_path / "clean")
    run_printe(clean, *args)

    used = fresh(tmp_path / "used")
    stale = {
        "gene_selection.tsv": "".join(f"gene{i}\t500.0\n" for i in range(1, 300)),
        "cutpaste_debt.tsv": "DNA\tDTC\t40\nMITE\tDTM\t40\n",
        "gen100_cutpaste_debt.tsv": "DNA\tDTC\t40\n",
        "gen900_cutpaste_debt.tsv": "DNA\tDTC\t40\n",
        "gen900_mut.txt": "Mutions / site:    0.5\n",
        "gen900_newte.txt": "New TEs:  9\n",
        "printe_state.tsv": "format\t1\nmaster_seed\t5\nstep\t900\nbirth_N0\t1\n",
        "napkin_estimate.tsv": "stale\n",
        "napkin_check.tsv": "stale\n",
        "burnin.fasta.fai": "chr1\t5\t6\t60\t61\n",
    }
    for name, body in stale.items():
        (used / name).write_text(body)
    (used / "gen900_final.fasta").write_text(">c\nACGT\n")
    run_printe(used, *args)

    for ext in ("fasta", "bed", "lib"):
        name = f"gen100_final.{ext}"
        assert md5(used / name) == md5(clean / name), name
    # each run draws its own gene weights and adds up only its own mutation reports
    assert md5(used / "gene_selection.tsv") == md5(clean / "gene_selection.tsv")
    assert _accumulated(used, 100) == _accumulated(clean, 100)
    removed = [ln for ln in text(used / "pipeline.log").splitlines() if ln.startswith("Removed leftover")]
    assert len(removed) == 1, removed
    for name in stale:
        assert name in removed[0], name
    for name in ("gen900_mut.txt", "gen900_newte.txt", "gen900_cutpaste_debt.tsv"):
        assert not (used / name).exists(), name
    assert md5(used / "printe_state.tsv") == md5(clean / "printe_state.tsv")
    # the earlier run's genomes are reported, not deleted
    assert "gen900_final.fasta" in text(used / "pipeline.error")
    assert (used / "gen900_final.fasta").is_file()


# --- size bounds and early stops -----------------------------------------------------

def test_size_bounds_take_decimal_suffixes(rundir):
    run_printe(rundir, *GENOME, *FIXED, "-ge", "100", "-st", "100", "-t", "2",
               "-mxgs", "1.5G", "-mngs", "2.5k")
    log = text(rundir / "pipeline.log")
    assert "Max genome size set to 1.5G → 1500000000 bp" in log
    assert "Min genome size set to 2.5k → 2500 bp" in log
    assert "Pipeline completed at" in log and "Stopping at" not in log
    assert re.search(r"^Seed: 42 \(default\)$", log, re.M)


def test_min_size_zero_is_a_bound_that_never_stops_a_run(rundir):
    run_printe(rundir, *GENOME, *FIXED, *RUN, "-ge", "200", "-mngs", "0", "-mxgs", "10M")
    log = text(rundir / "pipeline.log")
    assert "Min genome size set to 0 → 0 bp" in log
    assert "Pipeline completed at" in log and "Stopping at" not in log


def test_hard_breach_stop_is_logged_as_a_stop(rundir):
    # the burn-in is already above 50 kb and every step adds TEs
    run_printe(rundir, *GENOME, *FIXED, *RUN, "-ge", "300", "-mxgs", "50000")
    log = text(rundir / "pipeline.log")
    assert "(hard breach). Stopping at iteration 1." in log
    assert "Stopping at generation 100." in log
    assert log.index("Stopping at generation 100.") < log.index("Pipeline completed at")
    assert not (rundir / "gen200_final.fasta").exists()


@pytest.mark.parametrize("blocked", ["napkin_estimate.tsv", "napkin_check.tsv"])
def test_napkin_failures_are_reported(rundir, blocked):
    (rundir / blocked).mkdir()  # the step cannot write its table
    run_printe(rundir, *GENOME, *FIXED, *RUN, "-ge", "100", "-mxgs", "10M")
    step = blocked.split("_")[1].split(".")[0]
    assert f"WARNING: napkin {step} failed" in text(rundir / "pipeline.log")


def test_the_grid_command_line_runs(tmp_path, burnin_run):
    for sub in ("burnin", "lib", "search/run1"):
        (tmp_path / sub).mkdir(parents=True)
    shutil.copy(burnin_run / "burnin.fasta", tmp_path / "burnin" / "burnin.fasta")
    shutil.copy(burnin_run / "burnin.bed", tmp_path / "burnin" / "burnin.bed")
    shutil.copy(DATA / "tiny_TE.lib", tmp_path / "lib" / "lib_clean.fa")
    shutil.copy(DATA / "tiny_ratios.tsv", tmp_path / "lib" / "ratios.tsv")
    args = SimpleNamespace(
        printe_script=str(REPO / "PrinTE.sh"), bed="burnin/burnin.bed", fasta="burnin/burnin.fasta",
        ratios="lib/ratios.tsv", clean_lib="lib/lib_clean.fa", te_lib=None, stop_margin=0.0,
        mxgs=10_000_000, mngs=1_000, ge=200, st=100, mut=1e-5, tstv=1.0, threads=2)
    work = tmp_path / "search" / "run1"
    cmd = build_printe_cmd(("5e-6", "1e-6", 50, 1), args, work, tmp_path)
    for flag in ("--fasta", "--bed", "-F", "-mxgs", "-mngs", "--ex_LTR", "--clean_lib"):
        assert flag in cmd, flag
    proc = subprocess.run(cmd, cwd=work, capture_output=True, text=True, timeout=900, env=env_with())
    assert proc.returncode == 0, proc.stderr[-2000:] + text(work / "pipeline.error")[-2000:]
    log = text(work / "pipeline.log")
    assert "Pipeline completed at" in log and "Stopping at" not in log
    assert (work / "gen200_final.fasta").is_file() and (work / "napkin_check.tsv").is_file()
    # the starting genome is read, never rewritten
    assert md5(work / "../../burnin/burnin.bed") == md5(burnin_run / "burnin.bed")


def test_a_burnin_in_the_run_folder_can_start_phase_2(rundir, burnin_run):
    # how Nextflow's SIMULATE step stages the burn-in it hands to PrinTE
    for name in ("burnin.fasta", "burnin.bed"):
        shutil.copy(burnin_run / name, rundir / name)
    run_printe(rundir, "-f", "burnin.fasta", "-b", "burnin.bed", "-cl", "tiny_TE.lib",
               "-r", "tiny_ratios.tsv", *FIXED, *RUN, "-ge", "100")
    assert (rundir / "gen100_final.fasta").is_file()
    assert md5(rundir / "burnin.bed") == md5(burnin_run / "burnin.bed")


# --- compressed inputs -----------------------------------------------------------------

BURNIN_ONLY = ("--burnin_only", "-sz", "20kb", "-cn", "1", "-P", "4", "-itp", "10",
               "-cl", "tiny_TE.lib", "-r", "tiny_ratios.tsv", "-t", "1", "-s", "7")


def test_gzipped_input_is_decompressed_privately_and_removed(rundir):
    with gzip.open(rundir / "cds.fa.gz", "wb") as f:
        f.write((DATA / "tiny_cds.fa").read_bytes())
    (rundir / "cds.fa").write_text("a file of the user's that shares the name\n")
    before = {p.name for p in rundir.iterdir()}
    run_printe(rundir, *BURNIN_ONLY, "-c", "cds.fa.gz")
    assert (rundir / "cds.fa").read_text() == "a file of the user's that shares the name\n"
    assert (rundir / "burnin.fasta").is_file()
    new = {p.name for p in rundir.iterdir()} - before
    assert not [n for n in new if "tmp" in n], new


def test_a_corrupt_gzip_stops_the_run(rundir, burnin_run):
    # an older genome the run must not fall back to
    shutil.copy(burnin_run / "burnin.fasta", rundir / "burnin.fasta")
    shutil.copy(burnin_run / "burnin.bed", rundir / "burnin.bed")
    shutil.copy(burnin_run / "burnin.bed", rundir / "start.bed")
    (rundir / "start.fa.gz").write_bytes(b"\x1f\x8b\x08\x00not really gzip data")
    p = printe(rundir, "-f", "start.fa.gz", "-b", "start.bed", "-cl", "tiny_TE.lib",
               "-r", "tiny_ratios.tsv", *FIXED, *RUN, "-ge", "100")
    assert p.returncode != 0
    # the start is checked before any work, gzipped files as they are
    assert "Error: start.fa.gz: cannot decompress it" in p.stderr, p.out
    assert not (rundir / "pipeline.log").exists() and not (rundir / "gen100_final.fasta").exists()


# --- paths with spaces -----------------------------------------------------------------

@pytest.mark.parametrize("char", ["\t", "\n"], ids=["tab", "newline"])
def test_input_names_with_a_tab_or_a_newline_are_refused(rundir, char):
    name = f"my{char}lib.fa"
    shutil.copy(DATA / "tiny_TE.lib", rundir / name)
    p = printe(rundir, *[a if a != "tiny_TE.lib" else name for a in GENOME], *FIXED, *RUN, "-ge", "100")
    assert p.returncode != 0 and "--clean_lib" in p.out and "a tab or a newline" in p.out, p.out
    assert not (rundir / "pipeline.log").exists()


def test_paths_with_spaces(tmp_path):
    checkout = tmp_path / "check out"
    checkout.mkdir()
    for name in ("PrinTE.sh", "Makefile"):
        shutil.copy(REPO / name, checkout / name)
    shutil.copytree(REPO / "src", checkout / "src",
                    ignore=shutil.ignore_patterns("__pycache__", "*.egg-info"))
    run = tmp_path / "run dir"
    run.mkdir()
    for src, dst in (("tiny_TE.lib", "my lib.fa"), ("tiny_cds.fa", "my cds.fa"),
                     ("tiny_ratios.tsv", "my ratios.tsv")):
        shutil.copy(DATA / src, run / dst)
    cache = tmp_path / "ca che"
    env = env_with(PRINTE_CACHE=cache)
    env["PATH"] = os.pathsep.join(p for p in env["PATH"].split(os.pathsep)
                                  if not (Path(p) / "ltr_mutator").exists())
    before = sorted(p.name for p in checkout.iterdir())
    p = printe(run, "-sz", "60kb", "-cn", "2", "-P", "5", "-itp", "12",
               "-cl", "my lib.fa", "-c", "my cds.fa", "-r", "my ratios.tsv",
               *FIXED, *RUN, "-ge", "100", env=env, script=checkout / "PrinTE.sh")
    assert p.returncode == 0, p.out[-2000:] + text(run / "pipeline.error")[-2000:]
    assert (cache / "bin" / "ltr_mutator").is_file()
    command = re.search(r"^Command: (.*)$", text(run / "pipeline.log"), re.M).group(1)
    assert " -cl 'my lib.fa' " in command, command
    assert shlex.split(command)[-2:] == ["-ge", "100"]
    assert sorted(p.name for p in checkout.iterdir()) == before, "the build wrote into the checkout"
    assert (run / "gen100_final.fasta").is_file()


# --- post-processing -------------------------------------------------------------------

# Superfamily weights with LTR-RTs only: every TE of the burn-in and every insertion is one.
LTR_RATIOS = ("# class\tsuperfamily\tintact\tfragmented\ttransposition\n"
              "LTR\tCopia\t0.4\t0.4\tcopypaste\nLTR\tGypsy\t0.2\t0.2\tcopypaste\n"
              "LTR\tunknown\t0.4\t0.4\tcopypaste\n")
SUMMARY = ("percent_TE.pdf", "solo_intact.pdf", "stat_overall.tsv", "genome_size_plot.pdf")


def ltr_genome(rundir):
    """GENOME with LTR-RT weights only: every generation has intact LTR-RTs (over seeds
    1-10, generations 100 and 200 of the FIXED rates hold 6-19 and 23-38)."""
    (rundir / "ltr_ratios.tsv").write_text(LTR_RATIOS)
    return [a if a != "tiny_ratios.tsv" else "ltr_ratios.tsv" for a in GENOME]


def test_failed_postprocessing_fails_the_run_after_writing_everything(
        rundir, tmp_path_factory, built_mutator):
    env = env_with(PRINTE_CACHE=kmer2ltr_cache(tmp_path_factory, KMER2LTR_FAILS), PRINTE_MUTATOR=built_mutator)
    p = printe(rundir, *ltr_genome(rundir), *FIXED, *RUN, "-ge", "200", "--postproc", env=env)
    assert p.returncode != 0
    log, err = text(rundir / "pipeline.log"), text(rundir / "pipeline.error")
    assert "Pipeline completed at" in log and (rundir / "gen200_final.fasta").is_file()
    # Kmer2LTR fails for generation 200, and the steps after it still run: generation 0
    # is dated and fails too. With nothing dated, the density plot is skipped.
    assert err.count("Error: post-processing step failed (exit 1): python ") == 2, err[-2000:]
    assert "-o gen200_final_LTR.tsv" in err and "-o burnin_LTR.tsv" in err, err[-2000:]
    assert "No generation has dated LTR-RTs; all_LTR_density.pdf skipped." in log
    # the failing step's own message reaches pipeline.error and the terminal
    assert "failing on purpose" in err and "failing on purpose" in p.stderr
    for out in SUMMARY:
        assert (rundir / out).is_file(), out
    assert "Post-processing completed" not in log
    assert re.search(r"^Kmer2LTR: ", log, re.M)


def test_postprocessing_after_continue_keeps_generation_0(rundir, tmp_path_factory, built_mutator):
    genome = ltr_genome(rundir)  # every generation is dated
    env = env_with(PRINTE_CACHE=kmer2ltr_cache(tmp_path_factory, KMER2LTR_STUB), PRINTE_MUTATOR=built_mutator)
    run_printe(rundir, *genome, *FIXED, *RUN, "-ge", "100", env=env)
    run_printe(rundir, *genome, *FIXED, *RUN, "-ge", "200", "--continue", "--postproc", env=env)
    log = text(rundir / "pipeline.log")
    post = log.split("=== Summary tables and plots ===")[-1]
    for tool in ("plot_TE_frac", "plot_solo_intact", "stats_report"):
        line = summary_call(post, tool)
        assert "burnin.bed" in line, line
    for name in ("burnin_LTR.tsv", "gen200_final_LTR.tsv", "all_LTR_density.pdf"):
        assert (rundir / name).is_file(), name
    assert "has no intact LTR-RTs" not in log
    assert "Post-processing completed at" in log


def test_continue_and_postprocessing_use_only_this_runs_generations(
        rundir, tmp_path_factory, built_mutator):
    # Another run (seed 8) reached generation 300 in this folder. A fresh run (seed 7) then
    # stops at 100 and is extended to 200: it resumes after its own generation 100, not the
    # other run's 300, and post-processes and purges only its own generations.
    genome = ltr_genome(rundir)
    env = env_with(PRINTE_CACHE=kmer2ltr_cache(tmp_path_factory, KMER2LTR_STUB), PRINTE_MUTATOR=built_mutator)
    other = tuple("8" if a == "7" else a for a in RUN)
    run_printe(rundir, *genome, *FIXED, *other, "-ge", "300", env=env)
    run_printe(rundir, *genome, *FIXED, *RUN, "-ge", "100", env=env)
    run_printe(rundir, *genome, *FIXED, *RUN, "-ge", "200", "--continue", "--postproc", env=env)
    clean = fresh(tmp_path_factory.mktemp("clean") / "run")
    run_printe(clean, *ltr_genome(clean), *FIXED, *RUN, "-ge", "200", env=env)
    for name in ("gen100_final.fasta", "gen100_final.bed", "gen200_final.fasta", "gen200_final.bed"):
        assert md5(rundir / name) == md5(clean / name), name
    log = text(rundir / "pipeline.log")
    resumed = log.split("=== Resumed at ")[-1]
    assert re.search(r"^Not this run's completed generations .*: gen200_final\.fasta gen300_final\.fasta\.",
                     resumed, re.M)
    post = resumed.split("=== Summary tables and plots ===")[-1]
    for tool in ("plot_TE_frac", "plot_solo_intact", "stats_report", "genome_plot"):
        line = summary_call(post, tool)
        assert "gen200_final." in line and "gen300_final" not in line, line
    assert (rundir / "gen200_final_LTR.tsv").is_file()
    assert not (rundir / "gen300_final_LTR.tsv").exists()
    # printe-grid purge and harvest take the run's last generation from its state
    assert final_generation(rundir) == 200


def snapshot(d):
    return {p.name: md5(p) for p in d.iterdir() if p.is_file()}


def summary_call(log, tool):
    """The words the last summary of this log gave one of its tools (printe.util.summary runs
    them in one command, ' :: ' between one tool and the next)."""
    line = [ln for ln in log.splitlines() if ln.startswith("Running: python -m printe.util.summary ")][-1]
    calls = line.split("printe.util.summary ", 1)[1].split(" :: ")
    return next(c for c in calls if c.split()[0] == tool)


def postproc_only(rundir, factory, args):
    """--continue --postproc on a run already at -ge, with a mutator that cannot run: no step,
    legacy pass or mutator check may need it. Returns (process, the resumed log segment)."""
    env = env_with(PRINTE_CACHE=kmer2ltr_cache(factory, KMER2LTR_STUB),
                   PRINTE_MUTATOR=rundir / "no such mutator")
    log_before = text(rundir / "pipeline.log")
    p = printe(rundir, *args, "-ge", "100", "--continue", "--postproc", env=env)
    log = text(rundir / "pipeline.log")
    assert log.startswith(log_before)
    return p, log[len(log_before):]


def test_continue_postproc_on_a_finished_run_adds_only_the_postprocessing(
        rundir, tmp_path_factory, built_mutator):
    # a size bound, so the run also wrote its napkin tables and size trajectory
    args = (*ltr_genome(rundir), *FIXED, *RUN, "-mxgs", "1G")
    run_printe(rundir, *args, "-ge", "100", "--no_postproc", env=env_with(PRINTE_MUTATOR=built_mutator))
    before = snapshot(rundir)
    assert {"napkin_estimate.tsv", "napkin_check.tsv", "genome_size_trajectory.tsv"} <= set(before)
    p, resumed = postproc_only(rundir, tmp_path_factory, args)
    assert p.returncode == 0, p.out[-2000:] + text(rundir / "pipeline.error")[-2000:]
    assert resumed.startswith("=== Resumed at ") or "\n=== Resumed at " in resumed, resumed[:300]
    assert "Pipeline completed at" in resumed and "Post-processing completed at" in resumed
    assert run_status(rundir / "pipeline.log") == "completed"
    ran = commands(resumed)
    assert not [c for c in ran if re.search(r"ltr_mutator|nest_inserter|TE_exciser|te_classify", c)], ran
    for setup in ("Continuing from generation", "Backfilling genome size", "Back-of-napkin",
                  "Napkin check", "Hard-breach anchor", "TEs in the starting genome",
                  "Mutator binary OK", "Building ltr_mutator"):
        assert setup not in resumed, setup
    # the run's files are as they were (the logs grew); post-processing added its own
    after = snapshot(rundir)
    assert {n for n in before if after.get(n) != before[n]} == {"pipeline.log", "pipeline.error"}
    for name in (*SUMMARY, "burnin_LTR.tsv", "gen100_final_LTR.tsv", "all_LTR_density.pdf"):
        assert (rundir / name).is_file(), name


def test_continue_postproc_keeps_a_stopped_runs_status(rundir, tmp_path_factory, built_mutator):
    # The burn-in is already above 50 kb and the step adds TEs: a hard breach at the last
    # generation, so the run is at -ge and stopped early.
    from printe.grid.guided_search import parse_last_projection
    args = (*ltr_genome(rundir), *FIXED, *RUN, "-mxgs", "50000")
    run_printe(rundir, *args, "-ge", "100", "--no_postproc", env=env_with(PRINTE_MUTATOR=built_mutator))
    log = rundir / "pipeline.log"
    assert run_status(log) == "stopped_early"
    harvested = parse_last_projection(log)
    before = snapshot(rundir)
    p, resumed = postproc_only(rundir, tmp_path_factory, args)
    assert p.returncode == 0, p.out[-2000:] + text(rundir / "pipeline.error")[-2000:]
    # the new segment states the stop again, as the driver logged it, and no completion
    assert run_status(log) == "stopped_early"
    assert parse_last_projection(log) == harvested
    assert "Stopping at generation 100." in resumed.splitlines()
    assert "Pipeline completed at" not in resumed and "Post-processing completed at" in resumed
    after = snapshot(rundir)
    assert {n for n in before if after.get(n) != before[n]} == {"pipeline.log", "pipeline.error"}
    assert (rundir / "stat_overall.tsv").is_file() and (rundir / "burnin_LTR.tsv").is_file()


def test_continue_postproc_keeps_a_run_that_never_logged_its_end_unfinished(
        rundir, tmp_path_factory, built_mutator):
    # cut off after its last library was written, before it logged its end
    args = (*ltr_genome(rundir), *FIXED, *RUN)
    run_printe(rundir, *args, "-ge", "100", env=env_with(PRINTE_MUTATOR=built_mutator))
    log = rundir / "pipeline.log"
    log.write_text("".join(ln for ln in text(log).splitlines(True) if "Pipeline completed at" not in ln))
    assert run_status(log) == "running_or_failed"
    p, resumed = postproc_only(rundir, tmp_path_factory, args)
    assert p.returncode == 0, p.out[-2000:] + text(rundir / "pipeline.error")[-2000:]
    assert run_status(log) == "running_or_failed"
    assert "Post-processing completed at" in resumed and "Stopping at" not in resumed
    assert "never recorded how it ended" in resumed


def test_continue_postproc_on_an_earlier_printes_finished_run_runs_no_legacy_pass(
        rundir, tmp_path_factory, built_mutator):
    args = (*ltr_genome(rundir), *FIXED, *RUN)
    run_printe(rundir, *args, "-ge", "100", "--no_postproc", env=env_with(PRINTE_MUTATOR=built_mutator))
    # as an earlier PrinTE left it: six-column BEDs with a bare new_TE on a TE of its last
    # step, no run state, and no summary
    rows = [ln.split("\t")[:6] for ln in text(rundir / "gen100_final.bed").splitlines()]
    flagged = next(i for i, r in enumerate(rows) if "#" in r[3] and ";" not in r[3])
    (rundir / "gen100_final.bed").write_text("".join(
        "\t".join(r + (["new_TE"] if i == flagged else [])) + "\n" for i, r in enumerate(rows)))
    (rundir / "printe_state.tsv").unlink()
    before = snapshot(rundir)
    p, resumed = postproc_only(rundir, tmp_path_factory, args)
    assert p.returncode == 0, p.out[-2000:] + text(rundir / "pipeline.error")[-2000:]
    assert " -mode 4 " not in resumed and not (rundir / "gen100_newte.fa").exists()
    assert not (rundir / "printe_state.tsv").exists()
    after = snapshot(rundir)
    assert {n for n in before if after.get(n) != before[n]} == {"pipeline.log", "pipeline.error"}
    assert (rundir / "stat_overall.tsv").is_file()


@pytest.mark.parametrize("library", ["with_ltr_rts", "without_ltr_rts"])
def test_postprocessing_dates_only_generations_with_intact_ltr_rts(
        rundir, tmp_path_factory, built_mutator, library):
    # -F 0,1e-3: no insertions, and 3,000-5,000 deletions drawn in the first step for a
    # few TEs, so generation 100 has no TE left that is intact (seeds 1-10). The burn-in has
    # 3-4 intact LTR-RTs with LTR-RT weights, and none without LTR-RTs in the library.
    (rundir / "ltr_ratios.tsv").write_text(LTR_RATIOS)
    records = text(DATA / "tiny_TE.lib").split(">")[1:]
    (rundir / "no_ltr.lib").write_text("".join(">" + r for r in records if "#LTR/" not in r))
    lib, ratios = (("tiny_TE.lib", "ltr_ratios.tsv") if library == "with_ltr_rts"
                   else ("no_ltr.lib", "tiny_ratios.tsv"))
    env = env_with(PRINTE_CACHE=kmer2ltr_cache(tmp_path_factory, KMER2LTR_STUB), PRINTE_MUTATOR=built_mutator)
    run_printe(rundir, "-sz", "30kb", "-cn", "1", "-P", "5", "-itp", "20", "-cl", lib, "-c",
               "tiny_cds.fa", "-r", ratios, "-F", "0,1e-3", "-m", "1e-5", "-ge", "100", *RUN,
               "--postproc", env=env)
    log = text(rundir / "pipeline.log")
    assert "Generation 100 has no intact LTR-RTs; LTR dating skipped.\n" in log
    assert not (rundir / "gen100_final_LTR.tsv").exists()
    if library == "with_ltr_rts":
        assert (rundir / "burnin_LTR.tsv").is_file() and (rundir / "all_LTR_density.pdf").is_file()
    else:
        assert "Generation 0 has no intact LTR-RTs; LTR dating skipped.\n" in log
        assert "No generation has dated LTR-RTs; all_LTR_density.pdf skipped.\n" in log
    for out in SUMMARY:
        assert (rundir / out).is_file(), out
    assert "Post-processing completed at" in log
    assert unexpected_error_lines(text(rundir / "pipeline.error")) == []


# Stands in for a Kmer2LTR that dates no element: it leaves an empty table, as Kmer2LTR does.
KMER2LTR_DATES_NOTHING = 'import sys\na = sys.argv[1:]\nopen(a[a.index("-o") + 1], "w").close()\n'


def test_a_kmer2ltr_that_dates_nothing_skips_the_density_plot(
        rundir, tmp_path_factory, built_mutator):
    # an earlier post-processing's figure, which this run must not leave looking current
    (rundir / "all_LTR_density.pdf").write_text("an earlier run's figure\n")
    env = env_with(PRINTE_CACHE=kmer2ltr_cache(tmp_path_factory, KMER2LTR_DATES_NOTHING),
                   PRINTE_MUTATOR=built_mutator)
    run_printe(rundir, *ltr_genome(rundir), *FIXED, *RUN, "-ge", "100", "--postproc", env=env)
    log = text(rundir / "pipeline.log")
    assert "No generation has dated LTR-RTs; all_LTR_density.pdf skipped.\n" in log
    assert not (rundir / "all_LTR_density.pdf").exists()
    assert "Post-processing completed at" in log
    assert unexpected_error_lines(text(rundir / "pipeline.error")) == []


@pytest.mark.parametrize("tables", [{}, {"burnin_LTR.tsv": ""}], ids=["no_table", "empty_table"])
def test_ltr_dens_without_dated_ltr_rts_fails_in_one_line(tmp_path, tables):
    for name, body in tables.items():
        (tmp_path / name).write_text(body)
    p = subprocess.run([sys.executable, "-m", "printe.ltr_dens", "--model", "K2P", "--output",
                        "x.pdf", "--miu", "1e-5"], cwd=tmp_path, capture_output=True, text=True)
    assert p.returncode != 0
    assert p.stderr.startswith("Error: ") and p.stderr.count("\n") == 1, p.stderr
    assert not (tmp_path / "x.pdf").exists()


def test_the_density_plot_shows_only_this_runs_generations(rundir, tmp_path_factory, built_mutator):
    env = env_with(PRINTE_CACHE=kmer2ltr_cache(tmp_path_factory, KMER2LTR_STUB), PRINTE_MUTATOR=built_mutator)
    genome = ltr_genome(rundir)
    # run A dates generations 0, 100 and 200; a fresh run B in the same folder dates 0 and 100
    run_printe(rundir, *genome, *FIXED, *RUN, "-ge", "200", "-pgs", "3", "--postproc", env=env)
    a_tables = {n: md5(rundir / n) for n in ("burnin_LTR.tsv", "gen100_final_LTR.tsv",
                                              "gen200_final_LTR.tsv")}
    for f in rundir.glob("gen*_final.*"):
        f.unlink()
    run_printe(rundir, *genome, *FIXED, *RUN, "-ge", "100", "--postproc", env=env)
    log = text(rundir / "pipeline.log")
    assert "Density plot of the dated generations: gen100_final_LTR.tsv burnin_LTR.tsv\n" in log
    # an earlier run's tables are left alone
    assert md5(rundir / "gen200_final_LTR.tsv") == a_tables["gen200_final_LTR.tsv"]
    assert (rundir / "all_LTR_density.pdf").is_file()


def test_postprocessing_of_a_run_from_fasta_and_bed_uses_them_as_generation_0(
        tmp_path, tmp_path_factory, burnin_run, built_mutator):
    run = tmp_path / "run dir"
    run.mkdir()
    for name in ("tiny_TE.lib", "tiny_ratios.tsv"):
        shutil.copy(DATA / name, run / name)
    shutil.copy(burnin_run / "burnin.fasta", run / "start genome.fa")
    shutil.copy(burnin_run / "burnin.bed", run / "start genome.bed")
    env = env_with(PRINTE_CACHE=kmer2ltr_cache(tmp_path_factory, KMER2LTR_STUB), PRINTE_MUTATOR=built_mutator)
    lib = ("-cl", "tiny_TE.lib", "-r", "tiny_ratios.tsv")
    run_printe(run, "-f", "start genome.fa", "-b", "start genome.bed", *lib, *FIXED, *RUN,
               "-ge", "100", env=env)
    # resumed without --fasta/--bed: the run state names the starting genome
    p = printe(run, *lib, *FIXED, *RUN, "-ge", "200", "--continue", "--postproc", env=env)
    assert p.returncode == 0, p.out[-2000:]
    log = text(run / "pipeline.log").split("=== Resumed at ")[-1]
    assert "Pipeline completed at" in log
    for tool in ("plot_TE_frac", "plot_solo_intact", "stats_report"):
        line = summary_call(log, tool)
        assert r"start\ genome.bed" in line and "burnin.bed" not in line, line
    # generation 0 is dated from the starting genome, under the generation-0 label
    assert not (run / "burnin.fasta").exists()
    assert (run / "burnin_LTR.fasta").stat().st_size > 0
    assert (run / "burnin_LTR.tsv").is_file()


def test_a_start_named_like_a_generation_is_generation_0_in_postprocessing(
        tmp_path, tmp_path_factory, built_mutator):
    # another run's gen100_final.{fasta,bed} starts this run, whose own step writes gen100
    env = env_with(PRINTE_CACHE=kmer2ltr_cache(tmp_path_factory, KMER2LTR_STUB), PRINTE_MUTATOR=built_mutator)
    first = fresh(tmp_path / "first")
    run_printe(first, *ltr_genome(first), *FIXED, *RUN, "-ge", "100", env=env)
    run = fresh(tmp_path / "second")
    (run / "ltr_ratios.tsv").write_text(LTR_RATIOS)
    p = printe(run, "-f", first / "gen100_final.fasta", "-b", first / "gen100_final.bed", "-cl",
               "tiny_TE.lib", "-r", "ltr_ratios.tsv", *FIXED, *RUN, "-ge", "100", "--postproc", env=env)
    assert p.returncode == 0, p.out[-2000:] + text(run / "pipeline.error")[-2000:]
    log = text(run / "pipeline.log")
    assert "Post-processing completed at" in log
    # one column per generation: the start is generation 0, this run's step generation 100
    header = text(run / "stat_overall.tsv").splitlines()[0].split("\t")
    assert header == ["Category", "gen0000000_final_Count", "gen100_final_Count"], header
    # the start keeps its name in what the plots label it with
    for tool in ("plot_TE_frac", "plot_solo_intact", "stats_report"):
        line = summary_call(log, tool)
        assert "start_gen100_final.bed" in line, line
    for name in ("burnin_LTR.tsv", "gen100_final_LTR.tsv"):
        assert (run / name).is_file(), name
    assert md5(first / "gen100_final.bed") != md5(run / "gen100_final.bed")


# --- starting from --fasta/--bed -----------------------------------------------------------

def start_files(burnin_run, run, column7):
    """start.fa and start.bed from the burn-in; column7(row index, row) gives each row's
    seventh column, or None for a six-column row."""
    shutil.copy(burnin_run / "burnin.fasta", run / "start.fa")
    rows = [ln.split("\t")[:6] for ln in text(burnin_run / "burnin.bed").splitlines()]
    lines = []
    for i, r in enumerate(rows):
        c7 = column7(i, r)
        lines.append("\t".join(r + ([c7] if c7 is not None else [])))
    (run / "start.bed").write_text("\n".join(lines) + "\n")
    return rows


def read_fasta(path):
    out, name = {}, None
    for line in text(path).splitlines():
        if line.startswith(">"):
            name = line[1:].split()[0]
            out[name] = []
        else:
            out[name].append(line.strip())
    return {k: "".join(v) for k, v in out.items()}


def test_new_tes_flagged_by_an_earlier_printe_get_their_partial_mutation_first(rundir, burnin_run):
    # A BED from an earlier PrinTE: six columns, and a bare new_TE on the TEs of its last step.
    tes = [i for i, ln in enumerate(text(burnin_run / "burnin.bed").splitlines())
           if "#" in ln.split("\t")[3]]
    flagged = set(tes[:3])
    rows = start_files(burnin_run, rundir, lambda i, r: "new_TE" if i in flagged else None)
    bed_before = md5(rundir / "start.bed")
    run_printe(rundir, "-f", "start.fa", "-b", "start.bed", "-cl", "tiny_TE.lib", "-r",
               "tiny_ratios.tsv", "-F", "5e-6,1e-6", "-m", "1e-4", *RUN, "-ge", "100",
               "--keep_temps")
    log = text(rundir / "pipeline.log")
    partial = next(c for c in commands(log) if "-out_prefix gen0_newte" in c)
    assert re.search(r"-fasta start\.fa +-bed +start\.bed .* -mode 4 +-new_gen 0 .* -seed 7 ",
                     partial), partial
    assert re.search(r"^New TEs:  3$", text(rundir / "gen0_newte.txt"), re.M)
    # only the flagged TEs mutate, and the first step goes on from that genome
    before, after = read_fasta(rundir / "start.fa"), read_fasta(rundir / "gen0_newte.fa")
    spans = [(r[0], int(r[1]), int(r[2])) for i, r in enumerate(rows) if i in flagged]
    changed = [(c, k) for c in before for k, (a, b) in enumerate(zip(before[c], after[c])) if a != b]
    assert changed and all(any(c == sc and s <= k < e for sc, s, e in spans) for c, k in changed)
    first = commands(log.split("----- Generation 100 ")[1])
    assert " -fasta gen0_newte.fa " in first[0] and " -mode 0 " in first[0], first[0]
    # the first step reads the start as generation 0 of this run, in a copy; the user's BED
    # is left as it was
    assert " --bed gen0_start.bed " in first[1], first[1]
    assert md5(rundir / "start.bed") == bed_before
    for line in text(rundir / "gen0_start.bed").splitlines():
        cols = line.split("\t")
        assert len(cols) == 7 and re.fullmatch(r"e0\.\d+", cols[6]), line
    for line in text(rundir / "gen100_final.bed").splitlines():
        cols = line.split("\t")
        assert len(cols) == 7 and re.fullmatch(r"e\d+\.\d+", cols[6]), line


def test_a_gzipped_start_bed_is_read_like_the_plain_one(tmp_path, burnin_run):
    # the same legacy BED, plain and gzipped: both get the partial mutation of their flagged
    # TEs and give the same run
    tes = [i for i, ln in enumerate(text(burnin_run / "burnin.bed").splitlines())
           if "#" in ln.split("\t")[3]]
    flagged = set(tes[:3])
    runs = {}
    for kind in ("plain", "gz"):
        d = fresh(tmp_path / kind)
        start_files(burnin_run, d, lambda i, r: "new_TE" if i in flagged else None)
        bed = "start.bed"
        if kind == "gz":
            with gzip.open(d / "start.bed.gz", "wb") as f:
                f.write((d / "start.bed").read_bytes())
            (d / "start.bed").unlink()
            bed = "start.bed.gz"
        run_printe(d, "-f", "start.fa", "-b", bed, "-cl", "tiny_TE.lib", "-r", "tiny_ratios.tsv",
                   "-F", "5e-6,1e-6", "-m", "1e-4", *RUN, "-ge", "100")
        assert re.search(r"^New TEs:  3$", text(d / "gen0_newte.txt"), re.M), kind
        runs[kind] = d
    for name in ("gen100_final.fasta", "gen100_final.bed", "gen100_final.lib"):
        assert md5(runs["plain"] / name) == md5(runs["gz"] / name), name
    assert re.search(r"^start_bed\tstart\.bed\.gz$", text(runs["gz"] / "printe_state.tsv"), re.M)


def test_a_malformed_start_bed_is_refused_before_any_work(rundir, burnin_run):
    # a legacy BED, so the partial-mutation pass would run first, with one row whose start
    # is past its end
    def column7(i, r):
        if i == 2:
            r[1], r[2] = r[2], r[1]
        return "new_TE" if i == 0 else None
    start_files(burnin_run, rundir, column7)
    (rundir / "my start.bed").write_bytes((rundir / "start.bed").read_bytes())
    p = printe(rundir, "-f", "start.fa", "-b", "my start.bed", "-cl", "tiny_TE.lib", "-r",
               "tiny_ratios.tsv", *FIXED, *RUN, "-ge", "100")
    assert p.returncode != 0
    assert "my start.bed:3: need 0 <= start < end" in p.stderr, p.out[-1500:]
    # refused before the logs, like any mistake on the command line
    assert not (rundir / "pipeline.log").exists() and not list(rundir.glob("gen0_*"))


def test_a_later_generation_of_an_earlier_run_starts_a_new_run_at_generation_0(tmp_path):
    # The output of an earlier run, whose last step gave its new TEs e300.<K>, starts a run
    # whose first step is generation 300 too.
    earlier, again = fresh(tmp_path / "earlier"), fresh(tmp_path / "again")
    run_printe(earlier, *GENOME, "-F", "5e-6,1e-6", "-m", "1e-5", "-ge", "300", "-st", "300",
               "-t", "1", "-s", "5")
    assert re.search(r"\te300\.\d+$", text(earlier / "gen300_final.bed"), re.M)
    run_printe(again, "-f", earlier / "gen300_final.fasta", "-b", earlier / "gen300_final.bed",
               "-cl", "tiny_TE.lib", "-r", "tiny_ratios.tsv", "-F", "5e-6,1e-6", "-m", "1e-5",
               "-ge", "300", "-st", "300", "-t", "1", "-s", "5", "--keep_temps")
    assert (again / "gen300_final.fasta").is_file()
    eids = {ln.split("\t")[6] for ln in text(again / "gen0_start.bed").splitlines()}
    assert eids and all(re.fullmatch(r"e0\.\d+", e) for e in eids), sorted(eids)[-5:]


def test_an_empty_library_does_not_stop_the_run(rundir):
    # Every TE within 100 kb of a gene disrupts it and -dr 1 deletes far more TEs than there
    # are (650-5,100 drawn a step over seeds 1-10), so no step leaves an intact TE; born TEs,
    # copied from the clean library, still arrive in every step (expected 10-20).
    run_printe(rundir, "-sz", "30kb", "-cn", "1", "-P", "10", "-pb", "100000", "-itp", "15",
               "-cl", "tiny_TE.lib", "-c", "tiny_cds.fa", "-r", "tiny_ratios.tsv", "-ir", "1e-2",
               "-dr", "1", "-br", "5e-2", "-m", "1e-5", *RUN, "-ge", "200")
    log = text(rundir / "pipeline.log")
    for gen in (100, 200):
        assert f"Library for generation {gen} is empty\n" in log
        assert (rundir / f"gen{gen}_final.fasta").is_file()
    second = log.split("----- Generation 200 ")[1]
    assert int(re.search(r"^Number of born TEs to insert: (\d+)", second, re.M).group(1)) > 0
    assert "Pipeline completed at" in log


# --- the burn-in alone -----------------------------------------------------------------

def test_burnin_only_needs_no_mutator_and_leaves_no_scratch_files(rundir, tmp_path):
    nowhere = tmp_path / "no mutator here"
    nowhere.mkdir(mode=0o500)  # nothing can be built here either
    env = env_with(PRINTE_MUTATOR=nowhere / "ltr_mutator", PRINTE_CACHE=tmp_path / "cache")
    env["PATH"] = os.pathsep.join(p for p in env["PATH"].split(os.pathsep)
                                  if not (Path(p) / "ltr_mutator").exists())
    try:
        p = printe(rundir, *BURNIN_ONLY, "-c", "tiny_cds.fa", env=env)
    finally:
        nowhere.chmod(0o700)
    assert p.returncode == 0, p.out[-2000:]
    assert (rundir / "burnin.fasta").is_file()
    log = text(rundir / "pipeline.log")
    assert not re.search(r"^(ltr_mutator: |Mutator |Building ltr_mutator)", log, re.M), log
    assert not (tmp_path / "cache").exists()
    # a full run removes the burn-in's scratch files after its first step
    assert sorted(f.name for f in rundir.glob("backbone.*")) == []


@pytest.mark.skipif(shutil.which("blastn") is None, reason="library processing needs blastn")
def test_a_burnin_only_run_from_a_raw_library_removes_lib_fa_like_a_full_run(rundir):
    run_printe(rundir, "--burnin_only", "-sz", "20kb", "-cn", "1", "-P", "4", "-itp", "10",
               "-i", "tiny_TE.lib", "-c", "tiny_cds.fa", "-r", "tiny_ratios.tsv", "-t", "1", "-s", "7")
    assert (rundir / "lib_clean.fa").is_file() and (rundir / "burnin.fasta").is_file()
    assert not (rundir / "lib.fa").exists()


def test_the_help_says_what_the_variable_rates_count():
    out = subprocess.run(["bash", str(REPO / "PrinTE.sh"), "-h"], capture_output=True,
                         text=True, check=True).stdout
    assert "per intact TE" not in out and "per-TE rates" not in out
    assert re.search(r"-dr, +--delete_rate RATE .*disrupted-gene weight", out), out
    assert re.search(r"-ir, +--insert_rate RATE .*intact copy-and-paste TE", out), out


# --- what the terminal shows, and the summary every run ends with ----------------------------

SUMMARY_FILES = ("stat_overall.tsv", "stat_intact.tsv", "stat_frag.tsv", "percent_TE.pdf",
                 "percent_TE_pies.pdf", "solo_intact.pdf", "grouped_line_plot.pdf", "genome_size_plot.pdf")


def test_a_run_shows_its_milestones_and_ends_with_the_counts(rundir):
    p = printe(rundir, *GENOME, *FIXED, *RUN, "-ge", "200")
    assert p.returncode == 0, p.out
    lines = p.stdout.splitlines()
    for said in ("=== Phase 1: Burn-in ===", "=== Phase 2: Looping Generations ===",
                 "----- Generation 100 using seed ", "----- Generation 200 using seed ",
                 "Pipeline completed at ", "=== Summary tables and plots ==="):
        assert sum(ln.startswith(said) for ln in lines) == 1, (said, p.stdout)
    assert "Running:" not in p.stdout and len(lines) < 20, p.stdout
    # the counts of the starting genome and of the last generation, as stat_overall.tsv has them
    rows = [ln.split("\t") for ln in text(rundir / "stat_overall.tsv").splitlines()]
    shown = lines[lines.index("=== Summary tables and plots ===") + 1:]
    assert shown[0].split() == ["generation", "0", "generation", "200"]
    assert len(rows) == 6
    for row, line in zip(rows[1:], shown[1:]):
        assert line.split() == [*row[0].split(), row[1], row[-1]], line
    assert lines[-1].startswith("Summary written at ")
    for name in SUMMARY_FILES:
        assert (rundir / name).stat().st_size > 0, name
    assert not (rundir / "all_LTR_density.pdf").exists()  # dating LTR-RTs takes --postproc
    # the log holds what the terminal leaves out, and everything the terminal showed
    log = text(rundir / "pipeline.log")
    assert len(commands(log)) > 10
    assert all(ln in log for ln in lines)
    assert unexpected_error_lines(text(rundir / "pipeline.error")) == []


def test_verbose_shows_every_steps_command(rundir):
    p = printe(rundir, *GENOME, *FIXED, *RUN, "-ge", "100", "--verbose")
    assert p.returncode == 0, p.out
    assert commands(p.stdout) == commands(text(rundir / "pipeline.log"))
    assert len(commands(p.stdout)) > 8


def test_no_postproc_writes_no_tables_or_plots(rundir):
    p = printe(rundir, *GENOME, *FIXED, *RUN, "-ge", "100", "--no_postproc")
    assert p.returncode == 0, p.out
    assert p.stdout.splitlines()[-1] == "Skipping the summary tables and plots (--no_postproc)."
    assert not [name for name in SUMMARY_FILES if (rundir / name).exists()]
    assert (rundir / "gen100_final.fasta").is_file()


def test_continue_writes_the_summary_a_finished_run_lacks(rundir):
    run_printe(rundir, *GENOME, *FIXED, *RUN, "-ge", "200", "--no_postproc")
    genome = md5(rundir / "gen200_final.fasta")
    p = printe(rundir, *RUN, "-ge", "200", "--continue", "--no_postproc")
    assert p.returncode == 0 and "nothing to do" in p.stdout, p.out
    assert not (rundir / "stat_overall.tsv").exists()

    p = printe(rundir, *RUN, "-ge", "200", "--continue")
    assert p.returncode == 0, p.out
    assert "=== The run is already at generation 200: summary only ===" in p.stdout
    assert p.stdout.splitlines()[-1].startswith("Summary written at ")
    assert "----- Generation" not in p.stdout  # no step ran
    for name in SUMMARY_FILES:
        assert (rundir / name).stat().st_size > 0, name
    assert md5(rundir / "gen200_final.fasta") == genome
    assert run_status(rundir / "pipeline.log") == "completed"

    p = printe(rundir, *RUN, "-ge", "200", "--continue")
    assert p.returncode == 0 and "nothing to do" in p.stdout, p.out


def test_a_failed_summary_fails_the_run_and_says_the_genomes_are_complete(tmp_path, built_mutator):
    checkout = tmp_path / "checkout"
    checkout.mkdir()
    shutil.copy(REPO / "PrinTE.sh", checkout / "PrinTE.sh")
    shutil.copytree(REPO / "src", checkout / "src",
                    ignore=shutil.ignore_patterns("__pycache__", "*.egg-info"))
    (checkout / "src" / "printe" / "util" / "plot_solo_intact.py").write_text(
        "def main():\n    raise RuntimeError('plot_solo_intact stand-in: failing on purpose')\n")
    run = fresh(tmp_path / "run")
    p = printe(run, *GENOME, *FIXED, *RUN, "-ge", "100", env=env_with(PRINTE_MUTATOR=built_mutator),
               script=checkout / "PrinTE.sh")
    assert p.returncode == 1, p.out
    assert "The genomes are complete, but the summary failed; see pipeline.error." in p.stdout
    assert "plot_solo_intact stand-in: failing on purpose" in text(run / "pipeline.error")
    assert "Error: plot_solo_intact failed." in p.stderr
    # the tools after the one that failed still ran, and the counts are still shown
    assert (run / "stat_overall.tsv").is_file() and (run / "genome_size_plot.pdf").is_file()
    assert any(ln.startswith("Intact TE") for ln in p.stdout.splitlines())
    assert (run / "gen100_final.fasta").is_file() and (run / "gen100_final.lib").is_file()


# --- the processed TE library: kept by --continue, and the bundled one never aligned again ---

RAW_LIB = ("-sz", "60kb", "-cn", "2", "-P", "5", "-itp", "12", "-ftp", "5",
           "-i", "tiny_TE.lib", "-c", "tiny_cds.fa", "-r", "tiny_ratios.tsv")


def resumed_log(rundir):
    return text(rundir / "pipeline.log").split("=== Resumed at ")[-1]


@pytest.mark.skipif(shutil.which("blastn") is None, reason="library processing needs blastn")
def test_continue_keeps_the_processed_library_while_it_and_the_library_are_unchanged(tmp_path):
    run = fresh(tmp_path / "run")
    run_printe(run, *RAW_LIB, *FIXED, *RUN, "-ge", "100", "--no_postproc")
    assert re.search(r"^library\t[0-9a-f]{64} ex_LTR=0 [0-9a-f]{64}$", text(run / "printe_state.tsv"), re.M)
    clean = md5(run / "lib_clean.fa")

    run_printe(run, *RUN, "-ge", "200", "--no_postproc", "--continue")
    assert "=== Skipping TE Library Processing; lib_clean.fa is the run's ===" in resumed_log(run)
    assert "printe.seq_divergence" not in resumed_log(run)
    assert re.search(r"^library\t", text(run / "printe_state.tsv"), re.M)  # kept for the next one
    straight = fresh(tmp_path / "straight")
    run_printe(straight, *RAW_LIB, *FIXED, *RUN, "-ge", "200", "--no_postproc")
    for name in ("gen200_final.fasta", "gen200_final.bed", "gen200_final.lib", "pipeline.report"):
        assert md5(run / name) == md5(straight / name), name

    # a lib_clean.fa that is no longer what the run made (cut short, edited) is made again
    with open(run / "lib_clean.fa", "a") as f:
        f.write(">half a rec")
    run_printe(run, *RUN, "-ge", "300", "--no_postproc", "--continue")
    assert "=== TE Library Processing ===" in resumed_log(run)
    assert md5(run / "lib_clean.fa") == clean

    # and so is the library after its file changed
    with open(run / "tiny_TE.lib", "a") as f:
        f.write(">extra#DNA/Helitron\n" + "ACGTTGCA" * 40 + "\n")
    run_printe(run, *RUN, "-ge", "400", "--no_postproc", "--continue")
    assert "=== TE Library Processing ===" in resumed_log(run)
    assert md5(run / "lib_clean.fa") != clean


def test_a_run_with_the_bundled_library_reads_its_saved_alignments(rundir):
    """The bundled library's LTR-RTs are not aligned again: blastn's output for them ships
    in data/ (data/README.md), and the library comes out as blastn would give it."""
    bare = rundir / "bin"
    bare.mkdir()
    for tool in ("bash", "python", "gunzip", "gzip", "awk", "sed", "grep", "cat", "tr", "wc", "tail",
                 "head", "mktemp", "rm", "mv", "cp", "ln", "date", "uname", "dirname", "basename",
                 "mkdir", "tee", "sort", "cut", "ls", "env", "ps", "sleep", "id", "hostname", "kill"):
        found = shutil.which(tool)
        if found:
            os.symlink(found, bare / tool)
    p = printe(rundir, "--burnin_only", "-sz", "200kb", "-cn", "1", "-P", "4", "-itp", "10",
               "-c", "tiny_cds.fa", "-t", "1", env=env_with(PATH=bare))  # no blastn anywhere
    assert p.returncode == 0, p.out
    log = text(rundir / "pipeline.log")
    assert re.search(r"^Alignments of these \d+ LTR-RTs read from .*alignments\.gz; blastn not run\.$", log, re.M)
    assert (rundir / "lib_clean.fa").stat().st_size > 1_000_000
