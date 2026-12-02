"""PrinTE.sh refuses what it cannot run before any work, and says so in one line: a starting
genome (--fasta/--bed) whose BED does not fit its FASTA or has overlapping rows, a seed the
mutator cannot take, and a --continue with nothing left to run. Away from its package, it says
how to install PrinTE. None of these runs mutates anything, so each takes a moment."""

import os
import re
import shutil
import subprocess
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[2]
DATA = REPO / "tests" / "data"
FIXTURES = ("tiny_TE.lib", "tiny_cds.fa", "tiny_ratios.tsv")
# Passes PrinTE's probe of the mutator and mutates nothing, so a run that gets past the
# checks stops at its first step.
API3_STUB = '#!/bin/sh\n[ "$1" = -version ] && echo "ltr_mutator api 3"\nexit 0\n'


@pytest.fixture
def rundir(tmp_path):
    d = tmp_path / "run"
    d.mkdir()
    for name in FIXTURES:
        shutil.copy(DATA / name, d / name)
    stub = tmp_path / "stub" / "ltr_mutator"
    stub.parent.mkdir()
    stub.write_text(API3_STUB)
    stub.chmod(0o755)
    return d


def printe(cwd, *args):
    e = {k: v for k, v in os.environ.items() if k not in ("PRINTE_CACHE", "PRINTE_MUTATOR_DIR")}
    e["PRINTE_MUTATOR"] = str(cwd.parent / "stub" / "ltr_mutator")
    p = subprocess.run(["bash", str(REPO / "PrinTE.sh"), *map(str, args)], cwd=cwd,
                       capture_output=True, text=True, timeout=300, env=e)
    p.out = p.stdout + p.stderr
    return p


def commands(log):
    return [ln[len("Running: "):] for ln in log.splitlines() if ln.startswith("Running: ")]


# --- the starting genome --------------------------------------------------------------------

# chr1 is 300 bp, chr2 200 bp. BED: 0-based, half-open.
FASTA = ">chr1\n" + "ACGT" * 75 + "\n>chr2\n" + "TTGCA" * 40 + "\n"
GOOD = [
    "chr1\t10\t40\tgene1\tNA\t+",
    "chr1\t60\t160\tCopia1#LTR/Copia~LTRlen:20\tACGTA\t+",
    "chr1\t200\t250\thAT1#DNA/hAT\tTTAGCTAG\t-",
    "chr2\t20\t180\tgene2\tNA\t-",
]
BAD = {
    # line 3 runs into line 4
    "overlap": (GOOD[:2] + ["chr1\t165\t205\tMu1#DNA/MULE\tNA\t+"] + GOOD[2:],
                "start.bed:4: chr1:200-250 hAT1#DNA/hAT overlaps chr1:165-205 Mu1#DNA/MULE (line 3)"),
    # an intronic TE written inside its gene
    "gene_contains_te": (GOOD + ["chr2\t50\t90\tinner#DNA/Helitron\tNA\t+"],
                         "start.bed:5: chr2:50-90 inner#DNA/Helitron overlaps chr2:20-180 gene2 (line 4)"),
    "chromosome_not_in_fasta": (["chrX" + GOOD[0][4:]] + GOOD[1:],
                                "start.bed:1: chromosome 'chrX' is not in start.fa (chr1, chr2)"),
    "past_the_end": (GOOD[:3] + ["chr2\t20\t201\tgene2\tNA\t-"],
                     "start.bed:4: chr2:20-201 runs past the end of chr2 (200 bp in start.fa)"),
}
START = ("-f", "start.fa", "-b", "start.bed", "-cl", "tiny_TE.lib", "-r", "tiny_ratios.tsv",
         "-F", "5e-6,1e-6", "-m", "1e-5", "-ge", "100", "-st", "100", "-t", "1", "-s", "7")


@pytest.mark.parametrize("case", sorted(BAD))
def test_a_start_bed_that_does_not_fit_is_refused_before_any_work(rundir, case):
    rows, message = BAD[case]
    (rundir / "start.fa").write_text(FASTA)
    (rundir / "start.bed").write_text("\n".join(rows) + "\n")
    (rundir / "pipeline.log").write_text("an earlier run's log\n")
    (rundir / "pipeline.error").write_text("an earlier run's errors\n")
    before = {p.name: p.read_bytes() for p in rundir.iterdir()}
    p = printe(rundir, *START)
    assert p.returncode == 1, p.out
    errors = [ln for ln in p.stderr.splitlines() if ln.startswith("Error")]
    assert len(errors) == 1 and errors[0].startswith(f"Error: {message}"), p.out
    # nothing ran but the check: no mutator probe, no legacy pass, no step
    assert commands(p.stdout) == ["python -m printe.te_classify check --bed start.bed --fasta start.fa "
                                  "--ratios tiny_ratios.tsv"]
    # it is reported as a mistake on the command line is: the folder, logs included, is as it was
    assert {p.name: p.read_bytes() for p in rundir.iterdir()} == before


def test_an_overlap_names_how_to_write_a_feature_inside_another(rundir):
    rows, _message = BAD["gene_contains_te"]
    (rundir / "start.fa").write_text(FASTA)
    (rundir / "start.bed").write_text("\n".join(rows) + "\n")
    p = printe(rundir, *START)
    assert "a TE inside a gene as a gene row before the TE and one after it" in p.stderr, p.out


def test_the_same_start_written_as_pieces_passes_the_check(rundir):
    # the TE inside gene2 written as PrinTE writes a nesting: gene2 in two pieces around it
    rows = GOOD[:3] + ["chr2\t20\t50\tgene2\tNA\t-", "chr2\t50\t90\tinner#DNA/Helitron\tNA\t+",
                       "chr2\t90\t180\tgene2\tNA\t-"]
    (rundir / "start.fa").write_text(FASTA)
    (rundir / "start.bed").write_text("\n".join(rows) + "\n")
    p = printe(rundir, *START)
    log = (rundir / "pipeline.log").read_text()
    assert "start.bed: 6 rows, on 2 sequences of start.fa, none overlapping" in log, p.out
    # past the check: the run went on to the mutator probe and the steps
    assert "Mutator binary OK" in log, p.out


# --- the seed -------------------------------------------------------------------------------

TINY = ("-sz", "20kb", "-cn", "1", "-P", "4", "-itp", "10", "-cl", "tiny_TE.lib", "-c", "tiny_cds.fa",
        "-r", "tiny_ratios.tsv", "-t", "1")


def test_a_seed_the_mutator_cannot_take_is_refused_in_one_line(rundir):
    p = printe(rundir, *TINY, "-ge", "100", "-st", "100", "-s", str(2**64))
    assert p.returncode == 1
    assert p.out.count("\n") == 1 and "below 2^64" in p.out, p.out
    assert not (rundir / "pipeline.log").exists()
    # the largest seed it takes passes this check (and fails the next, -ge/-st missing)
    for seed in (str(2**64 - 1), "00" + str(2**64 - 1)):
        p = printe(rundir, *TINY, "-s", seed)
        assert "2^64" not in p.out and "give -ge" in p.out, p.out


# --- --continue with nothing left to run ------------------------------------------------------

STATE = ("# PrinTE run state, read by --continue\nformat\t1\nversion\t1.0.4\nmaster_seed\t7\n"
         "step\t100\nbirth_N0\t12\nstart_fasta\tburnin.fasta\nstart_bed\tburnin.bed\n")
LOG = "Pipeline started at Mon\nPipeline completed at Mon\n"
RESUME = ("-cl", "tiny_TE.lib", "-r", "tiny_ratios.tsv", "-st", "100", "-s", "7", "--continue")


@pytest.fixture
def finished(rundir):
    """A folder as a run that completed generations 100 and 200 leaves it, its summary
    written; the last BED flags a new TE as an earlier PrinTE did, which --continue would
    mutate first."""
    for gen in (100, 200):
        (rundir / f"gen{gen}_final.fasta").write_text(">chr1\nACGTACGTAC\n")
        (rundir / f"gen{gen}_final.bed").write_text("chr1\t2\t6\tx#DNA/hAT\tNA\t+\tnew_TE\n")
        (rundir / f"gen{gen}_final.lib").write_text(">x#DNA/hAT\nACGT\n")
    (rundir / "printe_state.tsv").write_text(STATE)
    (rundir / "stat_overall.tsv").write_text("Category\tgen100_final_Count\tgen200_final_Count\n")
    (rundir / "pipeline.log").write_text(LOG)
    (rundir / "pipeline.error").write_text(LOG.splitlines()[0] + "\n")
    return rundir


def snapshot(d):
    return {p.name: p.read_bytes() for p in d.iterdir()}


def test_continue_at_the_last_generation_has_nothing_to_do(finished):
    before = snapshot(finished)
    p = printe(finished, *RESUME, "-ge", "200")
    assert p.returncode == 0, p.out
    assert p.out == "--continue: the run is already at generation 200; nothing to do.\n", p.out
    # no banner, no legacy pass, no temporary folder: the folder is as it was
    assert snapshot(finished) == before


def test_no_postproc_has_nothing_to_do_on_a_finished_run_without_a_summary(finished):
    (finished / "stat_overall.tsv").unlink()
    before = snapshot(finished)
    p = printe(finished, *RESUME, "-ge", "200", "--no_postproc")
    assert p.returncode == 0, p.out
    assert p.out == "--continue: the run is already at generation 200; nothing to do.\n", p.out
    assert snapshot(finished) == before


def test_nothing_to_do_needs_nothing_a_resumed_step_reads(finished):
    # a folder of an earlier PrinTE, without the run state or the burn-in that would give N0
    (finished / "printe_state.tsv").unlink()
    before = snapshot(finished)
    p = printe(finished, *RESUME, "-ge", "200")
    assert p.returncode == 0 and "nothing to do" in p.out and p.out.count("\n") == 1, p.out
    assert snapshot(finished) == before


@pytest.mark.parametrize("extra", [(), ("--postproc",)], ids=["plain", "postproc"])
def test_continue_below_the_last_generation_is_refused_in_one_line(finished, extra):
    before = snapshot(finished)
    p = printe(finished, *RESUME, *extra, "-ge", "100")
    assert p.returncode == 1
    assert p.out.count("\n") == 1, p.out
    assert re.search(r"^Error: --continue: .*generation 200.*-ge 100", p.out), p.out
    assert snapshot(finished) == before


# --- PrinTE.sh without its package ------------------------------------------------------------

def test_a_script_without_its_package_says_how_to_install_it(tmp_path):
    # PrinTE.sh copied away from its checkout, with a python that sees no installed printe
    lone = tmp_path / "lone"
    lone.mkdir()
    shutil.copy(REPO / "PrinTE.sh", lone / "PrinTE.sh")
    shim = tmp_path / "shim"
    shim.mkdir()
    (shim / "python").write_text(f'#!/bin/sh\nexec "{shutil.which("python")}" -S "$@"\n')
    (shim / "python").chmod(0o755)
    env = {k: v for k, v in os.environ.items() if k != "PYTHONPATH"}
    env["PATH"] = f"{shim}{os.pathsep}{env['PATH']}"
    p = subprocess.run(["bash", str(lone / "PrinTE.sh"), "--version"], cwd=tmp_path,
                       capture_output=True, text=True, env=env)
    assert p.returncode == 1
    assert "cannot import the printe package" in p.stderr, p.stderr
    assert "pip install printe" not in p.stderr
    for step in ("git clone https://github.com/cwb14/PrinTE.git", "mamba env create -f environment.yml",
                 "pip install -e ."):
        assert step in p.stderr, p.stderr
