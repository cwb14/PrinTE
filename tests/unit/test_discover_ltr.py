"""scripts/discover_ltr.sh annotates every completed run of a search, skips runs that
stopped early or have not finished, and names each table as docs/grid-search.md tells the
scorer to read it."""

import os
import re
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[2]
SCRIPT = ROOT / "scripts" / "discover_ltr.sh"
RUN = "insertion_rates_{}e-11_deletion_rates_1e-12_solo_ratio_50_length_bias_1"

# Stands in for LTR_peel: writes the table LTR_peel would write for --out_prefix
FAKE_LTR_PEEL = """#!/usr/bin/env bash
while (( $# )); do
  case $1 in --out_prefix) prefix=$2; shift 2 ;; --genome) genome=$2; shift 2 ;; --proteins) proteins=$2; shift 2 ;; *) shift ;; esac
done
[[ -s $genome ]] || { echo "fake ltr_peel: no genome $genome" >&2; exit 1; }
[[ -s $proteins ]] || { echo "fake ltr_peel: no proteins $proteins" >&2; exit 1; }
printf '#seq_id\\tp_dist\\nc1:1-10\\t0.01\\n' > "${prefix}_depth0_clean_ltr.tsv"
"""

DONE = "Pipeline completed at Thu Nov 19 09:00:00 2026\n"

linux_only = pytest.mark.skipif(sys.platform != "linux",
                                reason="discover_ltr.sh drives LTR_peel, which runs on Linux")


def _run_dir(search, i, log, fastas=("gen5400000", "gen2700000")):
    d = search / RUN.format(i)
    d.mkdir(parents=True)
    (d / "pipeline.log").write_text(log)
    for g in fastas:
        (d / f"{g}_final.fasta").write_text(">c1\nACGT\n")
    return d


def _search(tmp_path):
    """Runs 1 and 3 completed; 2 has no genome yet; 4 stopped early (and still prints the
    completion line); 5 is still running; 6 stopped early, then was resumed and completed;
    7 completed, then was resumed and stopped early."""
    s = tmp_path / "search"
    _run_dir(s, 1, "Projection ...\n" + DONE)
    _run_dir(s, 2, "Projection ...\n", fastas=())
    _run_dir(s, 3, "Projection ...\n" + DONE)
    _run_dir(s, 4, "Stopping at generation 2700000\n" + DONE, fastas=("gen2700000",))
    _run_dir(s, 5, "Projection ...\n", fastas=("gen2700000",))
    _run_dir(s, 6, "Stopping at generation 2700000\n" + DONE + "=== Resumed ===\n" + DONE)
    _run_dir(s, 7, "Projection ...\n" + DONE + "=== Resumed ===\nStopping at generation 1\n" + DONE)
    _run_dir(s, 8, "Empirical PI lower bound (5 bp) exceeds maximum (4 bp).\n"
                   "Confidently above target (hard breach). Stopping at iteration 3.\n" + DONE,
             fastas=("gen2700000",))
    (s / "slurm_grid").mkdir()                      # the launcher's folder: not a run
    (s / "slurm_grid" / "combos.tsv").write_text("ins\tdel\tsr\tk\n")
    return s


def _discover(tmp_path, search, proteins_arg=None, **extra):
    fake = tmp_path / "ltr_peel"
    fake.write_text(FAKE_LTR_PEEL)
    fake.chmod(0o755)
    proteins = tmp_path / "prot.fa.gz"
    proteins.write_bytes(b"MKV\n")
    env = {**os.environ, "LTR_PEEL": str(fake), "THREADS": "1", **extra,
           "PROTEINS": proteins_arg or str(proteins)}
    env.pop("LTR_PEEL_SIF", None)
    return subprocess.run(["bash", str(SCRIPT)], cwd=search, env=env, capture_output=True, text=True)


def _tables(search):
    return sorted(p.relative_to(search).as_posix() for p in search.rglob("*_depth0_clean_ltr.tsv"))


@linux_only
def test_annotates_completed_runs_and_says_why_it_skips_the_others(tmp_path):
    search = _search(tmp_path)
    r = _discover(tmp_path, search)
    assert r.returncode == 0, r.stdout + r.stderr
    assert _tables(search) == [f"{RUN.format(i)}/gen5400000_depth0_clean_ltr.tsv" for i in (1, 3, 6)]
    assert f"{RUN.format(2)}/: not finished (running or failed), skipping." in r.stdout
    assert f"{RUN.format(4)}/: stopped early, skipping." in r.stdout
    assert f"{RUN.format(5)}/: not finished (running or failed), skipping." in r.stdout
    assert f"{RUN.format(7)}/: stopped early, skipping." in r.stdout
    assert f"{RUN.format(8)}/: stopped early, skipping." in r.stdout     # hard-breach stop
    assert "slurm_grid" not in r.stdout
    again = _discover(tmp_path, search)              # a rerun skips what is done
    assert again.returncode == 0 and again.stdout.count("already annotated") == 3


@linux_only
def test_run_with_a_genome_but_no_log_is_not_annotated(tmp_path):
    search = tmp_path / "search"
    _run_dir(search, 1, "Projection ...\n" + DONE)
    no_log = _run_dir(search, 2, "")
    (no_log / "pipeline.log").unlink()
    r = _discover(tmp_path, search)
    assert r.returncode == 0, r.stdout + r.stderr
    assert _tables(search) == [f"{RUN.format(1)}/gen5400000_depth0_clean_ltr.tsv"]
    assert f"{RUN.format(2)}/: not finished (running or failed), skipping." in r.stdout
    assert "No such file" not in r.stdout + r.stderr


@linux_only
def test_generation_still_needs_its_fasta_and_a_completed_run(tmp_path):
    search = _search(tmp_path)
    r = _discover(tmp_path, search, GENERATION="2700000")
    assert r.returncode == 0, r.stdout + r.stderr
    assert _tables(search) == [f"{RUN.format(i)}/gen2700000_depth0_clean_ltr.tsv" for i in (1, 3, 6)]
    assert f"{RUN.format(4)}/: stopped early, skipping." in r.stdout
    assert f"{RUN.format(5)}/: not finished (running or failed), skipping." in r.stdout
    r = _discover(tmp_path, search, GENERATION="5400000")
    assert f"{RUN.format(2)}/: not finished (running or failed), skipping." in r.stdout
    assert f"{RUN.format(4)}/: stopped early, skipping." in r.stdout
    r = _discover(tmp_path, search, GENERATION="3")
    assert f"{RUN.format(1)}/: completed, but has no gen3_final.fasta, skipping." in r.stdout


@linux_only
def test_a_purged_run_that_stopped_early_is_called_stopped_early(tmp_path):
    """purge_intermediates (run_loop runs it after every round) deletes the genomes of a run
    that stopped early: the reason it is skipped is still that it stopped early."""
    search = tmp_path / "search"
    _run_dir(search, 1, "Projection ...\n" + DONE)
    _run_dir(search, 2, "Stopping at generation 2700000\n" + DONE, fastas=())
    _run_dir(search, 3, DONE, fastas=())
    r = _discover(tmp_path, search)
    assert r.returncode == 0, r.stdout + r.stderr
    assert f"{RUN.format(2)}/: stopped early, skipping." in r.stdout
    assert f"{RUN.format(3)}/: completed, but has no gen*_final.fasta, skipping." in r.stdout
    assert r.stdout.count("no gen*_final.fasta") == 1


@linux_only
def test_relative_proteins_path_works_inside_each_run_directory(tmp_path):
    search = _search(tmp_path)
    (search / "prot_here.fa.gz").write_bytes(b"MKV\n")
    r = _discover(tmp_path, search, proteins_arg="prot_here.fa.gz")
    assert r.returncode == 0, r.stdout + r.stderr
    assert len(_tables(search)) == 3


# Stands in for apptainer: records the folders bound into the image and, as the image sees
# only bound folders, refuses a bind that is not a folder from where it runs; then runs the
# command (here the ltr_peel stand-in on PATH).
FAKE_APPTAINER = """#!/usr/bin/env bash
[[ $1 == exec ]] || { echo "fake apptainer: exec only" >&2; exit 1; }
shift
binds=
while [[ $1 == -* ]]; do case $1 in -B|--bind) binds=$2; shift 2 ;; *) shift ;; esac; done
shift
echo "$binds" >> "$BIND_LOG"
IFS=, read -ra dirs <<< "$binds"
for d in "${dirs[@]}"; do [[ -d $d ]] || { echo "fake apptainer: cannot bind $d" >&2; exit 1; }; done
exec "$@"
"""


@linux_only
def test_relative_proteins_path_is_bound_into_the_image(tmp_path):
    """The image form binds the proteins' folder; a relative PROTEINS is made absolute first,
    since each annotation runs inside its run directory."""
    search = _search(tmp_path)
    (search / "prot").mkdir()
    (search / "prot" / "p.fa.gz").write_bytes(b"MKV\n")
    bindir = tmp_path / "bin"
    bindir.mkdir()
    for name, body in (("apptainer", FAKE_APPTAINER), ("ltr_peel", FAKE_LTR_PEEL)):
        (bindir / name).write_text(body)
        (bindir / name).chmod(0o755)
    (tmp_path / "ltr_peel.sif").write_bytes(b"")
    log = tmp_path / "binds.log"
    env = {**os.environ, "PATH": f"{bindir}{os.pathsep}{os.environ['PATH']}", "THREADS": "1",
           "LTR_PEEL_SIF": str(tmp_path / "ltr_peel.sif"), "PROTEINS": "prot/p.fa.gz",
           "BIND_LOG": str(log)}
    env.pop("LTR_PEEL", None)
    r = subprocess.run(["bash", str(SCRIPT)], cwd=search, env=env, capture_output=True, text=True)
    assert r.returncode == 0, r.stdout + r.stderr
    assert _tables(search) == [f"{RUN.format(i)}/gen5400000_depth0_clean_ltr.tsv" for i in (1, 3, 6)]
    assert set(log.read_text().splitlines()) == {str(search / "prot")}


@linux_only
def test_no_run_directories_is_an_error(tmp_path):
    empty = tmp_path / "empty"
    empty.mkdir()
    r = _discover(tmp_path, empty)
    assert r.returncode == 1
    assert "insertion_rates_" in r.stderr


def test_table_name_is_the_one_the_docs_score():
    doc = (ROOT / "docs" / "grid-search.md").read_text()
    gen = re.search(r"--gen-prefix (gen(\d+)_final\.fasta)", doc)
    name = re.search(r"--exp-tsv-name (\S+)", doc).group(1)
    # discover_ltr.sh: prefix = the genome name without _final.fasta
    assert name == gen.group(1).removesuffix("_final.fasta") + "_depth0_clean_ltr.tsv"
    assert f"`{name}`" in doc        # the explanation under the command names the same file
