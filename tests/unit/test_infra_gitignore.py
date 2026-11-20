"""A run started inside a checkout leaves git status clean, and no tracked file is
hidden by the patterns that make it so."""

import shutil
import subprocess
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[2]

pytestmark = pytest.mark.skipif(
    shutil.which("git") is None or not (REPO / ".git").exists(), reason="needs a git checkout"
)

# What PrinTE, printe-score and the Nextflow pipeline write in their working directory.
RUN_OUTPUTS = [
    # the simulation
    "pipeline.log", "burnin.fasta", "burnin.stat", "gen200_final.bed", "gen100_mut.txt",
    "gene_selection.tsv", "cutpaste_debt.tsv", "gen100_cutpaste_debt.tsv",
    "gen100_newte.txt", "gen100_newte.fa", "gen100_newte.fa.fai", "gen0_newte.txt",
    "gen100_nest.bed", "gen100_nest.fasta", "gen100_nest.fasta.fai", "gen0_start.bed",
    "printe_state.tsv", "lognormal_distribution.pdf",
    "weighted_candidate_selection.pdf", "burnin_mut_dist.pdf",
    # the run's temporary folder, left behind only when the run is killed outright
    "printe_tmp.k3Xq9Z/input.bed", "printe_tmp.k3Xq9Z/stderr.txt",
    # bundled inputs decompressed for a default run
    "TAIR10.cds.fa", "maize_rice_arab_curated_TE.lib",
    # post-processing
    "percent_TE.pdf", "percent_TE_pies.pdf", "solo_intact.pdf", "genome_size_plot.pdf",
    "grouped_line_plot.pdf", "all_LTR_density.pdf", "stat_overall.tsv", "stat_intact.tsv",
    "stat_frag.tsv", "stat_intact_plot.pdf", "stat_frag_plot.pdf",
    "gen200_final_LTR.fasta", "gen200_final_LTR.fasta.key.tsv", "gen200_final_LTR.tsv",
    "burnin_LTR.fasta", "burnin_LTR.fasta.key.tsv", "burnin_LTR.tsv",
    # fetched at runtime
    "Kmer2LTR/Kmer2LTR.py",
    # Nextflow
    "work/ab/0123/.command.sh", ".nextflow.log", ".nextflow/history",
    "nf_results/composite_matrix.tsv", "results/burnin/burnin.fasta",
]


def _ignored(path):
    r = subprocess.run(["git", "-C", str(REPO), "check-ignore", "-q", "--no-index", path])
    return r.returncode == 0


def test_run_outputs_are_ignored():
    missed = [p for p in RUN_OUTPUTS if not _ignored(p)]
    assert not missed, f".gitignore does not cover: {missed}"


def test_pipeline_and_container_files_are_not_ignored():
    files = [f for d in ("nf", "containers", "assets") for f in (REPO / d).rglob("*")
             if f.is_file()]
    hidden = [str(f.relative_to(REPO)) for f in files if _ignored(str(f.relative_to(REPO)))]
    assert not hidden, f".gitignore hides files the pipeline needs: {hidden}"


def test_no_tracked_file_is_ignored():
    r = subprocess.run(["git", "-C", str(REPO), "ls-files", "--cached", "--ignored",
                        "--exclude-standard"], capture_output=True, text=True, check=True)
    assert r.stdout == "", f"tracked files the ignore patterns would hide:\n{r.stdout}"
