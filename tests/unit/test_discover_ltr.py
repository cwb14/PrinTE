"""scripts/discover_ltr.sh annotates every finished run of a search, skips runs that
stopped early, and names each table as docs/grid-search.md tells the scorer to read it."""

import os
import re
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[2]
SCRIPT = ROOT / "scripts" / "discover_ltr.sh"
RUN = "insertion_rates_{}e-11_deletion_rates_1e-12_solo_ratio_50_length_bias_1"

# Stands in for LTRquest: writes the table LTRquest would write for --out_prefix
FAKE_LTRQUEST = """#!/usr/bin/env bash
while (( $# )); do
  case $1 in --out_prefix) prefix=$2; shift 2 ;; --genome) genome=$2; shift 2 ;; *) shift ;; esac
done
[[ -s $genome ]] || { echo "fake ltrquest: no genome $genome" >&2; exit 1; }
printf '#seq_id\\tp_dist\\nc1:1-10\\t0.01\\n' > "${prefix}_depth0_clean_ltr.tsv"
"""

linux_only = pytest.mark.skipif(sys.platform != "linux",
                                reason="discover_ltr.sh drives LTRquest, which runs on Linux")


def _search(tmp_path):
    s = tmp_path / "search"
    for i, finished in ((1, True), (2, False), (3, True)):
        d = s / RUN.format(i)
        d.mkdir(parents=True)
        (d / "pipeline.log").write_text("Projection ...\n")
        if finished:
            (d / "gen5400000_final.fasta").write_text(">c1\nACGT\n")
            (d / "gen2700000_final.fasta").write_text(">c1\nACG\n")
    (s / "slurm_grid").mkdir()                      # the launcher's folder: not a run
    (s / "slurm_grid" / "combos.tsv").write_text("ins\tdel\tsr\tk\n")
    return s


def _discover(tmp_path, search):
    fake = tmp_path / "ltrquest"
    fake.write_text(FAKE_LTRQUEST)
    fake.chmod(0o755)
    proteins = tmp_path / "prot.fa.gz"
    proteins.write_bytes(b"")
    env = {**os.environ, "LTRQUEST": str(fake), "PROTEINS": str(proteins), "THREADS": "1"}
    env.pop("LTRQUEST_SIF", None)
    return subprocess.run(["bash", str(SCRIPT)], cwd=search, env=env, capture_output=True, text=True)


@linux_only
def test_annotates_finished_runs_and_skips_runs_that_stopped_early(tmp_path):
    search = _search(tmp_path)
    r = _discover(tmp_path, search)
    assert r.returncode == 0, r.stdout + r.stderr
    tables = sorted(p.relative_to(search).as_posix() for p in search.rglob("*_depth0_clean_ltr.tsv"))
    assert tables == [f"{RUN.format(i)}/gen5400000_depth0_clean_ltr.tsv" for i in (1, 3)]
    assert f"{RUN.format(2)}/: no gen*_final.fasta, skipping." in r.stdout
    assert "slurm_grid" not in r.stdout
    again = _discover(tmp_path, search)              # a rerun skips what is done
    assert again.returncode == 0 and again.stdout.count("already annotated") == 2


def test_table_name_is_the_one_the_docs_score():
    doc = (ROOT / "docs" / "grid-search.md").read_text()
    gen = re.search(r"--gen-prefix (gen(\d+)_final\.fasta)", doc)
    name = re.search(r"--exp-tsv-name (\S+)", doc).group(1)
    # discover_ltr.sh: prefix = the genome name without _final.fasta
    assert name == gen.group(1).removesuffix("_final.fasta") + "_depth0_clean_ltr.tsv"
    assert f"`{name}`" in doc        # the explanation under the command names the same file
