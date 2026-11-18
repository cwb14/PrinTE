"""Step 8 of the Arabidopsis tutorial with FULL=1 runs a whole guided search: round 0 has
at least 30 runs, the fewest `printe-grid next` learns from, and later rounds N_RUNS each,
until 200 runs are on target. A stand-in replaces PrinTE.sh and finishes every run at once
with a genome inside the size band, so the search's own steps (init, launcher, run_loop,
harvest, next, purge) run for real in about a minute."""

import csv
import json
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

pytestmark = [pytest.mark.slow,
              pytest.mark.skipif(sys.platform != "linux",
                                 reason="the tutorial's scripts run on Linux only")]

EX = Path(__file__).resolve().parents[2] / "examples" / "arabidopsis"

# "apptainer exec [-B DIR] IMAGE CMD": runs CMD here, with the image's PrinTE.sh replaced
FAKE_APPTAINER = r"""#!/usr/bin/env bash
[[ $1 == exec ]] || { echo "fake apptainer: exec only" >&2; exit 1; }
shift
while [[ $1 == -* ]]; do case $1 in -B|--bind) shift 2 ;; *) shift ;; esac; done
shift
args=()
for a in "$@"; do args+=("${a//\/opt\/printe\/PrinTE.sh/$STUB_PRINTE}"); done
exec "${args[@]}"
"""

# Stands in for PrinTE.sh: the run finishes at once with a 1,000 bp genome
STUB_PRINTE = r"""#!/usr/bin/env bash
ge=
while (( $# )); do case $1 in -ge) ge=$2; shift 2 ;; *) shift ;; esac; done
printf '>chr1\n%s\n' "$(head -c 1000 /dev/zero | tr '\0' A)" > "gen${ge}_final.fasta"
echo "Pipeline completed at $(date)" > pipeline.log
"""


def _example(tmp_path):
    ex = tmp_path / "arabidopsis"
    shutil.copytree(EX, ex, ignore=shutil.ignore_patterns("work", "*.sif", "full_results"))
    w = ex / "work"
    for sub in ("genomes", "burnin", "lib"):
        (w / sub).mkdir(parents=True)
    # 20 generations from the ancestor of Chis and Atha to Chis; Chis is 1,000 bp
    (w / "genomes" / "tree.nwk").write_text("((Chis:0.00002,Atha:0.00002):1,Aare:1);\n")
    (w / "genomes" / "Chis.fa.fai").write_text("chr1\t1000\t6\t60\t61\n")
    for f in ("burnin/burnin.bed", "burnin/burnin.fasta", "lib/lib_clean.fa", "lib/ratios.tsv"):
        (w / f).write_text("stand-in\n")
    return ex


def _env(tmp_path, **settings):
    bindir = tmp_path / "fakebin"
    bindir.mkdir()
    (bindir / "apptainer").write_text(FAKE_APPTAINER)
    (bindir / "apptainer").chmod(0o755)
    stub = tmp_path / "PrinTE_stub.sh"
    stub.write_text(STUB_PRINTE)
    return {"PATH": f"{bindir}:{Path(sys.executable).parent}:/usr/bin:/bin",
            "HOME": str(tmp_path), "STUB_PRINTE": str(stub), **settings}


def test_full_search_with_fewer_than_30_runs_per_round(tmp_path):
    ex = _example(tmp_path)
    env = _env(tmp_path, FULL="1", N_RUNS="25", THREADS="2", ST="10")
    r = subprocess.run(["bash", str(ex / "steps" / "08_evolve.sh")], capture_output=True,
                       text=True, env=env, timeout=900)
    out = r.stdout + r.stderr
    assert r.returncode == 0, out[-3000:]
    assert "Round 0 runs 30 settings, not N_RUNS=25" in out

    s = ex / "work" / "search"
    state = json.loads((s / "search_state.json").read_text())
    samples = [rnd["samples"] for rnd in state["rounds"]]
    assert samples[0] == 30 and len(samples) > 1 and set(samples[1:]) == {25}, samples
    assert len((s / "round0_combos.tsv").read_text().splitlines()) == 31   # header + 30
    with open(s / "training_data.tsv") as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    assert len(rows) == sum(samples)
    assert sum(row["direction"] == "hit" for row in rows) >= 200
    assert (s / "harvest.txt").stat().st_size and (s / "settings.txt").stat().st_size

    again = subprocess.run(["bash", str(ex / "steps" / "08_evolve.sh")], capture_output=True,
                           text=True, env=env)
    assert again.returncode == 0 and "== step 08: already done" in again.stdout
