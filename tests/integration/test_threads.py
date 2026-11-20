"""The same seed gives the same simulation at any thread count (-t): every module splits
its work by chromosome, so a four-chromosome genome runs them in parallel."""

import hashlib
import os
import re

import pytest

from tests.conftest import LOCATION_VARS, _seed_dir, run_printe, usable_cpus

pytestmark = pytest.mark.slow

CP_RATIOS = (
    "# class\tsuperfamily\tintact\tfragmented\ttransposition\n"
    "DNA\tDTC\t0.2\t0.2\tcutpaste\nDNA\tDTM\t0.2\t0.2\tcutpaste\n"
    "MITE\tDTC\t0.1\t0.1\tcutpaste\nMITE\tDTM\t0.1\t0.1\tcutpaste\n"
    "DNA\tHelitron\t0.1\t0.1\tcopypaste\nLINE\tunknown\t0.1\t0.1\tcopypaste\n"
    "LTR\tCopia\t0.1\t0.1\tcopypaste\nLTR\tunknown\t0.1\t0.1\tcopypaste\n"
)
# Variable rates with births, cut-and-paste debt and chromatin bias, so that every module
# draws something on every chromosome.
ARGS = ("-sz", "80kb", "-cn", "4", "-P", "10", "-pb", "3000", "-itp", "15", "-ftp", "5",
        "-cl", "tiny_TE.lib", "-c", "tiny_cds.fa", "-r", "cp_ratios.tsv", "-k", "0",
        "-ir", "3e-2", "-dr", "6e-3", "-br", "2e-3", "-cbi", "5", "-m", "1e-5",
        "-ge", "200", "-st", "100", "-s", "7", "--no_postproc")
SIMULATION = re.compile(r"^(burnin\.(fasta|bed|stat)|gen\d+_(final\.(fasta|bed|lib)|mut\.txt|"
                        r"newte\.txt|cutpaste_debt\.tsv)|gene_selection\.tsv|printe_state\.tsv|"
                        r"pipeline\.report)$")


def digest(path):
    # mutation reports carry no timing lines today; any that appear are not compared
    lines = [ln for ln in path.read_bytes().splitlines(keepends=True)
             if not re.match(rb"(Done in|Elapsed|Time)\b", ln)]
    return hashlib.md5(b"".join(lines)).hexdigest()


def test_the_same_seed_gives_the_same_simulation_at_any_thread_count(tmp_path):
    # A shell's OMP_NUM_THREADS (some servers set one for every login) does not lower -t;
    # only the CPUs this test may use do, so a 2-CPU runner runs the mutator at -t 4 on 2.
    env = {k: v for k, v in os.environ.items() if k not in LOCATION_VARS}
    env["OMP_NUM_THREADS"] = "1"

    def run(threads):
        d = tmp_path / f"t{threads}"
        d.mkdir()
        _seed_dir(d)
        (d / "cp_ratios.tsv").write_text(CP_RATIOS)
        run_printe(d, *ARGS, "-t", str(threads), env=env)
        log = (d / "pipeline.log").read_text()
        used = min(threads, usable_cpus())
        assert len(re.findall(rf"^Threads: {used}$", log, re.M)) == 4, threads  # 2 steps x 2
        files = sorted(p.name for p in d.iterdir() if SIMULATION.match(p.name))
        return {name: digest(d / name) for name in files}

    one, two, four = (run(threads) for threads in (1, 2, 4))
    assert len(one) == 17, sorted(one)
    assert one == two == four, [n for n in one if not (one[n] == two.get(n) == four.get(n))]
