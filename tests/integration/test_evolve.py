import hashlib
import re
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

from tests.conftest import FIXTURES, commands, log_steps, run_printe, unexpected_error_lines

pytestmark = pytest.mark.slow

DATA = Path(__file__).resolve().parents[1] / "data"
EID = re.compile(r"^e(0|[1-9][0-9]*)\.(0|[1-9][0-9]*)$")


@pytest.fixture(scope="module")
def evolved(tmp_path_factory):
    # Variable rates. Deletions need disrupted genes, so genes are 10% of the genome and a
    # TE within 3 kb of a gene disrupts it (-pb). Over seeds 1-10 the expected deletions per
    # step are 6.7-16 and the expected insertions 12-72, and generation 200 keeps intact TEs.
    d = tmp_path_factory.mktemp("evolve")
    for name in FIXTURES:
        shutil.copy(DATA / name, d / name)
    run_printe(
        d, "-sz", "80kb", "-cn", "2", "-P", "10", "-pb", "3000", "-itp", "12", "-ftp", "5",
        "-cl", "tiny_TE.lib", "-c", "tiny_cds.fa", "-r", "tiny_ratios.tsv",
        "-ir", "3e-2", "-dr", "3e-3", "-br", "2e-3", "-m", "1e-5", "-ge", "200", "-st", "100",
        "-t", "2", "-s", "7", "--no_postproc",
    )
    return d


def chrom_lengths(fasta):
    lengths, name = {}, None
    for line in fasta.read_text().splitlines():
        if line.startswith(">"):
            name = line[1:].split()[0]
            lengths[name] = 0
        else:
            lengths[name] += len(line.strip())
    return lengths


def test_one_genome_and_annotation_per_sampled_generation(evolved):
    for gen in (100, 200):
        for ext in ("fasta", "bed"):
            f = evolved / f"gen{gen}_final.{ext}"
            assert f.is_file(), f"missing gen{gen}_final.{ext}"
            assert f.stat().st_size > 0


def test_only_the_final_generation_keeps_its_library(evolved):
    # Each step's .lib feeds the next one and is then removed, unless --keep_temps.
    assert (evolved / "gen200_final.lib").is_file()
    assert not (evolved / "gen100_final.lib").exists()


def test_unsampled_generations_are_not_written(evolved):
    assert not (evolved / "gen150_final.fasta").exists()
    assert not (evolved / "gen300_final.fasta").exists()


def test_mutation_report_written_per_step(evolved):
    for gen in (100, 200):
        assert (evolved / f"gen{gen}_mut.txt").is_file()


def test_pipeline_report_is_written(evolved):
    assert (evolved / "pipeline.report").is_file()


def test_the_run_inserts_and_deletes_tes(evolved):
    rows = [ln.split("\t") for ln in (evolved / "pipeline.report").read_text().splitlines()[1:]]
    assert [r[0] for r in rows] == ["100", "200"]
    for r in rows:
        assert int(r[1].split("(")[0]) > 0, rows
        assert int(r[3]) > 0, rows


def test_every_step_mutates_the_genome(evolved):
    for gen in (100, 200):
        report = (evolved / f"gen{gen}_mut.txt").read_text()
        assert int(re.search(r"Total mutations:\s*(\d+)", report).group(1)) > 0, report


def test_every_step_changes_the_genome(evolved):
    names = ("burnin.fasta", "gen100_final.fasta", "gen200_final.fasta")
    digests = {hashlib.md5((evolved / n).read_bytes()).hexdigest() for n in names}
    assert len(digests) == 3


def test_library_headers_are_bare_feature_ids(evolved):
    heads = [
        ln for ln in (evolved / "gen200_final.lib").read_text().splitlines()
        if ln.startswith(">")
    ]
    assert heads
    for h in heads:
        assert "#" in h, f"library header without a class: {h}"
        assert " " not in h.strip(), f"whitespace in header: {h}"


def test_bed_stays_inside_the_genome(evolved):
    lengths = chrom_lengths(evolved / "gen200_final.fasta")
    for line in (evolved / "gen200_final.bed").read_text().splitlines():
        if not line.strip():
            continue
        f = line.split("\t")
        assert f[0] in lengths, line
        assert 0 <= int(f[1]) < int(f[2]) <= lengths[f[0]], line


def test_pipeline_error_holds_only_banners_warnings_and_notices_on_success(evolved):
    # After a run that succeeded, pipeline.error holds its banner, warnings and the notices
    # unexpected_error_lines allows; anything else means something went wrong.
    text = (evolved / "pipeline.error").read_text()
    assert text.startswith("Pipeline started at ")
    assert unexpected_error_lines(text) == []


def test_each_step_mutates_inserts_mutates_its_new_tes_and_excises(evolved):
    steps = log_steps((evolved / "pipeline.log").read_text())
    assert sorted(steps) == [100, 200]
    for gen, (seed, body) in steps.items():
        cmds = commands(body)
        mutate, insert, partial, excise, library = cmds[:5]
        # every base mutates for the whole step, so no BED is read
        assert re.search(rf" -mode 0 .* -seed {seed} .*-out_prefix gen{gen}_mut$", mutate), mutate
        assert " -bed " not in mutate, mutate
        assert "printe.nest_inserter" in insert and f"--output gen{gen}_nest " in insert, insert
        assert insert.endswith(f" --generation {gen}"), insert
        # then only the TEs inserted in this step, for the part of the step after insertion
        assert re.search(rf" -fasta gen{gen}_nest\.fasta +-bed +gen{gen}_nest\.bed .* -mode 4 "
                         rf"+-new_gen {gen} .* -seed {seed} .*-out_prefix gen{gen}_newte$",
                         partial), partial
        assert f"printe.TE_exciser --genome gen{gen}_newte.fa --bed gen{gen}_nest.bed " in excise
        assert f" --debt_out gen{gen}_cutpaste_debt.tsv" in excise, excise
        assert "printe.extract_intact_TEs" in library and f"--seed {seed} " in library, library
        assert not [c for c in cmds if re.search(r" -mode [23] ", c)]
        new_tes = int(re.search(r"^New TEs: (\d+) ", body, re.M).group(1))
        assert new_tes == int(re.search(r"^Total TE insertions performed: (\d+)", body, re.M)[1])


def test_annotations_keep_their_element_ids(evolved):
    for name in ("burnin.bed", "gen100_final.bed", "gen200_final.bed"):
        for line in (evolved / name).read_text().splitlines():
            cols = line.split("\t")
            assert len(cols) == 7 and EID.match(cols[6]), f"{name}: {line}"


def test_new_te_reports_and_debt_files_are_written_per_step(evolved):
    for gen in (100, 200):
        assert re.search(r"^New TEs:  \d+$", (evolved / f"gen{gen}_newte.txt").read_text(), re.M)
        assert (evolved / f"gen{gen}_cutpaste_debt.tsv").is_file()
    assert not (evolved / "cutpaste_debt.tsv").exists()
    steps = log_steps((evolved / "pipeline.log").read_text())
    first, second = (commands(steps[g][1])[1] for g in (100, 200))
    assert "--debt_in" not in first, first
    assert " --debt_in gen100_cutpaste_debt.tsv " in second, second


def test_births_scale_with_the_tes_of_the_starting_genome(evolved):
    survey = subprocess.run([sys.executable, "-m", "printe.te_classify", "survey", "--bed",
                             str(evolved / "burnin.bed")], capture_output=True, text=True,
                            check=True).stdout
    n0 = int(re.search(r"^te\t(\d+)$", survey, re.M).group(1))
    log = (evolved / "pipeline.log").read_text()
    assert f"TEs in the starting genome (N0 for --birth_rate): {n0}\n" in log
    for _gen, (_seed, body) in log_steps(log).items():
        insert = commands(body)[1]
        assert f" --birth_rate 2e-3 --birth_count {n0} --birth_lib tiny_TE.lib " in insert, insert
        assert " -bf " not in insert, insert
        assert re.search(rf"^Number of born TEs to insert: \d+ \(lambda .* N0 {n0} x ", body, re.M)
    rows = [ln.split("\t") for ln in (evolved / "printe_state.tsv").read_text().splitlines()
            if not ln.startswith("#")]
    state = dict(r for r in rows if r[0] != "option")
    size = sum(chrom_lengths(evolved / "burnin.fasta").values())
    assert state == {"format": "1", "version": state["version"], "master_seed": "7",
                     "step": "100", "birth_N0": str(n0), "start_fasta": "burnin.fasta",
                     "start_bed": "burnin.bed", "start_bp": str(size), "last_gen": "200"}
    # the settings --continue keeps: paths as typed, the bundled library as empty, the rest
    # as the run used them, defaults included
    kept = {r[1]: r[2] for r in rows if r[0] == "option"}
    assert {k: kept[k] for k in ("--TE_lib", "--clean_lib", "--TE_ratio", "--fix", "--insert_rate",
                                 "--delete_rate", "--birth_rate", "--mutation_rate", "--solo_rate",
                                 "--k", "--promoter-boundary")} == {
        "--TE_lib": "", "--clean_lib": "tiny_TE.lib", "--TE_ratio": "tiny_ratios.tsv", "--fix": "",
        "--insert_rate": "3e-2", "--delete_rate": "3e-3", "--birth_rate": "2e-3",
        "--mutation_rate": "1e-5", "--solo_rate": "95", "--k": "10", "--promoter-boundary": "3000"}


def test_the_error_log_check_lets_only_the_allowed_lines_through():
    allowed = (
        "Pipeline started at Mon\n"
        "<frozen importlib._bootstrap>:491: RuntimeWarning: The global interpreter lock (GIL) "
        "has been enabled to load module 'pysam.libchtslib', which has not declared that it "
        "can run safely without the GIL.\n"
        "  import pysam\n"
        "warning: --TE_ratio families with no member in the TE library: LTR/Gypsy\n"
        "Warning: 2 gen*_final files from an earlier run are in this folder\n"
        "Requested 4 threads, but only 2 available. Using 2.\n"
        "=== Resumed at Tue ===\n"
    )
    assert unexpected_error_lines(allowed) == []
    for line in ("Traceback (most recent call last):", '  File "TE_exciser.py", line 3',
                 "Error running TE_exciser.py for generation 100", "Note: a note", ""):
        assert unexpected_error_lines(allowed + line + "\n") == [line], line
