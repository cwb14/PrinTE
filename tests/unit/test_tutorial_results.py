"""scripts/tutorial_results.py rebuilds the Arabidopsis tutorial's stored results from
finished runs: expected/, the download for Step 10 and the tutorial's narrowed ranges."""

import gzip
import hashlib
import importlib.util
import io
import json
import tarfile
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[2]
GE = 300
HEADER = ("insertion_rate\tdeletion_rate\tsolo_ratio\tlength_bias\tref_ltr_rt_count\texp_ltr_rt_count\t"
          "ref_cumulative_length\texp_cumulative_length\tref_genome_size\texp_genome_size\t"
          "raw_distribution_distance\td_sample_count\td_cumulative_length\td_genome_size\td_distribution\t"
          "alpha_sample_count\talpha_cumulative_length\talpha_genome_size\talpha_distribution\tComposite")


@pytest.fixture(scope="module")
def mod():
    spec = importlib.util.spec_from_file_location("tutorial_results", ROOT / "scripts" / "tutorial_results.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def composite_row(ins, dl, sr, k, count, bp, genome, score):
    return "\t".join(map(str, [ins, dl, sr, k, 2, count, 900, bp, 2000, genome, 0.1, 0, 0, 0, 0.1,
                               0.0, 0.0, 1.0, 10.0, score]))


def ltr_rows(*rows):
    """An LTR_peel-like table: more columns than scoring needs, the age in p_dist."""
    return "#seq_id\tseq_len\tstatus\tp_dist\tfamily\n" + "".join(
        f"{seq}\t{int(seq.split('-')[1].split('#')[0]) - int(seq.split(':')[1].split('-')[0]) + 1}\tok\t{p}\tfam\n"
        for seq, p in rows)


def run_folder(search, ins, dl, sr, k, bed, table, deletions, removed):
    d = search / f"insertion_rates_{ins}_deletion_rates_{dl}_solo_ratio_{sr}_length_bias_{k}"
    d.mkdir(parents=True)
    (d / f"gen{GE}_final.fasta.fai").write_text("chr1\t1500\t6\t60\t61\nchr2\t700\t1600\t60\t61\n")
    (d / f"gen{GE}_final.bed").write_text(bed)
    (d / f"gen{GE}_LTR_depth0_clean_ltr.tsv").write_text(table)
    (d / "pipeline.report").write_text(
        "Generation\tTE_inserts(nest/nonnest)\tCalculated_TE_deletions\tActual_TE_deletions\n"
        + "".join(f"{100 * (i + 1)}\t1(0/1)\t{n}\t{n}\n" for i, n in enumerate(deletions)))
    (d / "pipeline.log").write_text("".join(f"Full excision: chr1:5-{5 + n} (removed {n} bases)\n" for n in removed))
    return d


BURNIN_BED = ("chr1\t0\t100\tgene1\tNA\t+\te0.0\n"
              "chr1\t200\t700\ta#LTR/Copia~LTRlen:100\tACGTA\t+\te0.1\n"
              "chr1\t900\t1100\tm_FRAG#MITE/DTA\tNA\t+\te0.2\n")
# the same element ID on two chromosomes is two elements; a solo-LTR is not intact
EVOLVED_BED = (BURNIN_BED
               + "chr1\t1200\t1300\tb#LTR/Copia~LTRlen:100_SOLO\tACGTA\t-\te100.0\n"
               + "chr2\t0\t600\tc#LTR/Gypsy~LTRlen:120\tACGTA\t+\te0.1\n")


@pytest.fixture
def trees(tmp_path):
    """A tutorial run (demo) and a full search (full), as small as they come: two runs on
    target, one off it."""
    demo, full = tmp_path / "demo" / "work", tmp_path / "full" / "work"
    for work in (demo, full):
        (work / "genomes").mkdir(parents=True)
        (work / "genomes" / "Chis.fa.fai").write_text("c1\t1200\t4\t60\t61\nc2\t800\t1300\t60\t61\n")
        (work / "genomes" / "Atha.fa.fai").write_text("a1\t900\t4\t60\t61\n")
        (work / "ltr").mkdir()
        (work / "ltr" / "ltr_summary.tsv").write_text("species\tLTR_RTs\nAtha\t1\nChis\t2\n")
        (work / "ltr" / "Chis_depth0_clean_ltr.tsv").write_text(
            ltr_rows(("c1:1-400#LTR/Copia/Ale", 0.01), ("c2:101-600#LTR/Gypsy/Tekay", 0.03)))
        (work / "anc").mkdir()
        for name in ("ancestor.env", "ancestor.LTR.bins.freq", "node_map.tsv",
                     "ancestral_genome_size.ancestral_genome_sizes.tsv",
                     "ancestral_ltrrt_size.ancestral_genome_sizes.tsv"):
            (work / "anc" / name).write_text(f"{name}\n")
        (work / "lib").mkdir()
        (work / "lib" / "ratios.tsv").write_text("# TE_class\tTE_superfamily\nLTR\tCopia\n")
        (work / "lib" / "lib_clean.fa").write_text(
            ">x:1-9#LTR/Gypsy/Tekay\nACGT\n>y:1-9#LTR/Copia/Ale\nACGT\n>z:1-9#LTR/Copia/Ale\nACGT\n>m#MITE/DTA\nAC\n")
        (work / "burnin").mkdir()
        (work / "burnin" / "burnin.stat").write_text("The burn-in genome\n")
        (work / "burnin" / "benchmark.txt").write_text("F1 = 1\n")
        (work / "burnin" / "burnin.bed").write_text(BURNIN_BED)
        (work / "burnin" / "burnin.fasta.fai").write_text("chr1\t1200\t6\t60\t61\n")
        (work / "burnin" / "burnin_depth0_clean_ltr.tsv").write_text(ltr_rows(("chr1:201-600#LTR/Copia/Ale", 0.0)))
    search = full / "search"
    search.mkdir()
    lines = ["round\tins\tdel\tsr\tk\tgenome_size\tsource\tdirection\tr2\tpi_lo\tpi_hi\tweight",
             "0\t1e-11\t2e-12\t40\t3\t2200\tcompleted\thit\t\t\t\t1.0",
             "0\t9e-10\t1e-15\t10\t0\t99999\tprojected\ttoo_large\t0.9\t1\t2\t0.9",
             "1\t2e-11\t3e-12\t50\t4\t2100\tcompleted\thit\t\t\t\t1.0"]
    (search / "training_data.tsv").write_bytes(("\r\n".join(lines) + "\r\n").encode())
    (search / "search_state.json").write_text(json.dumps({"ge": GE}))
    (search / "round0_combos.tsv").write_text("ir\tdr\tsr\tlb\n1e-11\t2e-12\t40\t3\n9e-10\t1e-15\t10\t0\n")
    run_folder(search, "1e-11", "2e-12", 40, 3, EVOLVED_BED,
               ltr_rows(("chr1:201-700#LTR/Copia/Ale", 0.02), ("chr2:1-600#LTR/Gypsy/Tekay", 0.04)),
               deletions=[0, 0, 0], removed=[])
    run_folder(search, "2e-11", "3e-12", 50, 4, EVOLVED_BED,
               ltr_rows(("chr1:201-700#LTR/Copia/Ale", 0.06)), deletions=[2, 1, 4], removed=[150, 200, 900])
    (full / "score").mkdir()
    (full / "score" / "composite_full.tsv").write_text("\n".join([
        HEADER,
        composite_row("2e-11", "3e-12", 50, 4, 1, 500, 2100, 1.5),
        composite_row("9e-10", "1e-15", 10, 0, 0, 0, 0, 0.2),      # off target: not scored
        composite_row("1e-11", "2e-12", 40, 3, 2, 1100, 2200, 0.9)]) + "\n")
    return tmp_path / "demo", tmp_path / "full"


def test_the_bundle_holds_what_step_10_reads_and_is_the_same_bytes_each_time(mod, trees, tmp_path):
    _, full = trees
    out = tmp_path / "a" / "full_results.tar.gz"
    out.parent.mkdir()
    assert mod.main(["bundle", str(full), "-o", str(out)]) == 0
    with tarfile.open(out) as tar:
        names = {m.name for m in tar.getmembers() if m.isfile()}
        hit = "insertion_rates_1e-11_deletion_rates_2e-12_solo_ratio_40_length_bias_3"
        assert names == {"manifest.tsv", "all_runs.tsv", "round0_combos.tsv",
                         f"{hit}/gen{GE}_final.fasta.fai", f"{hit}/gen{GE}_LTR_depth0_clean_ltr.tsv",
                         f"insertion_rates_2e-11_deletion_rates_3e-12_solo_ratio_50_length_bias_4/gen{GE}_final.fasta.fai",
                         f"insertion_rates_2e-11_deletion_rates_3e-12_solo_ratio_50_length_bias_4/gen{GE}_LTR_depth0_clean_ltr.tsv"}
        read = {n: tar.extractfile(n).read().decode() for n in names}
    assert read["manifest.tsv"] == f"target\tancestor\tge\nChis\tChis,Atha\t{GE}\n"
    assert read["all_runs.tsv"].count("\r\n") == 4          # as harvest wrote it
    # the LTR-RT table is cut to the two columns scoring needs
    assert read[f"{hit}/gen{GE}_LTR_depth0_clean_ltr.tsv"] == (
        "#seq_id\tp_dist\nchr1:201-700#LTR/Copia/Ale\t0.02\nchr2:1-600#LTR/Gypsy/Tekay\t0.04\n")
    digest = hashlib.sha256(out.read_bytes()).hexdigest()
    assert (out.parent / "full_results.sha256").read_text() == f"{digest}  full_results.tar.gz\n"
    again = tmp_path / "b" / "full_results.tar.gz"
    again.parent.mkdir()
    mod.main(["bundle", str(full), "-o", str(again)])
    assert again.read_bytes() == out.read_bytes()
    assert gzip.GzipFile(fileobj=io.BytesIO(out.read_bytes())).read()   # a readable gzip


def test_the_narrowed_ranges_hold_the_20_best_fits_widened_and_kept_inside_the_full_ranges(mod, tmp_path):
    rows = [HEADER]
    # 25 scored runs: the 20 best have insertion rates 1e-11 to 2.9e-11 and deletion rates down to 1e-17
    for i in range(25):
        rows.append(composite_row(f"{1 + 0.1 * i:.1f}e-11", "1e-17" if i == 3 else "4e-13",
                                  20 + i, 9 if i == 0 else 4, 1, 1, 1, 1 + 0.01 * i))
    rows.append(composite_row("5e-10", "5e-10", 95, 10, 0, 0, 0, 0.0))   # not scored, however low
    table = tmp_path / "composite_full.tsv"
    table.write_text("\n".join(rows) + "\n")
    assert mod.demo_ranges(table) == {
        "DEMO_INS": "5.2e-11 5.6e-12",   # 2.9e-11 x 10^0.25 and 1e-11 / 10^0.25
        "DEMO_DEL": "7.1e-13 1e-17",     # the low end stops at the full range's
        "DEMO_SR": "15 44 5",            # 20 to 39, one step wider
        "DEMO_K": "3 10 1"}              # 4 to 9, one step wider, at most 10


def test_expected_is_built_from_the_runs(mod, trees, tmp_path):
    demo, full = trees
    out = tmp_path / "out"
    logs = [tmp_path / "ann_1.log", tmp_path / "ann_2.log"]
    logs[0].write_text("FP-correction complete (2 attempt(s), total 24:30).\n")
    logs[1].write_text("noise\nFP-correction complete (1 attempt(s), total 1:01:00).\n")
    assert mod.main(["expected", "--demo", str(demo), "--full", str(full), "--out", str(out),
                     "--species", "Atha", "Chis", "--ann-logs", *map(str, logs)]) == 0
    exp = out / "expected"
    assert (exp / "genome_sizes.tsv").read_text() == "species\taccession\tbp\nAtha\ta1\t900\nChis\tc1\t1200\nChis\tc2\t800\n"
    assert (exp / "library_summary.tsv").read_text() == (
        "class\tsuperfamily\trecords\nLTR\tCopia\t2\nLTR\tGypsy\t1\nMITE\tDTA\t1\n")
    assert (exp / "ancestor.env").read_text() == "ancestor.env\n"
    assert (out / "full_results" / "all_runs.tsv").read_bytes() == (full / "work/search/training_data.tsv").read_bytes()
    assert (exp / "search_summary.tsv").read_text() == "round\truns\thits\n0\t2\t1\n1\t1\t1\n"
    # the ten best: scored runs only, best first
    top = (exp / "composite_full_top10.tsv").read_text().splitlines()
    assert top[0] == HEADER and [ln.split("\t")[0] for ln in top[1:]] == ["1e-11", "2e-11"]
    assert "2 runs on target scored" in (exp / "fit_summary.txt").read_text()
    checks = dict(ln.split("\t")[:2] for ln in (exp / "fit_checks.tsv").read_text().splitlines()[1:])
    for key, value in {
            "runs_in_the_search": "3", "runs_on_target": "2",
            "deletions_best_fit": "0", "runs_on_target_with_no_deletion": "1",
            "deletions_on_target_max": "7", "deletion_rate_of_that_run": "3e-12",
            "bp_removed_by_that_run": "1250", "removals_logged_by_that_run": "3",
            "mite_fragment_max_bp_burnin": "200", "removals_200bp_or_less_in_that_run": "2",
            # by deletion: none under 1e-13, both at 1e-12 or more; the first run deleted nothing
            "runs_on_target_low_deletion": "0", "insertion_rate_low_deletion_min": "NA",
            "runs_on_target_high_deletion": "2", "insertion_rate_high_deletion_min": "1e-11",
            "insertion_rate_high_deletion_max": "2e-11", "score_high_deletion_max": "1.500",
            "score_no_deletion_min": "0.900", "intact_ltr_rts_no_deletion_max": "2",
            "deletion_rate_ten_best_min": "2e-12", "deletions_ten_best_max": "7",
            "runs_on_target_inserting_over_1.5e-11": "1",
            "genome_bp_chis": "2000", "intact_ltr_rts_chis": "2", "intact_ltr_bp_chis": "900",
            "intact_ltr_rts_best_fit": "2", "times_chis_by_count_best_fit": "1.00",
            "median_p_distance_chis": "0.0200", "median_p_distance_best_fit": "0.0300",
            "median_p_distance_on_target_max": "0.0600",
            "intact_ltr_rts_burnin": "1", "intact_ltr_bp_burnin": "400", "genome_bp_burnin": "1200",
            # (1100 - 400) / (2200 - 1200), as LTR_peel measures both
            "growth_share_intact_best_fit": "0.70",
            # the BED's intact LTR-RTs: e0.1 on chr1 and e0.1 on chr2, not the solo-LTR
            "true_intact_ltr_rts_burnin": "1", "true_intact_ltr_rts_best_fit": "2",
            "true_intact_ltr_bp_best_fit": "1100", "found_by_ltr_peel_best_fit_by_count": "1.00",
            "true_intact_gain_per_growth_best_fit": "0.600",
            "ltr_peel_genomes_on_target": "2", "ltr_peel_genomes_with_second_pass": "1",
            "ltr_peel_minutes_per_genome_median": "42.8"}.items():
        assert checks[key] == value, (key, checks[key])


def test_log_excerpts_leave_out_this_computers_folders_and_progress_lines(mod, trees, tmp_path):
    demo, full = trees
    logs = demo / "work" / "logs"
    logs.mkdir()
    for n in ("01", "02", "03", "04", "05", "06", "07"):
        (logs / f"{n}.log").write_text(f"== step {n}: something (2026-01-01 00:00:00)\n== step {n} done in 0 min\n")
    (logs / "00.log").write_text("== step 00: get the tools (2026-01-01 00:00:00)\nPrinTE 9.9.9 has no published image yet\n"
                                 "PrinTE 9.9.9\nLTR_peel commit: abc\n== step 00 done in 4 min\n")
    (logs / "08.log").write_text(
        "== step 08: evolve (2026-01-01 00:00:00)\n"
        "To run:  nohup apptainer exec /scratch/someone/PrinTE/examples/arabidopsis/printe.sif bash x.sh\n"
        "[INFO] Host: node123.cluster.example.edu\n"
        "[harvest] $ /opt/conda/bin/python -m printe.grid.guided_search harvest --run-dir .\n"
        "Running: 1/10 (10.0%) | ETA 0:01\rRunning: 2/10 (20.0%) | ETA 0:01\n"
        "  7 stopped early (no gen300_final.fasta.fai): insertion_rates_1_x, insertion_rates_2_x and 5 more\n"
        "  1 finished: insertion_rates_3_x\n"
        "  hit 1   \n== step 08 done in 4 min\n")
    notes = tmp_path / "notes"
    notes.mkdir()
    (notes / "header.txt").write_text("# header\n")
    (notes / "search.txt").write_text("## our search\nround 0 harvested\n")
    out = tmp_path / "out"
    assert mod.main(["expected", "--demo", str(demo), "--out", str(out), "--notes", str(notes),
                     "--species", "Atha", "Chis"]) == 0
    text = (out / "expected" / "log_excerpts.txt").read_text()
    assert text.startswith("# header\n\n## Step 0: work/logs/00.log")
    assert "PrinTE 9.9.9\nLTR_peel commit: abc\n== step 00 done in 4 min" in text
    assert "has no published image" not in text
    step8 = text.split("## Step 8: work/logs/08.log\n")[1].split("\n\n")[0].splitlines()
    assert step8 == ["== step 08: evolve (2026-01-01 00:00:00)",
                     "[harvest] $ /opt/conda/bin/python -m printe.grid.guided_search harvest --run-dir .",
                     "  7 stopped early (no gen300_final.fasta.fai): ...",
                     "  1 finished: insertion_rates_3_x",
                     "  hit 1", "== step 08 done in 4 min"]
    assert text.rstrip().endswith("## our search\nround 0 harvested")
