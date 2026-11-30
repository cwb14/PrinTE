"""Report and plotting utilities: calc_variable_per_bp_rate, plot_indel, post-processing plotters."""
import csv
import io
import subprocess
import sys
from pathlib import Path

from printe.util import plot_indel, plot_TE_frac


def run_mod(module, *args, cwd=None):
    return subprocess.run([sys.executable, "-m", f"printe.util.{module}", *args],
                          capture_output=True, text=True, cwd=cwd)


def write_fasta(path, n_bp):
    path.write_text(">c1\n" + "A" * n_bp + "\n")


# ---- calc_variable_per_bp_rate ------------------------------------------------

REPORT = ("Generation\tTE_inserts(nest/nonnest)\tCalculated_TE_deletions\tActual_TE_deletions\n"
          "10\t50(5/45)\t10\t20\n"
          "20\t40(4/36)\t10\t10\n")


def step_log(gen, removed, inserts=50):
    """The lines of one step of pipeline.log that the rates read: the excisions TE_exciser
    made in gen<gen>_newte.fa (the genome after the step's insertions), then its output."""
    lines = [f"----- Generation {gen} using seed 1 -----",
             f"Total TE insertions performed: {inserts} (Nested: 5, Non-nested: {inserts - 5})",
             "Calculated number of TE excisions: 10", f"Selected {len(removed)} removal events."]
    for k, n in enumerate(removed):
        kind = "Partial excision: c1:0-10 reduced to c1:0-5" if k % 2 else "Full excision: c1:0-10"
        lines.append(f"{kind} (removed {n} bases)")
    lines.append("Excision (nest group consolidation): c1:0-30 joined after removing the features between them")
    lines.append(f"Updated FASTA written to gen{gen}_final.fasta")
    return "\n".join(lines) + "\n"


def test_per_bp_rates_divide_by_the_genome_each_count_was_drawn_from(tmp_path):
    (tmp_path / "pipeline.report").write_text(REPORT)
    (tmp_path / "pipeline.log").write_text(step_log(10, [100, 150]) + step_log(20, [200]))
    write_fasta(tmp_path / "burnin.fasta", 1000)
    write_fasta(tmp_path / "gen10_final.fasta", 2000)
    write_fasta(tmp_path / "gen20_final.fasta", 4000)
    proc = run_mod("calc_variable_per_bp_rate", "pipeline.report", cwd=tmp_path)
    assert proc.returncode == 0, proc.stderr
    rows = list(csv.DictReader(io.StringIO(proc.stdout), delimiter="\t"))
    # insertions: per bp of the genome the step starts from (burn-in 1000 bp, then gen10)
    assert float(rows[0]["insertion_rate"]) == float(f"{50 / 1000:.1e}")
    assert float(rows[1]["insertion_rate"]) == float(f"{40 / 2000:.1e}")
    # deletions: per bp of the genome after the step's insertions, which TE_exciser reads:
    # the final genome plus the bases its excisions removed
    assert float(rows[0]["deletion_rate"]) == float(f"{20 / (2000 + 250):.1e}")
    assert float(rows[1]["deletion_rate"]) == float(f"{10 / (4000 + 200):.1e}")
    assert float(rows[0]["deletion_rate_per_generation"]) == float(f"{20 / 10 / 2250:.1e}")
    # the genome_size column stays the size at the end of the step
    assert [r["genome_size"] for r in rows] == ["2000", "4000"]


def test_a_redone_step_counts_the_excisions_of_its_last_run(tmp_path):
    """A step redone after --continue appears twice in the log; the later run made the
    final genome, as in the report (log_to_report)."""
    (tmp_path / "pipeline.report").write_text(REPORT.splitlines(True)[0] + REPORT.splitlines(True)[1])
    (tmp_path / "pipeline.log").write_text(
        step_log(10, [999]) + "=== Resumed at today ===\n" + step_log(10, [100, 150]))
    write_fasta(tmp_path / "burnin.fasta", 1000)
    write_fasta(tmp_path / "gen10_final.fasta", 2000)
    proc = run_mod("calc_variable_per_bp_rate", "pipeline.report", cwd=tmp_path)
    assert proc.returncode == 0, proc.stderr
    row = next(csv.DictReader(io.StringIO(proc.stdout), delimiter="\t"))
    assert float(row["deletion_rate"]) == float(f"{20 / 2250:.1e}")


def test_excision_lines_of_an_earlier_printe_count_too(tmp_path):
    """Logs of PrinTE before 1.0.4 name the nest group in some excision lines."""
    (tmp_path / "pipeline.report").write_text(REPORT.splitlines(True)[0] + REPORT.splitlines(True)[1])
    (tmp_path / "pipeline.log").write_text(
        "Total TE insertions performed: 50 (Nested: 5, Non-nested: 45)\n"
        "Full excision in nest group 3: c1:0-10 (removed 100 bases)\n"
        "Partial excision in group 4: c1:20-90 reduced to 20-40 (removed 50 bases)\n"
        "Excision (nest group consolidation): Group 3 ...\n"
        "Full excision: c1:200-300 (removed 100 bases)\n"
        "Updated FASTA written to gen10_final.fasta\n")
    write_fasta(tmp_path / "burnin.fasta", 1000)
    write_fasta(tmp_path / "gen10_final.fasta", 2000)
    proc = run_mod("calc_variable_per_bp_rate", "pipeline.report", cwd=tmp_path)
    assert proc.returncode == 0, proc.stderr
    row = next(csv.DictReader(io.StringIO(proc.stdout), delimiter="\t"))
    assert float(row["deletion_rate"]) == float(f"{20 / 2250:.1e}")


def test_without_the_log_deletion_rates_are_blank_and_named_in_a_warning(tmp_path):
    (tmp_path / "pipeline.report").write_text(REPORT)
    write_fasta(tmp_path / "burnin.fasta", 1000)
    write_fasta(tmp_path / "gen10_final.fasta", 2000)
    write_fasta(tmp_path / "gen20_final.fasta", 4000)
    proc = run_mod("calc_variable_per_bp_rate", "pipeline.report", cwd=tmp_path)
    assert proc.returncode == 0, proc.stderr
    rows = list(csv.DictReader(io.StringIO(proc.stdout), delimiter="\t"))
    assert [r["deletion_rate"] for r in rows] == ["", ""]
    assert [r["deletion_rate_per_generation"] for r in rows] == ["", ""]
    assert [r["TE_deletions_per_generation"] for r in rows] == ["2.0", "1.0"]   # needs no size
    assert float(rows[1]["insertion_rate"]) == float(f"{40 / 2000:.1e}")
    assert proc.stderr.count("pipeline.log") == 1


def test_first_step_without_a_start_genome_leaves_rates_blank_and_warns(tmp_path):
    (tmp_path / "pipeline.report").write_text(
        "Generation\tTE_inserts(nest/nonnest)\tCalculated_TE_deletions\tActual_TE_deletions\n"
        "10\t50(5/45)\t10\t20\n")
    write_fasta(tmp_path / "gen10_final.fasta", 2000)
    proc = run_mod("calc_variable_per_bp_rate", "pipeline.report", cwd=tmp_path)
    assert proc.returncode == 0, proc.stderr
    row = next(csv.DictReader(io.StringIO(proc.stdout), delimiter="\t"))
    assert row["insertion_rate"] == "" and row["deletion_rate"] == ""
    assert "burnin.fasta" in proc.stderr


# ---- plot_indel -------------------------------------------------------------

def paf_line(qname, qstart, tname, tstart, cigar):
    f = [qname, "30000", str(qstart), "29000", "+", tname, "30000", str(tstart), "30000",
         "28000", "30000", "60", f"cg:Z:{cigar}"]
    return "\t".join(f) + "\n"


def test_paf_events_use_reference_columns_not_query_columns(tmp_path):
    paf = tmp_path / "x.paf"
    paf.write_text(paf_line("qchr", 5000, "rchr", 100, "10000M1000D9000M"))
    events = plot_indel.parse_paf(str(paf))
    assert events == [{"type": "D", "pos": 10100, "size": 1000, "ref": "rchr"}]


def test_paf_insertion_position_is_on_the_reference(tmp_path):
    paf = tmp_path / "x.paf"
    paf.write_text(paf_line("qchr", 7000, "rchr", 0, "4000M300I6000M"))
    events = plot_indel.parse_paf(str(paf))
    assert events == [{"type": "I", "pos": 4000, "size": 300, "ref": "rchr"}]


def test_paf_name_uses_basenames_for_genomes_given_as_paths(tmp_path, monkeypatch):
    sub = tmp_path / "genomes"
    sub.mkdir()
    ref, qry = sub / "ref.fa", sub / "qry.fa"
    ref.write_text(">a\nACGT\n")
    qry.write_text(">a\nACGT\n")
    monkeypatch.chdir(tmp_path)

    def fake_run(cmd, stdout=None, check=None):
        stdout.write("")

    monkeypatch.setattr(plot_indel.subprocess, "run", fake_run)
    paf = Path(plot_indel.run_minimap2(str(ref), str(qry)))
    assert paf.name == "ref_qry.paf"
    assert paf.exists()


# ---- post-processing plotters accept any start-file name --------------------

def bed_text(intact=True):
    rows = ["c1\t0\t100\tgene1\tNA\t+\n"]
    if intact:
        rows.append("c1\t200\t500\tFAM1#LTR/Gypsy~LTRlen:50\tATG\t+\n")
        rows.append("c1\t600\t700\tFAM1_SOLO#LTR/Gypsy~LTRlen:50\tATG\t+\n")
        rows.append("c1\t800\t900\tDNA1#DNA/DTA\tATG\t+\n")
    else:
        rows.append("c1\t800\t900\tDNA1_FRAG#DNA/DTA\tATG\t+\n")
    return "".join(rows)


def make_series(tmp_path, start_name="TEgenomeSimulator", intact=True):
    (tmp_path / f"{start_name}.bed").write_text(bed_text(intact))
    write_fasta(tmp_path / f"{start_name}.fasta", 1000)
    for gen in (10, 20):
        (tmp_path / f"gen{gen}_final.bed").write_text(bed_text(intact))
        write_fasta(tmp_path / f"gen{gen}_final.fasta", 1000)
    return start_name


def test_plot_solo_intact_accepts_a_start_file_with_any_name(tmp_path):
    start = make_series(tmp_path)
    proc = run_mod("plot_solo_intact", "--bed", f"{start}.bed", "gen10_final.bed", "gen20_final.bed",
                   "--out_prefix", "solo", cwd=tmp_path)
    assert proc.returncode == 0, proc.stderr
    assert "Skipping" not in proc.stdout
    assert (tmp_path / "solo.pdf").exists()


def test_plot_te_frac_accepts_a_start_file_with_any_name(tmp_path, monkeypatch):
    """The start file, whatever its name, is plotted as generation 0 ahead of gen10 and gen20."""
    start = make_series(tmp_path)
    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(sys, "argv", [
        "plot_TE_frac", "--bed", f"{start}.bed", "gen10_final.bed", "gen20_final.bed",
        "--fasta", f"{start}.fasta", "gen10_final.fasta", "gen20_final.fasta",
        "--feature", "Intact_TE:SoloLTR:Fragmented_TE", "--out_prefix", "frac"])
    drawn = []
    save = plot_TE_frac.plt.savefig

    def record_then_save(path, *args, **kwargs):
        if not drawn:                       # the first save is the feature-percentage plot
            ax = plot_TE_frac.plt.gca()
            drawn.append(([float(x) for x in ax.get_xticks()],
                          [label.get_text() for label in ax.get_xticklabels()]))
        save(path, *args, **kwargs)

    monkeypatch.setattr(plot_TE_frac.plt, "savefig", record_then_save)
    plot_TE_frac.main()
    assert drawn == [([0.0, 10.0, 20.0], ["0", "10", "20"])]
    assert (tmp_path / "frac.pdf").exists() and (tmp_path / "frac_pies.pdf").exists()


def test_stats_report_labels_a_start_file_as_generation_zero(tmp_path):
    start = make_series(tmp_path)
    proc = run_mod("stats_report", "--bed", f"{start}.bed", "gen10_final.bed", "gen20_final.bed",
                   "--out_prefix", "stat", cwd=tmp_path)
    assert proc.returncode == 0, proc.stderr
    header = (tmp_path / "stat_overall.tsv").read_text().splitlines()[0].split("\t")
    assert header[1:] == ["gen0000000_final_Count", "gen10_final_Count", "gen20_final_Count"]


def test_superfamily_and_category_plots_follow_a_named_start_file(tmp_path):
    start = make_series(tmp_path, start_name="my_genome")
    bed = [f"{start}.bed", "gen10_final.bed", "gen20_final.bed"]
    assert run_mod("stats_report", "--bed", *bed, "--out_prefix", "stat", cwd=tmp_path).returncode == 0
    for module in ("plot_superfamily_count", "plot_category_bar"):
        proc = run_mod(module, cwd=tmp_path)
        assert proc.returncode == 0, f"{module}: {proc.stderr}"
    assert (tmp_path / "stat_intact_plot.pdf").exists()


def test_superfamily_and_category_plots_survive_a_run_with_no_intact_te(tmp_path):
    start = make_series(tmp_path, start_name="burnin", intact=False)
    bed = [f"{start}.bed", "gen10_final.bed", "gen20_final.bed"]
    assert run_mod("stats_report", "--bed", *bed, "--out_prefix", "stat", cwd=tmp_path).returncode == 0
    for module in ("plot_superfamily_count", "plot_category_bar"):
        proc = run_mod(module, cwd=tmp_path)
        assert proc.returncode == 0, f"{module}: {proc.stderr}"


def test_vert_grid_help_says_data_points():
    proc = run_mod("plot_TE_frac", "-h")
    text = " ".join(proc.stdout.split())
    assert "data point" in text
    assert "every 10 generations" not in text


def test_solo_intact_count_numbers_a_start_file_with_any_name(tmp_path):
    from printe.util.solo_intact_count import extract_generation
    assert extract_generation("TEgenomeSimulator.bed") == 0
    assert extract_generation("/x/burnin.bed") == 0
    assert extract_generation("gen100_final.bed") == 100
    assert extract_generation("/x/gen20_final.bed") == 20


def test_genome_plot_draws_only_the_fastas_it_is_given(tmp_path, monkeypatch):
    # PrinTE passes its run's own generations; another run's gen300 here stays out.
    from unittest import mock

    import matplotlib.pyplot as plt

    from printe.util import genome_plot
    for gen, n_bp in ((100, 1000), (200, 1200), (300, 9000)):
        write_fasta(tmp_path / f"gen{gen}_final.fasta", n_bp)
    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(sys, "argv", ["genome_plot", "--fasta", "gen100_final.fasta",
                                      "gen200_final.fasta", "--output", "given.pdf"])
    with mock.patch.object(plt, "plot", wraps=plt.plot) as drawn:
        genome_plot.main()
    assert (tmp_path / "given.pdf").is_file()
    xs, ys = (list(v) for v in drawn.call_args_list[0].args[:2])
    assert xs == [1.0, 2.0] and ys == [1.0, 1.2]   # hundreds of generations, kb
    p = run_mod("genome_plot", "--fasta", "missing.fasta", cwd=tmp_path)
    assert p.returncode != 0 and "missing.fasta" in p.stdout
