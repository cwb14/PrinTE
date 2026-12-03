#!/usr/bin/env python3
"""Rebuild the Arabidopsis tutorial's stored results from finished runs.

The tutorial's page (examples/arabidopsis/README.md) shows our results, and the tests hold
the page to the files in examples/arabidopsis/expected/. When a release changes what the
steps give, run the tutorial again and rebuild them, in this order:

 1. In a copy of examples/arabidopsis (DEMO):       bash run_all.sh --until 07
 2. In a copy of DEMO (FULL), the full search:      FULL=1 N_RUNS=100 bash run_all.sh --from 08
    then Step 10 again with count and bp weighted:  mv work/score work/score_main
        FULL=1 ALPHAS="1 1 10 1" bash steps/10_score.sh
        mv work/score work/score_count_bp; mv work/score_main work/score
 3. The download for Step 10 and the tutorial's narrowed ranges:
        python scripts/tutorial_results.py bundle FULL -o full_results.tar.gz
        python scripts/tutorial_results.py ranges FULL
    Put the ranges in config.sh (DEMO_*), here and in DEMO, and full_results.tar.gz with
    its .sha256 in DEMO/full_results/.
 4. In DEMO, the rest of the tutorial:              bash run_all.sh --from 08
 5. The stored results:
        python scripts/tutorial_results.py expected --demo DEMO --full FULL --out examples/arabidopsis
    then update the numbers on the page, and attach full_results.tar.gz to the release.

DEMO and FULL are examples/arabidopsis folders (the ones that hold work/). 'expected' needs
PrinTE importable (it counts the true LTR-RTs of a simulated genome as PrinTE classifies
them); the rest is standard library only.
"""

import argparse
import gzip
import hashlib
import io
import json
import re
import shutil
import statistics
import sys
import tarfile
from pathlib import Path

RUN = "insertion_rates_{}_deletion_rates_{}_solo_ratio_{}_length_bias_{}"


def read_tsv(path):
    """Rows of a tab-separated table as dicts; CRLF line ends and a leading '#' are dropped."""
    with open(path, newline="") as f:
        text = f.read().replace("\r\n", "\n")
    lines = [ln for ln in text.split("\n") if ln]
    header = lines[0].lstrip("#").split("\t")
    return [dict(zip(header, ln.split("\t"))) for ln in lines[1:]]


def fai_bp(path):
    return sum(int(ln.split("\t")[1]) for ln in Path(path).read_text().splitlines() if ln)


def ltr_table(path):
    """(count, bp, sorted p-distances) of an LTR_peel table (full, or cut to seq_id and p_dist)."""
    rows = read_tsv(path)
    bp = 0
    for r in rows:
        m = re.match(r".*:(\d+)-(\d+)", r["seq_id"])
        bp += int(m.group(2)) - int(m.group(1)) + 1
    return len(rows), bp, sorted(float(r["p_dist"]) for r in rows)


def copy(src, dst):
    shutil.copyfile(src, dst)
    print(f"  {dst.name}")


def write(dst, text):
    dst.write_text(text)
    print(f"  {dst.name}")


# --- the tutorial run (FULL=0) ------------------------------------------------------------------

def demo_steps_1_to_7(work, out, species):
    rows = ["species\taccession\tbp"]
    for sp in species:
        for ln in (work / "genomes" / f"{sp}.fa.fai").read_text().splitlines():
            name, bp = ln.split("\t")[:2]
            rows.append(f"{sp}\t{name}\t{bp}")
    write(out / "genome_sizes.tsv", "\n".join(rows) + "\n")
    copy(work / "ltr" / "ltr_summary.tsv", out / "ltr_summary.tsv")
    for name in ("ancestor.env", "ancestor.LTR.bins.freq", "node_map.tsv",
                 "ancestral_genome_size.ancestral_genome_sizes.tsv",
                 "ancestral_ltrrt_size.ancestral_genome_sizes.tsv"):
        copy(work / "anc" / name, out / name)
    copy(work / "lib" / "ratios.tsv", out / "ratios.tsv")
    counts = {}
    for ln in (work / "lib" / "lib_clean.fa").read_text().splitlines():
        if ln.startswith(">"):
            cls = ln.split()[0].rsplit("#", 1)[1].split("/")
            counts[(cls[0], cls[1])] = counts.get((cls[0], cls[1]), 0) + 1
    rows = ["class\tsuperfamily\trecords"] + [f"{c}\t{s}\t{n}" for (c, s), n in sorted(counts.items())]
    write(out / "library_summary.tsv", "\n".join(rows) + "\n")
    copy(work / "burnin" / "burnin.stat", out / "burnin.stat")
    copy(work / "burnin" / "benchmark.txt", out / "benchmark.txt")


def demo_steps_8_to_10(work, out):
    copy(work / "search" / "training_data.tsv", out / "demo_harvest.tsv")
    copy(work / "score" / "composite_yours.tsv", out / "composite_yours.tsv")
    log = (work / "logs" / "10.log").read_text().splitlines()
    start = max(i for i, ln in enumerate(log) if ln.startswith("best fit: "))
    end = next(i for i in range(start, len(log)) if log[i].startswith("wrote "))
    write(out / "score_demo.txt", "\n".join(log[start:end]) + "\n")


# --- the full search (FULL=1) -------------------------------------------------------------------

def scored(path):
    """Rows of a composite table that were scored from their own LTR-RT table, best first."""
    rows = [r for r in read_tsv(path) if float(r["exp_genome_size"]) > 0]
    return sorted(rows, key=lambda r: float(r["Composite"]))   # stable, as 'sort -s -k20,20g'


def top10(src, dst):
    """The header and the ten best scored rows of a composite table, line ends as printe-score
    wrote them."""
    text = src.read_bytes().decode()
    end = "\r\n" if "\r\n" in text else "\n"
    lines = text.splitlines()
    rows = [ln for ln in lines[1:] if float(ln.split("\t")[9]) > 0]
    rows.sort(key=lambda ln: float(ln.split("\t")[19]))
    dst.write_bytes((end.join([lines[0], *rows[:10]]) + end).encode())
    print(f"  {dst.name}")


def full_search(work, out, full_results):
    copy(work / "search" / "training_data.tsv", full_results / "all_runs.tsv")
    runs = read_tsv(work / "search" / "training_data.tsv")
    rounds = sorted({int(r["round"]) for r in runs})
    rows = ["round\truns\thits"]
    for n in rounds:
        of = [r for r in runs if int(r["round"]) == n]
        rows.append(f"{n}\t{len(of)}\t{sum(r['direction'] == 'hit' for r in of)}")
    write(out / "search_summary.tsv", "\n".join(rows) + "\n")
    top10(work / "score" / "composite_full.tsv", out / "composite_full_top10.tsv")
    if (work / "score_count_bp" / "composite_full.tsv").is_file():
        top10(work / "score_count_bp" / "composite_full.tsv", out / "composite_full_count_bp_top10.tsv")
    fits = scored(work / "score" / "composite_full.tsv")
    best = fits[0]
    alphas = " ".join(f"{float(best[k]):g}" for k in (
        "alpha_sample_count", "alpha_cumulative_length", "alpha_distribution", "alpha_genome_size"))
    text = (f"Best fit of our full search (lowest Composite = closest to Chis; alphas {alphas}), "
            f"{len(fits)} runs on target scored\n"
            f"insertion rate {best['insertion_rate']}  deletion rate {best['deletion_rate']}  "
            f"solo-LTR % {best['solo_ratio']}  length bias {best['length_bias']}  Composite {best['Composite']}\n"
            f"{'':16s}{'Chis':>12s}{'best fit':>12s}\n")
    for label, a, b in (("LTR-RTs", "ref_ltr_rt_count", "exp_ltr_rt_count"),
                        ("LTR-RT bp", "ref_cumulative_length", "exp_cumulative_length"),
                        ("genome bp", "ref_genome_size", "exp_genome_size")):
        text += f"{label:16s}{best[a]:>12s}{best[b]:>12s}\n"
    write(out / "fit_summary.txt", text)


def run_dir(search, row):
    return search / RUN.format(row["insertion_rate"], row["deletion_rate"], row["solo_ratio"], row["length_bias"])


def deletions(run):
    """TE deletions of a run: Actual_TE_deletions summed over the snapshots of pipeline.report."""
    return sum(int(r["Actual_TE_deletions"]) for r in read_tsv(run / "pipeline.report"))


def removals(run):
    """bp of each '(removed N bases)' line of a run's pipeline.log."""
    return [int(n) for n in re.findall(r"\(removed (\d+) bases\)", (run / "pipeline.log").read_text())]


def true_intact_ltr(bed):
    """(count, bp) of the intact LTR-RTs of a PrinTE BED: the features of class LTR that
    printe.te_classify sorts as intact (whole copies; one split by a later insertion is not)."""
    from printe import te_classify as tc
    ids, bp = set(), 0
    for f in tc.classify(tc.read_bed(str(bed))):
        if f.category is tc.Category.INTACT and (f.parsed.family or ("", ""))[0] == "LTR":
            ids.add((f.chrom, f.eid))   # an element ID is unique within its chromosome
            bp += f.end - f.start
    return len(ids), bp


def g(x, digits=4):
    return f"{x:.{digits}g}"


def fit_checks(full, demo, ann_logs, out):
    """expected/fit_checks.tsv: the numbers the tutorial's page quotes about the full search,
    each with how it was computed."""
    search, score = full / "search", full / "score"
    fits = scored(score / "composite_full.tsv")
    best = fits[0]
    n = len(fits)
    on = f"work/score/composite_full.tsv of Step 10 (our {n} runs on target)"
    rows = []

    def add(key, value, how):
        rows.append(f"{key}\t{value}\t{how}")

    def span(key, values, how, fmt=str):
        values = list(values)
        add(f"{key}_min", fmt(min(values)) if values else "NA", how)
        add(f"{key}_max", fmt(max(values)) if values else "NA", "same")

    add("runs_in_the_search", len(read_tsv(search / "training_data.tsv")), "rows of work/search/training_data.tsv")
    add("runs_on_target", n, f"rows of {on}")
    span("insertion_rate_on_target", [float(r["insertion_rate"]) for r in fits],
         f"per bp per generation; {on}", lambda v: g(v))
    span("deletion_rate_on_target", [float(r["deletion_rate"]) for r in fits], "same", lambda v: g(v))
    span("score_on_target", [float(r["Composite"]) for r in fits],
         "Composite, ALPHAS 0 0 10 1, lower is closer; same file", lambda v: f"{v:.3f}")

    dels = {id(r): deletions(run_dir(search, r)) for r in fits}
    add("deletions_best_fit", dels[id(best)],
        "TE deletions in the run: Actual_TE_deletions summed over the snapshots of its pipeline.report")
    add("runs_on_target_with_no_deletion", sum(v == 0 for v in dels.values()), "same, runs on target with 0")
    add("runs_on_target_with_under_10_deletions", sum(v < 10 for v in dels.values()),
        "same, runs on target with fewer than 10")
    add("deletions_on_target_median", g(statistics.median(dels.values())), "same, median over the runs on target")
    most = max(fits, key=lambda r: dels[id(r)])
    add("deletions_on_target_max", dels[id(most)], "same, the run on target with the most deletions")
    add("deletion_rate_of_that_run", g(float(most["deletion_rate"])), "per bp per generation")
    add("solo_ltr_percent_of_that_run", most["solo_ratio"], "its solo-LTR %")
    add("length_bias_of_that_run", most["length_bias"], "its length bias")
    cut = removals(run_dir(search, most))
    burnin_bed = [ln.split("\t") for ln in (demo / "burnin" / "burnin.bed").read_text().splitlines()]
    frag_max = max(int(r[2]) - int(r[1]) for r in burnin_bed if r[3].split("#")[0].endswith("_FRAG"))
    add("bp_removed_by_that_run", sum(cut), "sum of the '(removed N bases)' lines in its pipeline.log")
    add("removals_logged_by_that_run", len(cut), "those lines (one line can cover a nest group of several deletions)")
    short = sum(c <= frag_max for c in cut)
    add(f"removals_{frag_max}bp_or_less_in_that_run", short, "of those lines, removals no longer than a MITE fragment")
    add(f"share_{frag_max}bp_or_less_in_that_run", f"{short / len(cut):.3f}" if cut else "NA", "same, as a share")
    add("mite_fragment_max_bp_burnin", frag_max, "longest _FRAG entry in work/burnin/burnin.bed (BED end - start)")

    # The runs on target by how much they delete, and where the best fits lie
    rate = {k: (lambda r, k=k: float(r[k])) for k in ("insertion_rate", "deletion_rate", "Composite")}
    low = [r for r in fits if rate["deletion_rate"](r) < 1e-13]
    high = [r for r in fits if rate["deletion_rate"](r) >= 1e-12]
    none = [r for r in fits if dels[id(r)] == 0]
    add("runs_on_target_low_deletion", len(low), f"runs on target with a deletion rate under 1e-13; {on}")
    span("insertion_rate_low_deletion", map(rate["insertion_rate"], low), "their insertion rates", lambda v: g(v, 3))
    span("score_low_deletion", map(rate["Composite"], low), "their scores", lambda v: f"{v:.3f}")
    add("runs_on_target_high_deletion", len(high), "runs on target with a deletion rate of 1e-12 or more")
    span("insertion_rate_high_deletion", map(rate["insertion_rate"], high), "their insertion rates", lambda v: g(v, 3))
    span("score_high_deletion", map(rate["Composite"], high), "their scores", lambda v: f"{v:.3f}")
    span("score_no_deletion", map(rate["Composite"], none), "scores of the runs on target with 0 deletions",
         lambda v: f"{v:.3f}")
    span("intact_ltr_rts_no_deletion", (int(r["exp_ltr_rt_count"]) for r in none), "their intact LTR-RTs")
    span("insertion_rate_ten_best", map(rate["insertion_rate"], fits[:10]), "the ten best fits", lambda v: g(v, 3))
    span("deletion_rate_ten_best", map(rate["deletion_rate"], fits[:10]), "same", lambda v: g(v, 3))
    span("deletions_ten_best", (dels[id(r)] for r in fits[:10]), "same, TE deletions in the run")
    add("runs_on_target_inserting_over_1.5e-11", sum(rate["insertion_rate"](r) > 1.5e-11 for r in fits),
        "runs on target with an insertion rate above 1.5e-11")

    chis_n, chis_bp, chis_p = ltr_table(demo / "ltr" / "Chis_depth0_clean_ltr.tsv")
    chis_genome = fai_bp(demo / "genomes" / "Chis.fa.fai")
    add("genome_bp_chis", chis_genome, "work/genomes/Chis.fa.fai")
    add("genome_bp_best_fit", best["exp_genome_size"], f"exp_genome_size; {on}")
    span("genome_bp_on_target", [int(r["exp_genome_size"]) for r in fits], "same")
    add("intact_ltr_rts_chis", chis_n, "rows of work/ltr/Chis_depth0_clean_ltr.tsv")
    add("intact_ltr_rts_best_fit", best["exp_ltr_rt_count"], f"exp_ltr_rt_count; {on}")
    span("intact_ltr_rts_on_target", [int(r["exp_ltr_rt_count"]) for r in fits], "same")
    add("intact_ltr_bp_chis", chis_bp, "sum of LTR-RT lengths in work/ltr/Chis_depth0_clean_ltr.tsv")
    add("intact_ltr_bp_best_fit", best["exp_cumulative_length"], f"exp_cumulative_length; {on}")
    span("intact_ltr_bp_on_target", [int(r["exp_cumulative_length"]) for r in fits], "same")
    add("times_chis_by_count_best_fit", f"{int(best['exp_ltr_rt_count']) / chis_n:.2f}", f"intact LTR-RTs / Chis's {chis_n}")
    span("times_chis_by_count_on_target", [int(r["exp_ltr_rt_count"]) / chis_n for r in fits], "same", lambda v: f"{v:.2f}")
    add("times_chis_by_bp_best_fit", f"{int(best['exp_cumulative_length']) / chis_bp:.2f}", f"intact LTR-RT bp / Chis's {chis_bp}")
    span("times_chis_by_bp_on_target", [int(r["exp_cumulative_length"]) / chis_bp for r in fits], "same", lambda v: f"{v:.2f}")

    ge = re.search(r"gen(\d+)_final", next(run_dir(search, best).glob("gen*_final.fasta.fai")).name).group(1)
    medians = {id(r): statistics.median(ltr_table(run_dir(search, r) / f"gen{ge}_LTR_depth0_clean_ltr.tsv")[2])
               for r in fits}
    add("median_p_distance_chis", f"{statistics.median(chis_p):.4f}", "median of the p_dist column, work/ltr/Chis_depth0_clean_ltr.tsv")
    add("median_p_distance_best_fit", f"{medians[id(best)]:.4f}", "same, the best fit's table")
    span("median_p_distance_on_target", list(medians.values()), "same, each run on target", lambda v: f"{v:.4f}")

    b_n, b_bp, _ = ltr_table(demo / "burnin" / "burnin_depth0_clean_ltr.tsv")
    b_genome = fai_bp(demo / "burnin" / "burnin.fasta.fai")
    add("intact_ltr_rts_burnin", b_n, "rows of work/burnin/burnin_depth0_clean_ltr.tsv (Step 7)")
    add("intact_ltr_bp_burnin", b_bp, "sum of LTR-RT lengths in the same table")
    add("genome_bp_burnin", b_genome, "work/burnin/burnin.fasta.fai")

    def share(bp, genome):
        return (bp - b_bp) / (genome - b_genome)

    how = "(intact LTR-RT bp - the burn-in's) / (genome bp - the burn-in's), both as LTR_peel measures them"
    add("growth_share_intact_chis", f"{share(chis_bp, chis_genome):.2f}", how)
    add("growth_share_intact_best_fit", f"{share(int(best['exp_cumulative_length']), int(best['exp_genome_size'])):.2f}", "same")
    span("growth_share_intact_on_target",
         [share(int(r["exp_cumulative_length"]), int(r["exp_genome_size"])) for r in fits], "same, each run on target",
         lambda v: f"{v:.2f}")

    t0_n, t0_bp = true_intact_ltr(demo / "burnin" / "burnin.bed")
    t_n, t_bp = true_intact_ltr(run_dir(search, best) / f"gen{ge}_final.bed")
    add("true_intact_ltr_rts_burnin", t0_n, "work/burnin/burnin.bed: intact LTR-RTs as PrinTE placed them")
    add("true_intact_ltr_bp_burnin", t0_bp, "their bp (BED end - start)")
    add("true_intact_ltr_rts_best_fit", t_n,
        f"the best fit's PrinTE BED (gen{ge}_final.bed, not in our download): its intact LTR-RTs (whole copies; one split by a later insertion is not counted)")
    add("true_intact_ltr_bp_best_fit", t_bp, "their bp (BED end - start)")
    add("found_by_ltr_peel_best_fit_by_count", f"{int(best['exp_ltr_rt_count']) / t_n:.2f}", f"{best['exp_ltr_rt_count']} / true count")
    add("found_by_ltr_peel_best_fit_by_bp", f"{int(best['exp_cumulative_length']) / t_bp:.2f}", f"{best['exp_cumulative_length']} / true bp")
    add("true_intact_gain_per_growth_best_fit", f"{(t_bp - t0_bp) / (int(best['exp_genome_size']) - b_genome):.3f}",
        f"(true intact LTR-RT bp - the burn-in's {t0_bp}) / (genome bp - the burn-in's)")

    if ann_logs:
        done = []
        for path in ann_logs:
            for attempts, took in re.findall(r"FP-correction complete \((\d+) attempt\(s\), total ([\d:]+)\)", path.read_text(errors="replace")):
                seconds = 0
                for part in took.split(":"):      # m:ss, or h:mm:ss
                    seconds = 60 * seconds + int(part)
                done.append((int(attempts), seconds / 60))
        add("ltr_peel_genomes_on_target", len(done),
            "Step 9 of our full search, 8 threads per genome: 'FP-correction complete' lines of the LTR_peel logs")
        add("ltr_peel_genomes_with_second_pass", sum(a == 2 for a, _ in done), "of those, '2 attempt(s)'")
        add("ltr_peel_minutes_per_genome_median", f"{statistics.median(t for _, t in done):.1f}", "same lines, total time")
        span("ltr_peel_minutes_per_genome", [t for _, t in done], "same", lambda v: f"{v:.1f}")
    write(out / "fit_checks.tsv", "key\tvalue\thow\n" + "\n".join(rows) + "\n")


def demo_ranges(composite, full_ins="1e-9 1e-17", full_del="1e-9 1e-17", full_sr="5 95 5", full_k="0 10 1"):
    """The tutorial's narrowed ranges (DEMO_* of config.sh): the region holding the 20 best
    fits of the full search, widened by 0.25 decades (rates) or one step (solo-LTR %, length
    bias), kept inside the full ranges; rates to two significant digits."""
    top = scored(composite)[:20]

    def rate(col, full):
        hi_full, lo_full = (float(x) for x in full.split())
        values = [float(r[col]) for r in top]
        hi = min(max(values) * 10 ** 0.25, hi_full)
        lo = max(min(values) / 10 ** 0.25, lo_full)
        return f"{float(f'{hi:.1e}'):g} {float(f'{lo:.1e}'):g}".replace("e-0", "e-")

    def stepped(col, full):
        start, end, step = (int(x) for x in full.split())
        values = [int(float(r[col])) for r in top]
        return f"{max(min(values) - step, start)} {min(max(values) + step, end)} {step}"

    return {"DEMO_INS": rate("insertion_rate", full_ins), "DEMO_DEL": rate("deletion_rate", full_del),
            "DEMO_SR": stepped("solo_ratio", full_sr), "DEMO_K": stepped("length_bias", full_k)}


def on_target(search):
    """Folders of the runs that finished inside the size band: the 'hit' rows of
    training_data.tsv, in its order."""
    return [RUN.format(r["ins"], r["del"], r["sr"], r["k"])
            for r in read_tsv(search / "training_data.tsv")
            if r["source"] == "completed" and r["direction"] == "hit"]


def bundle(full, target, ancestor, dst):
    """full_results.tar.gz, which Step 10 scores a reader's runs next to: for each run on
    target its final genome's index (.fai) and its LTR-RT table cut to seq_id and p_dist, plus
    manifest.tsv, all_runs.tsv and round0_combos.tsv. The same content gives the same bytes.
    Also writes full_results.sha256 beside it."""

    search = full / "search"
    ge = json.loads((search / "search_state.json").read_text())["ge"]
    files = {"manifest.tsv": f"target\tancestor\tge\n{target}\t{ancestor}\t{ge}\n".encode(),
             "all_runs.tsv": (search / "training_data.tsv").read_bytes(),
             "round0_combos.tsv": (search / "round0_combos.tsv").read_bytes()}
    runs = on_target(search)
    for run in runs:
        files[f"{run}/gen{ge}_final.fasta.fai"] = (search / run / f"gen{ge}_final.fasta.fai").read_bytes()
        rows = read_tsv(search / run / f"gen{ge}_LTR_depth0_clean_ltr.tsv")
        table = "#seq_id\tp_dist\n" + "".join(f"{r['seq_id']}\t{r['p_dist']}\n" for r in rows)
        files[f"{run}/gen{ge}_LTR_depth0_clean_ltr.tsv"] = table.encode()
    raw = io.BytesIO()
    with tarfile.open(fileobj=raw, mode="w", format=tarfile.PAX_FORMAT) as tar:
        for d in sorted(runs):
            info = tarfile.TarInfo(d)
            info.type, info.mode = tarfile.DIRTYPE, 0o755
            tar.addfile(info)
        for name in sorted(files):
            info = tarfile.TarInfo(name)
            info.size, info.mode = len(files[name]), 0o644
            tar.addfile(info, io.BytesIO(files[name]))
    with open(dst, "wb") as f, gzip.GzipFile(fileobj=f, mode="wb", mtime=0, filename="") as gz:
        gz.write(raw.getvalue())
    digest = hashlib.sha256(dst.read_bytes()).hexdigest()
    (dst.parent / "full_results.sha256").write_text(f"{digest}  {dst.name}\n")
    print(f"  {dst.name}: {len(runs)} runs on target, {dst.stat().st_size / 1e6:.1f} MB, sha256 {digest}")


def pick(path, patterns):
    """Lines of a log that match any of the patterns, in order."""
    rx = re.compile("|".join(patterns))
    return [ln for ln in path.read_text(errors="replace").splitlines() if rx.search(ln)]


STEP = r"^== step"
PEEL = [STEP, r"^LTR_peel on ", r"--ltr-timeout .* cut short", r"FP fraction: ", r"masked .* bp -> N",
        r"FP-correction complete"]


def log_excerpts(demo, full, extra, out):
    """expected/log_excerpts.txt: the log lines behind numbers the page quotes. Lines that
    name this computer (its host name, the folder the run was in) and progress lines are
    left out, and a list of run names is cut to '...'."""
    logs = demo / "logs"
    parts = [extra["header"]]
    # a folder of the computer the run was on: an absolute path, other than the image's /opt
    folder = re.compile(r"(?<![\w.])/(?!opt/)[\w.-]+/[\w.-]+/")

    def section(title, lines):
        keep = [re.sub(r": insertion_rates_\S+(, insertion_rates_\S+)+( and \d+ more)?$", ": ...", ln.rstrip())
                for ln in lines
                if not ln.startswith(("[INFO] Host:", "Running: ")) and not folder.search(ln)]
        parts.append("\n".join([f"## {title}", *keep]))

    if extra.get("step0"):
        parts.append(extra["step0"])
    found = pick(logs / "00.log", [STEP, r"^PrinTE \d+\.\d+\.\d+$", r"^LTR_peel commit"])
    section("Step 0: work/logs/00.log, start, the two versions, end", found[:1] + found[-3:])
    for n, what in (("01", "Step 1"), ("02", "Step 2")):
        section(f"{what}: work/logs/{n}.log, start and end", pick(logs / f"{n}.log", [STEP]))
    section("Step 3: work/logs/03.log, per genome: the searches the 300 s limit cut short, the false-positive check, the total time",
            pick(logs / "03.log", PEEL))
    section("Step 4: work/logs/04.log, start, LTR-RT ages read and used (p-distance up to 0.15), end",
            pick(logs / "04.log", [STEP, r"values read from column", r"total_values_read"]))
    section("Step 5: work/logs/05.log", (logs / "05.log").read_text().splitlines())
    section("Step 6: work/logs/06.log", (logs / "06.log").read_text().splitlines())
    section("Step 7: work/logs/07.log, LTR_peel on the burn-in", pick(logs / "07.log", PEEL))
    if extra.get("step7_again"):
        parts.append(extra["step7_again"])
    if (logs / "08.log").is_file():
        section("Step 8: work/logs/08.log", (logs / "08.log").read_text().splitlines())
    if extra.get("search"):
        parts.append(extra["search"])
    if (logs / "09.log").is_file():
        section("Step 9: work/logs/09.log", pick(logs / "09.log", PEEL + [r"finished runs? to re-annotate"]))
    if (logs / "10.log").is_file():
        section("Step 10: work/logs/10.log", (logs / "10.log").read_text().splitlines())
    if full is not None and (full / "logs" / "10.log").is_file():
        # from the count of runs scored to the end of the report on the fit maps (the last
        # line of '=' signs); the progress line in between is left out
        lines = (full / "logs" / "10.log").read_text().splitlines()
        # the first scoring only: the log also holds the one with count and bp weighted
        lines = lines[:next(i for i, ln in enumerate(lines) if ln.startswith("== step 10 done"))]
        first = next(i for i, ln in enumerate(lines) if re.match(r"Found \d+ dirs", ln))
        last = max(i for i, ln in enumerate(lines) if ln and set(ln) == {"="})
        section("Step 10 of our full search (FULL=1): the runs scored, the best fits, and the report on the fit maps",
                lines[first:last + 1])
    if extra.get("resources"):
        parts.append(extra["resources"])
    write(out / "log_excerpts.txt", "\n\n".join(parts) + "\n")


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="command", required=True)

    p = sub.add_parser("expected", help="write expected/ and full_results/all_runs.tsv")
    p.add_argument("--demo", type=Path, required=True, help="examples/arabidopsis of the tutorial run")
    p.add_argument("--full", type=Path, help="examples/arabidopsis of the full search")
    p.add_argument("--out", type=Path, required=True, help="examples/arabidopsis to write into")
    p.add_argument("--species", nargs="+", default=["Atha", "Aare", "Ahal", "Alyr", "Chis"],
                   help="tree tips, in config.sh's order (default: the tutorial's five)")
    p.add_argument("--ann-logs", type=Path, nargs="*", default=[],
                   help="logs of the LTR_peel runs on the full search's genomes, when they are not "
                        "in FULL's work/logs/09.log")
    p.add_argument("--notes", type=Path,
                   help="folder of text blocks for log_excerpts.txt: header.txt, and optionally "
                        "step0.txt, step7_again.txt, search.txt, resources.txt")

    p = sub.add_parser("bundle", help="build full_results.tar.gz and its .sha256")
    p.add_argument("full", type=Path, help="examples/arabidopsis of the full search")
    p.add_argument("-o", "--output", type=Path, default=Path("full_results.tar.gz"))
    p.add_argument("--target", default="Chis", help="TARGET of config.sh (default Chis)")
    p.add_argument("--ancestor", default="Chis,Atha", help="ANCESTOR of config.sh, comma-separated")

    p = sub.add_parser("ranges", help="print the tutorial's narrowed ranges (DEMO_* of config.sh)")
    p.add_argument("full", type=Path, help="examples/arabidopsis of the full search")

    args = ap.parse_args(argv)
    if args.command == "bundle":
        bundle(args.full / "work", args.target, args.ancestor, args.output)
    elif args.command == "ranges":
        for name, value in demo_ranges(args.full / "work" / "score" / "composite_full.tsv").items():
            print(f'{name}="{value}"')
    else:
        out = args.out / "expected"
        out.mkdir(parents=True, exist_ok=True)
        (args.out / "full_results").mkdir(exist_ok=True)
        work = args.demo / "work"
        print("tutorial run, steps 1 to 7:")
        demo_steps_1_to_7(work, out, args.species)
        if (work / "score" / "composite_yours.tsv").is_file():
            print("tutorial run, steps 8 to 10:")
            demo_steps_8_to_10(work, out)
        if args.notes:
            extra = {f.stem: f.read_text().rstrip("\n") for f in args.notes.glob("*.txt")}
            log_excerpts(work, args.full / "work" if args.full else None, extra, out)
        if args.full:
            print("full search:")
            full_search(args.full / "work", out, args.out / "full_results")
            logs = args.ann_logs or [args.full / "work" / "logs" / "09.log"]
            logs = [f for f in logs if f.is_file()]
            fit_checks(args.full / "work", work, logs, out)
    return 0


if __name__ == "__main__":
    sys.exit(main())
