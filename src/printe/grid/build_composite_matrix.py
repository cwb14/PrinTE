#!/usr/bin/env python3
import argparse
import csv
import glob
import os
import re
import subprocess
import sys
import threading
import time
from concurrent.futures import ThreadPoolExecutor, as_completed

from .compare_genomes import EXIT_NO_AGES
from .grid_utils import run_status

DIR_REGEX = re.compile(
    r"^insertion_rates_(?P<insertion_rate>[^_]+)"
    r"_deletion_rates_(?P<deletion_rate>[^_]+)"
    r"_solo_ratio_(?P<solo_ratio>[^_]+)"
    r"_length_bias_(?P<length_bias>[^_]+)$"
)

# Allow floats and scientific notation
FLOAT_RE = r"([-+]?\d*\.?\d+(?:[eE][-+]?\d+)?)"
INT_RE = r"(\d+)"

# --- Patterns for raw values ---
RAW_PATTERNS = {
    "ref_sample_count":   re.compile(r"Sample count:\s+ref=" + INT_RE),
    "exp_sample_count":   re.compile(r"Sample count:\s+ref=\d+,\s+exp=" + INT_RE),
    "ref_cumulative_length": re.compile(r"Cumulative length \(bp\):\s+ref=" + INT_RE),
    "exp_cumulative_length": re.compile(r"Cumulative length \(bp\):\s+ref=\d+,\s+exp=" + INT_RE),
    "ref_genome_size":    re.compile(r"Genome size \(bp\):\s+ref=" + INT_RE),
    "exp_genome_size":    re.compile(r"Genome size \(bp\):\s+ref=\d+,\s+exp=" + INT_RE),
    "raw_distribution":   re.compile(
        r"(?:RMS|Kolmogorov|Wasserstein)[^\n]*?distance[^\n]*?:\s*" + FLOAT_RE
    ),
}

# --- Patterns for per-metric distances ---
METRIC_PATTERNS = {
    "d_sample_count":      re.compile(r"d_sample_count.*?"      + FLOAT_RE),
    "d_cumulative_length": re.compile(r"d_cumulative_length.*?" + FLOAT_RE),
    "d_genome_size":       re.compile(r"d_genome_size.*?"       + FLOAT_RE),
    "d_distribution":      re.compile(r"d_distribution.*?"      + FLOAT_RE),
    "Composite":           re.compile(r"Composite\s*=\s*Σ[^=]*=\s*" + FLOAT_RE),
}

# --- Patterns for weights ---
WEIGHT_PATTERNS = {
    "alpha_sample_count":      re.compile(r"α_sample_count\s*=\s*"      + FLOAT_RE),
    "alpha_cumulative_length": re.compile(r"α_cumulative_length\s*=\s*" + FLOAT_RE),
    "alpha_genome_size":       re.compile(r"α_genome_size\s*=\s*"       + FLOAT_RE),
    "alpha_distribution":      re.compile(r"α_distribution\s*=\s*"      + FLOAT_RE),
}


def parse_compare_output(stdout_text):
    """Extract numeric metrics from compare_genomes.py output."""
    metrics = {}

    # Raw values
    for key, pattern in RAW_PATTERNS.items():
        m = pattern.search(stdout_text)
        if not m:
            return None
        try:
            metrics[key] = float(m.group(1))
        except ValueError:
            return None

    # Per-metric distances
    for key, pattern in METRIC_PATTERNS.items():
        m = pattern.search(stdout_text)
        if not m:
            return None
        try:
            metrics[key] = float(m.group(1))
        except ValueError:
            return None

    # Weights
    for key, pattern in WEIGHT_PATTERNS.items():
        m = pattern.search(stdout_text)
        if not m:
            return None
        try:
            metrics[key] = float(m.group(1))
        except ValueError:
            return None

    return metrics


# ---------------------------------------------------------------------------
# Progress tracker
# ---------------------------------------------------------------------------
class ProgressTracker:
    """Thread-safe progress counter with ETA."""

    def __init__(self, total):
        self.total = total
        self.completed = 0
        self.failed = 0
        self.lock = threading.Lock()
        self.start_time = time.monotonic()

    def update(self, success=True):
        with self.lock:
            self.completed += 1
            if not success:
                self.failed += 1
            self._print()

    def _print(self):
        elapsed = time.monotonic() - self.start_time
        pct = self.completed / self.total * 100
        if self.completed > 0:
            eta = elapsed / self.completed * (self.total - self.completed)
            m, s = divmod(int(eta), 60)
            eta_str = f"{m}:{s:02d}"
        else:
            eta_str = "?"
        fail_str = f" | failed {self.failed}" if self.failed else ""
        print(
            f"\rRunning: {self.completed}/{self.total} ({pct:.1f}%)"
            f" | ETA {eta_str}{fail_str}   ",
            end="",
            file=sys.stderr,
            flush=True,
        )

    def finish(self):
        elapsed = time.monotonic() - self.start_time
        m, s = divmod(int(elapsed), 60)
        print(
            f"\rCompleted {self.total} jobs in {m}:{s:02d}"
            f" ({self.total - self.failed} ok, {self.failed} failed).   ",
            file=sys.stderr,
        )


def build_compare_cmd(job):
    """Return the compare_genomes.py command line for one job tuple."""
    (d,
     insertion_rate, deletion_rate, solo_ratio, length_bias,
     exp_fasta, exp_tsv,
     compare_script, ref_tsv, ref_fasta, dist_metric, alphas, pdist_col) = job
    # Default: run the packaged module (it imports from the printe package,
    # so it cannot be launched by file path). A custom script runs by path.
    runner = [compare_script] if compare_script else ["-m", "printe.grid.compare_genomes"]
    return [
        sys.executable,  # same python interpreter
        *runner,
        "--ref-tsv", ref_tsv,
        "--exp-tsv", exp_tsv,
        "--ref-fasta", ref_fasta,
        "--exp-fasta", exp_fasta,
        "--dist-metric", dist_metric,
        "--pdist-col", str(pdist_col),
        "--alphas",
        *(str(a) for a in alphas),
    ]


def run_compare_job(job, progress=None, no_ages=None):
    """
    Run compare_genomes.py for one simulation directory.

    job is a tuple:
      (d, insertion_rate, deletion_rate, solo_ratio, length_bias,
       exp_fasta, exp_tsv,
       compare_script, ref_tsv, ref_fasta, dist_metric, alphas, pdist_col)

    Returns the composite-matrix row, or None when the run could not be scored. A run
    whose LTR table has no ages (compare_genomes exit EXIT_NO_AGES) is not a failure: its
    folder is appended to the no_ages list, when one is given, to be scored as the worst fit.
    """
    (d,
     insertion_rate, deletion_rate, solo_ratio, length_bias,
     exp_fasta, exp_tsv,
     compare_script, ref_tsv, ref_fasta, dist_metric, alphas, pdist_col) = job

    cmd = build_compare_cmd(job)

    result = subprocess.run(
        cmd,
        capture_output=True,
        text=True,
    )

    if result.returncode == EXIT_NO_AGES and no_ages is not None:
        no_ages.append(d)
        if progress:
            progress.update(success=True)
        return None

    if result.returncode != 0:
        print(
            f"\n{os.path.basename(compare_script or 'compare_genomes')} failed for {d} "
            f"(exit {result.returncode}); stderr:\n{result.stderr}",
            file=sys.stderr,
        )
        if progress:
            progress.update(success=False)
        return None

    metrics = parse_compare_output(result.stdout)
    if metrics is None:
        print(
            f"\nCould not parse metrics from {os.path.basename(compare_script or 'compare_genomes')} output for {d}",
            file=sys.stderr,
        )
        if progress:
            progress.update(success=False)
        return None

    if progress:
        progress.update(success=True)

    return [
        insertion_rate,
        deletion_rate,
        solo_ratio,
        length_bias,
        # Raw values (ref / exp)
        int(metrics["ref_sample_count"]),
        int(metrics["exp_sample_count"]),
        int(metrics["ref_cumulative_length"]),
        int(metrics["exp_cumulative_length"]),
        int(metrics["ref_genome_size"]),
        int(metrics["exp_genome_size"]),
        metrics["raw_distribution"],
        # Per-metric distances
        metrics["d_sample_count"],
        metrics["d_cumulative_length"],
        metrics["d_genome_size"],
        metrics["d_distribution"],
        # Weights
        metrics["alpha_sample_count"],
        metrics["alpha_cumulative_length"],
        metrics["alpha_genome_size"],
        metrics["alpha_distribution"],
        # Composite
        metrics["Composite"],
    ]


# Column indices for the numeric fields that need imputation
# (offsets within a row, starting after the 4 param columns)
_METRIC_OFFSET = 4   # first metric column index
_NUM_METRICS = 17     # columns from ref_ltr_rt_count .. Composite


def build_parser():
    parser = argparse.ArgumentParser(
        description="Score every simulation dir against the reference with "
                    "printe.grid.compare_genomes and build a composite matrix."
    )
    parser.add_argument(
        "--compare-script",
        default=None,
        help="Path to a custom comparison script to run instead of the packaged "
             "printe.grid.compare_genomes module (default: run the packaged module)",
    )
    parser.add_argument(
        "--ref-tsv",
        required=True,
        help="LTR-RT table of the real (reference) genome, made by the same annotation as "
             "the runs' tables, e.g. LTR_peel's Athal_depth0_clean_ltr.tsv",
    )
    parser.add_argument(
        "--ref-fasta",
        required=True,
        help="Reference genome: a FASTA or its .fai index (e.g. ../Athal.fa.fai). "
             "A FASTA's own <fasta>.fai is used when it is not older than the FASTA.",
    )
    parser.add_argument(
        "--output",
        default="composite_matrix.tsv",
        help="Output TSV file (default: composite_matrix.tsv)",
    )
    parser.add_argument(
        "--pattern",
        default="insertion_rates_*_deletion_rates_*_solo_ratio_*_length_bias_*",
        help="Glob pattern for simulation dirs "
             "(default: insertion_rates_*_deletion_rates_*_solo_ratio_*_length_bias_*)",
    )
    parser.add_argument(
        "--gen-prefix",
        default="gen5100000_final.fasta",
        help="Name of the final genome inside each simulation directory: the FASTA or its "
             ".fai index, e.g. gen5100000_final.fasta.fai (default: gen5100000_final.fasta). "
             "Without --exp-tsv-name, the LTR table's name is also derived from it.",
    )
    parser.add_argument(
        "--exp-tsv-name",
        default=None,
        help="Name of the run's LTR-RT table inside each simulation directory. Default: the "
             "name scripts/discover_ltr.sh writes with LTR_peel, derived from --gen-prefix as "
             "<genome name without .fai, .fasta and _final>_depth0_clean_ltr.tsv, e.g. "
             "gen5400000_depth0_clean_ltr.tsv. Earlier releases' Kmer2LTR tables need "
             "--exp-tsv-name <gen>_ltr_r1_kmer2ltr_dedup.",
    )
    parser.add_argument(
        "--dist-metric",
        choices=["wasserstein", "ks", "rms"],
        default="rms",
        help="Distance between the LTR-RT age distributions, forwarded to compare_genomes "
             "(scale set by the reference alone): rms = share of ages in 50 bins over the "
             "reference's age range plus one below and one above it; wasserstein = "
             "Wasserstein distance / the reference's age range; ks = Kolmogorov-Smirnov "
             "(default: rms).",
    )
    parser.add_argument(
        "--alphas",
        nargs=4,
        type=float,
        # Order must match compare_genomes.py's --alphas, which unpacks as
        # (count, length, distribution, genome). The default 0 0 10 1 therefore
        # weights the LTR distribution distance x10 and genome-size x1
        # (distribution-dominant), which is intended.
        metavar=("ALPHA_SAMPLE", "ALPHA_LENGTH", "ALPHA_DISTRIBUTION", "ALPHA_GENOME"),
        default=[0.0, 0.0, 10.0, 1.0],
        help="Four alpha weights forwarded to compare_genomes via --alphas, "
             "in the order (sample_count, cumulative_length, distribution, "
             "genome_size). Default 0 0 10 1 = distribution x10, genome x1.",
    )
    parser.add_argument(
        "--pdist-col",
        default="auto",
        help="Column holding the LTR age (p-distance), forwarded to "
             "compare_genomes: a header name such as p_dist, or a 1-based "
             "column number. 'auto' (default) uses the p_dist column of a '#' "
             "header line (LTR_peel), else raw_d (synLTR), and column 7 for a "
             "headerless table.",
    )
    parser.add_argument(
        "--threads",
        type=int,
        default=1,
        help="Number of simulation dirs to process in parallel (default: 1)",
    )

    return parser


def _check_reference(args):
    """Read the reference once, before any run, so a table or genome the comparison
    cannot read (or ages that cannot set the distance's scale) stops the scoring with
    one message instead of failing every run."""
    from .compare_genomes import check_reference_ages, fasta_genome_size, read_tsv_metrics
    try:
        _, _, ages = read_tsv_metrics(args.ref_tsv, args.pdist_col)
        check_reference_ages(ages, args.ref_tsv)
        fasta_genome_size(args.ref_fasta)
    except (ValueError, OSError) as e:
        sys.exit(f"ERROR: cannot use the reference: {e}")


def default_tsv_name(gen_prefix):
    """The run's LTR table name derived from --gen-prefix, as scripts/discover_ltr.sh names
    it: the genome's name without .fai, .fasta/.fa and _final, plus _depth0_clean_ltr.tsv."""
    base = re.sub(r"\.fai$", "", os.path.basename(gen_prefix))
    base = re.sub(r"\.(?:fasta|fa)$", "", base)
    base = re.sub(r"_final$", "", base)
    return base + "_depth0_clean_ltr.tsv"


def _why_unscored(d, gen_prefix, tsv_name):
    """Why a run folder lacks the final genome or the LTR table that scoring needs. A final
    genome without its index counts as finished: whoever re-annotates a run indexes it too."""
    genome = os.path.join(d, gen_prefix)
    if os.path.exists(genome) or (genome.endswith(".fai") and os.path.exists(genome[:-4])):
        return f"finished but not re-annotated (no {tsv_name})"
    log = os.path.join(d, "pipeline.log")
    status = run_status(log)
    if status == "stopped_early":
        return f"stopped early (no {gen_prefix})"
    if status == "completed":
        return f"finished according to pipeline.log, but no {gen_prefix}"
    if os.path.exists(log):
        return f"not finished: still running, or failed (no {gen_prefix})"
    return f"no {gen_prefix}"


def _report_unscored(unscored, shown=5):
    """Say on stderr which runs get the worst score and why, one line per reason."""
    by_reason = {}
    for _params, d, why in unscored:
        by_reason.setdefault(why, []).append(os.path.basename(os.path.normpath(d)))
    print(f"{len(unscored)} run(s) without a score of their own get the worst score "
          "(the highest of the scored runs + 0.1):", file=sys.stderr)
    for why, names in by_reason.items():
        more = f" and {len(names) - shown} more" if len(names) > shown else ""
        print(f"  {len(names)} {why}: {', '.join(names[:shown])}{more}", file=sys.stderr)


def main(argv=None):
    args = build_parser().parse_args(argv)
    if args.compare_script is None:
        _check_reference(args)

    # Find all candidate directories
    candidate_dirs = sorted(
        d for d in glob.glob(args.pattern) if os.path.isdir(d)
    )

    if not candidate_dirs:
        sys.exit(f"ERROR: no folder matches --pattern '{args.pattern}' in {os.getcwd()}. Run "
                 "printe-score in the folder that holds the run folders (insertion_rates_*), "
                 "or pass --pattern '<search folder>/insertion_rates_*'.")

    # --- The exp TSV's name inside each simulation directory ---
    tsv_name = args.exp_tsv_name or default_tsv_name(args.gen_prefix)

    rows = []  # successfully parsed rows
    skipped_param_rows = []  # (params, dir, reason): dirs missing prereq files, valid params
    jobs = []  # jobs for parallel compare runs
    no_ages = []  # dirs whose LTR table has no ages
    bad_names = 0

    # First pass: gather parameters, check required files, build jobs list
    for d in candidate_dirs:
        base = os.path.basename(d)
        m = DIR_REGEX.match(base)
        if not m:
            bad_names += 1
            continue

        insertion_rate = m.group("insertion_rate")
        deletion_rate  = m.group("deletion_rate")
        solo_ratio     = m.group("solo_ratio")
        length_bias    = m.group("length_bias")

        exp_fasta = os.path.join(d, args.gen_prefix)
        exp_tsv = os.path.join(d, tsv_name)

        missing = False
        if not os.path.exists(exp_fasta):
            missing = True
        if not os.path.exists(exp_tsv):
            missing = True

        if missing:
            skipped_param_rows.append((
                [insertion_rate, deletion_rate, solo_ratio, length_bias],
                d,
                _why_unscored(d, args.gen_prefix, tsv_name),
            ))
            continue

        # Build a job tuple for this directory
        jobs.append((
            d,
            insertion_rate,
            deletion_rate,
            solo_ratio,
            length_bias,
            exp_fasta,
            exp_tsv,
            args.compare_script,
            args.ref_tsv,
            args.ref_fasta,
            args.dist_metric,
            args.alphas,
            args.pdist_col,
        ))

    print(
        f"Found {len(candidate_dirs)} dirs: {len(jobs)} to process, "
        f"{len(skipped_param_rows)} without a final genome or LTR table, "
        f"{bad_names} not named like a run.",
        file=sys.stderr,
    )

    # Second pass: run compare_genomes.py over all jobs, possibly in parallel
    if jobs:
        max_workers = max(1, args.threads if args.threads and args.threads >= 1 else 1)
        progress = ProgressTracker(len(jobs))

        if max_workers == 1:
            for job in jobs:
                row = run_compare_job(job, progress=progress, no_ages=no_ages)
                if row is not None:
                    rows.append(row)
        else:
            print(f"Using {max_workers} threads.", file=sys.stderr)
            with ThreadPoolExecutor(max_workers=max_workers) as executor:
                future_to_job = {
                    executor.submit(run_compare_job, job, progress, no_ages): job
                    for job in jobs
                }
                for future in as_completed(future_to_job):
                    row = future.result()
                    if row is not None:
                        rows.append(row)

        progress.finish()

    # Runs without an age distribution are scored as the worst fit, like runs without a table
    params_of = {job[0]: list(job[1:5]) for job in jobs}
    for d in sorted(no_ages):
        skipped_param_rows.append((params_of[d], d, f"no LTR-RT ages in {tsv_name}"))

    if not rows:
        # Nothing was scored: stop rather than write a table of made-up (imputed) scores
        n_runs = len(jobs) + len(skipped_param_rows) - len(no_ages)
        if n_runs == 0:
            sys.exit("ERROR: no folder matching --pattern is named like "
                     "insertion_rates_<i>_deletion_rates_<d>_solo_ratio_<s>_length_bias_<k>; "
                     f"nothing written to {args.output}.")
        why = []
        n_failed = len(jobs) - len(no_ages)
        if n_failed:
            why.append(f"{n_failed} failed (see the messages above)")
        n_missing = len(skipped_param_rows) - len(no_ages)
        if n_missing:
            why.append(f"{n_missing} have no {args.gen_prefix} or no {tsv_name} "
                       "(the run's LTR table, made by re-annotating its final genome)")
        if no_ages:
            why.append(f"{len(no_ages)} have no LTR-RT ages in {tsv_name}")
        sys.exit(f"ERROR: none of the {n_runs} runs could be scored: {'; '.join(why)}. "
                 f"Nothing written to {args.output}.")

    # If we have at least one valid row, compute max metrics and
    # impute values for skipped_param_rows as max + 0.1
    if skipped_param_rows:
        offset = 0.1

        imputed_d_sample       = max(r[11] for r in rows) + offset
        imputed_d_cumlength    = max(r[12] for r in rows) + offset
        imputed_d_genome       = max(r[13] for r in rows) + offset
        imputed_d_distribution = max(r[14] for r in rows) + offset
        imputed_composite      = max(r[19] for r in rows) + offset
        # every scored row holds the same reference values
        ref_count, ref_cumlen, ref_gsize = rows[0][4], rows[0][6], rows[0][8]

        _report_unscored(skipped_param_rows)
        for params, _d, _why in skipped_param_rows:
            rows.append(params + [
                ref_count, 0,   # ref/exp LTR-RT count (exp unknown)
                ref_cumlen, 0,  # ref/exp cumulative length (exp unknown)
                ref_gsize, 0,   # ref/exp genome size (exp unknown; 0 marks an imputed row)
                0.0,            # raw distribution distance (unknown)
                imputed_d_sample,
                imputed_d_cumlength,
                imputed_d_genome,
                imputed_d_distribution,
                args.alphas[0], # alpha_sample_count
                args.alphas[1], # alpha_cumulative_length
                args.alphas[3], # alpha_genome_size  (genome weight; alphas=(...,dist,genome))
                args.alphas[2], # alpha_distribution (distribution weight)
                imputed_composite,
            ])

    # Write output matrix
    header = [
        "insertion_rate",
        "deletion_rate",
        "solo_ratio",
        "length_bias",
        # Raw counts (ref / exp)
        "ref_ltr_rt_count",
        "exp_ltr_rt_count",
        "ref_cumulative_length",
        "exp_cumulative_length",
        "ref_genome_size",
        "exp_genome_size",
        # Raw distribution distance
        "raw_distribution_distance",
        # Per-metric distances
        "d_sample_count",
        "d_cumulative_length",
        "d_genome_size",
        "d_distribution",
        # Weights
        "alpha_sample_count",
        "alpha_cumulative_length",
        "alpha_genome_size",
        "alpha_distribution",
        # Composite
        "Composite",
    ]

    with open(args.output, "w", newline="") as out_f:
        writer = csv.writer(out_f, delimiter="\t")
        writer.writerow(header)
        for row in rows:
            writer.writerow(row)

    print(f"Wrote {len(rows)} rows to {args.output}", file=sys.stderr)


if __name__ == "__main__":
    main()
