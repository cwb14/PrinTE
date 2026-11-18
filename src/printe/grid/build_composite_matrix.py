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


def run_compare_job(job, progress=None):
    """
    Run compare_genomes.py for one simulation directory.

    job is a tuple:
      (d, insertion_rate, deletion_rate, solo_ratio, length_bias,
       exp_fasta, exp_tsv,
       compare_script, ref_tsv, ref_fasta, dist_metric, alphas, pdist_col)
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
        description="Run compare_genomes.py over all simulation dirs and build a composite matrix."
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
        help="Reference TSV path (e.g. ../Athal.fa_Kmer2LTR_TSD_class_purge)",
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
        help="Fixed filename for the exp TSV inside each simulation directory "
             "(e.g. ltrharvest_r1_kmer2ltr_dedup). "
             "When set, overrides the TSV name that would otherwise be derived from --gen-prefix.",
    )
    parser.add_argument(
        "--dist-metric",
        choices=["wasserstein", "ks", "rms"],
        default="wasserstein",
        help="Distribution distance metric to use in compare_genomes.py "
             "(default: wasserstein).",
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
        help="Four alpha weights forwarded to compare_genomes.py via --alphas, "
             "in the order (sample_count, cumulative_length, distribution, "
             "genome_size). Default 0 0 10 1 = distribution x10, genome x1.",
    )
    parser.add_argument(
        "--pdist-col",
        default="auto",
        help="Column holding the LTR age (p-distance), forwarded to "
             "compare_genomes.py: a header name such as p_dist, or a 1-based "
             "column number. 'auto' (default) uses the p_dist column of a '#' "
             "header line (LTRquest), else raw_d (synLTR), and column 7 for a "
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
    cannot read stops the scoring with one message instead of failing every run."""
    from .compare_genomes import fasta_genome_size, read_tsv_metrics
    try:
        read_tsv_metrics(args.ref_tsv, args.pdist_col)
        fasta_genome_size(args.ref_fasta)
    except (ValueError, OSError) as e:
        sys.exit(f"ERROR: cannot use the reference: {e}")


def main(argv=None):
    args = build_parser().parse_args(argv)
    if args.compare_script is None:
        _check_reference(args)

    # Find all candidate directories
    candidate_dirs = sorted(
        d for d in glob.glob(args.pattern) if os.path.isdir(d)
    )

    if not candidate_dirs:
        print("No matching directories found.", file=sys.stderr)
        sys.exit(1)

    # --- The exp TSV's name inside each simulation directory ---
    if args.exp_tsv_name:
        # User explicitly provided a fixed TSV filename; use it directly.
        tsv_name = args.exp_tsv_name
    else:
        # Derive TSV name from gen_prefix (original behaviour).
        base_noext = re.sub(r"\.(?:fasta|fa)$", "", os.path.basename(args.gen_prefix))
        base_noext = re.sub(r"_final$", "", base_noext)
        tsv_name = base_noext + "_ltr_r1_kmer2ltr_dedup"

    rows = []  # successfully parsed rows
    skipped_param_rows = []  # dirs missing prereq files but with valid params
    jobs = []  # jobs for parallel compare runs
    skipped_count = 0

    # First pass: gather parameters, check required files, build jobs list
    for d in candidate_dirs:
        base = os.path.basename(d)
        m = DIR_REGEX.match(base)
        if not m:
            skipped_count += 1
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
            skipped_count += 1
            skipped_param_rows.append([
                insertion_rate,
                deletion_rate,
                solo_ratio,
                length_bias,
            ])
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
        f"Found {len(candidate_dirs)} dirs: "
        f"{len(jobs)} to process, {skipped_count} skipped (missing files/bad name).",
        file=sys.stderr,
    )

    # Second pass: run compare_genomes.py over all jobs, possibly in parallel
    if jobs:
        max_workers = max(1, args.threads if args.threads and args.threads >= 1 else 1)
        progress = ProgressTracker(len(jobs))

        if max_workers == 1:
            for job in jobs:
                row = run_compare_job(job, progress=progress)
                if row is not None:
                    rows.append(row)
        else:
            print(f"Using {max_workers} threads.", file=sys.stderr)
            with ThreadPoolExecutor(max_workers=max_workers) as executor:
                future_to_job = {
                    executor.submit(run_compare_job, job, progress): job
                    for job in jobs
                }
                for future in as_completed(future_to_job):
                    row = future.result()
                    if row is not None:
                        rows.append(row)

        progress.finish()

    if not rows:
        # Nothing was scored: stop rather than write a table of made-up (imputed) scores
        n_runs = len(jobs) + len(skipped_param_rows)
        if n_runs == 0:
            sys.exit("ERROR: no folder matching --pattern is named like "
                     "insertion_rates_<i>_deletion_rates_<d>_solo_ratio_<s>_length_bias_<k>; "
                     f"nothing written to {args.output}.")
        why = []
        if jobs:
            why.append(f"{len(jobs)} failed (see the messages above)")
        if skipped_param_rows:
            why.append(f"{len(skipped_param_rows)} have no {args.gen_prefix} or no {tsv_name} "
                       "(the run's LTR table, made by re-annotating its final genome)")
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

        for params in skipped_param_rows:
            rows.append(params + [
                0, 0,           # ref/exp LTR-RT count (unknown)
                0, 0,           # ref/exp cumulative length (unknown)
                0, 0,           # ref/exp genome size (unknown)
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
