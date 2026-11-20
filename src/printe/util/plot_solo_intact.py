#!/usr/bin/env python3
import argparse
import os
import re
import sys

import matplotlib

matplotlib.use("Agg")  # for non-interactive / cluster use
import matplotlib.pyplot as plt

from .. import te_classify as tc
from ._figure import add_title_args, resolve_title
from .solo_intact_count import count_bed


def process_bed_file(bed_file):
    """Count SoloLTRs and intact LTR-RTs of a BED (printe.te_classify categories).

    Returns (overall_counts, intact_TE_counts); the latter maps "LTR/<superfamily>"
    to the number of intact LTR-RTs.
    """
    c = count_bed(bed_file)
    overall_counts = {"SoloLTR": c["solo"], "Intact TE": c["intact"]}
    intact_TE_counts = {f"LTR/{k}": v for k, v in c["intact_by_super"].items()}
    return overall_counts, intact_TE_counts

def extract_generation(filename):
    """Generation N from a gen<N>_ file name; any other start file is generation 0."""
    match = re.match(r"gen(\d+)_", os.path.basename(filename))
    return int(match.group(1)) if match else 0

def main():
    parser = argparse.ArgumentParser(
        description="Plot SoloLTR/IntactLTR ratio across generations from BED files."
    )
    parser.add_argument("--bed", nargs="+", required=True, help="Input BED file(s)")
    parser.add_argument("--out_prefix", required=True, help="Output prefix for PDF file")
    add_title_args(parser)
    args = parser.parse_args()

    data = []

    for bed_file in args.bed:
        gen = extract_generation(bed_file)
        if gen is None:
            print(f"Warning: Could not extract generation from {bed_file}. Skipping.")
            continue

        try:
            overall_counts, intact_TE_counts = process_bed_file(bed_file)
        except tc.BedFormatError as e:
            sys.exit(f"ERROR: {e}")
        solo_count = overall_counts["SoloLTR"]
        intact_ltr_count = overall_counts["Intact TE"]

        # Compute ratio, avoid division by zero
        ratio = solo_count / intact_ltr_count if intact_ltr_count > 0 else 0
        data.append((gen, ratio))

    # Sort data by generation
    data.sort()
    generations, ratios = zip(*data) if data else ([], [])

    # Plot
    fig, ax = plt.subplots(figsize=(8, 6))
    ax.plot(generations, ratios, marker="o", linestyle="-", color="black", linewidth=2)
    ax.set_xlabel("Generation", fontsize=14)
    ax.set_ylabel("SoloLTR/IntactLTR Ratio", fontsize=14)
    _t = resolve_title(args, "SoloLTR/IntactLTR Ratio Across Generations")
    if _t:
        ax.set_title(_t, fontsize=16)
    ax.tick_params(axis="both", which="major", labelsize=12)
    ax.set_xticks(generations)  # Ensure integer ticks

    plt.tight_layout()
    out_pdf = args.out_prefix + ".pdf"
    plt.savefig(out_pdf, format="pdf")
    print(f"Plot saved to {out_pdf}")

if __name__ == "__main__":
    main()
