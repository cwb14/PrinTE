#!/usr/bin/env python3

# With prinTE bed input, it plots seq length density for intact TE, intact gene, SoloLTR, Fragmented TE, and fragmented gene. 
# With prinTE fasta input, it plots seq length density for each unique TE superfamily. 

import argparse
import os
import sys

import matplotlib
import pandas as pd
import seaborn as sns

matplotlib.use("Agg")  # for non-interactive / cluster use
import matplotlib.pyplot as plt
from Bio import SeqIO

from .. import te_classify as tc
from ._figure import add_title_args, resolve_title

# BED categories, from printe.te_classify (the classifier every PrinTE tool uses)
CATEGORY_LABEL = {
    tc.Category.GENE: "Intact gene",
    tc.Category.GENE_DISRUPTED: "Fragmented gene",
    tc.Category.INTACT: "Intact TE",
    tc.Category.SOLO: "SoloLTR",
    tc.Category.FRAGMENT: "Fragmented TE",
}


def parse_attributes(name):
    if ";" in name:
        parts = name.split(";")
        feature_id = parts[0]
        additional = parts[1:]
    else:
        feature_id = name
        additional = []
    return feature_id, additional

def extract_TE_info(feature_id):
    try:
        te_name, rest = feature_id.split("#", 1)
        te_class, te_superfamily = rest.split("/", 1)
        te_superfamily = te_superfamily.split("~")[0]
        return te_name, te_class, te_superfamily
    except Exception:
        return None, None, None

def parse_bed_with_category(bed_file):
    """Length and category of every feature of a PrinTE BED, in file order."""
    feats = tc.classify(tc.read_bed(bed_file))
    return pd.DataFrame({"length": [f.length for f in feats],
                         "category": [CATEGORY_LABEL[f.category] for f in feats]})

# ------------------------------------------------------------------------------
# FASTA parser that extracts TE_superfamily as category
# ------------------------------------------------------------------------------
def parse_fasta_with_superfamily(fasta_file):
    recs = []
    for record in SeqIO.parse(fasta_file, "fasta"):
        feature_id, _ = parse_attributes(record.id)
        _, te_class, te_superfamily = extract_TE_info(feature_id)
        cat = te_superfamily if te_superfamily is not None else "Unknown"
        recs.append({'length': len(record.seq), 'category': cat})
    df = pd.DataFrame(recs)
    return df

# ------------------------------------------------------------------------------
# Plotting function
# ------------------------------------------------------------------------------
def plot_density(df, output_pdf, title, hue_col):
    sns.set(style="whitegrid")
    plt.figure(figsize=(10, 6))
    sns.kdeplot(
        data=df,
        x="length",
        hue=hue_col,
        common_norm=False,   # so each category is normalized separately
        fill=True,
        linewidth=2
    )
    if title:
        plt.title(title, fontsize=16)
    plt.xlabel("Length (bp)", fontsize=14)
    plt.ylabel("Density", fontsize=14)
    plt.tight_layout()
    plt.savefig(output_pdf, format="pdf")
    print(f"Saved density plot to {output_pdf}")

# ------------------------------------------------------------------------------
# Main
# ------------------------------------------------------------------------------
def main(input_file, output_pdf, args=None):
    ext = os.path.splitext(input_file)[1].lower()
    if ext == ".bed":
        try:
            df = parse_bed_with_category(input_file)
        except tc.BedFormatError as e:
            sys.exit(f"Error: {e}")
        title = "Feature Length Density (BED)"
        hue_col = "category"
    elif ext in (".fa", ".fasta"):
        df = parse_fasta_with_superfamily(input_file)
        title = "Sequence Length Density (FASTA)"
        hue_col = "category"
    else:
        sys.stderr.write("Error: Unsupported file format. Use .bed, .fa, or .fasta\n")
        sys.exit(1)

    plot_density(df, output_pdf, resolve_title(args, title), hue_col)

if __name__ == "__main__":
    p = argparse.ArgumentParser(
        description="Plot length‐density shaded by category (BED) or TE_superfamily (FASTA)."
    )
    p.add_argument("input", help="Input .bed | .fa | .fasta file")
    p.add_argument("output", help="Output PDF filename")
    add_title_args(p)
    args = p.parse_args()
    main(args.input, args.output, args)
