#!/usr/bin/env python3
import argparse
import os
import re
import sys

from .. import te_classify as tc


def process_bed_file(bed_file):
    """
    Process one BED file (categories from printe.te_classify) and return overall
    counts and TE breakdowns.
    Returns:
      overall_counts: dict mapping category to count
      intact_TE_counts: dict mapping TE_class/TE_superfamily to count (for Intact TE)
      frag_TE_counts: dict mapping TE_class/TE_superfamily to count (for Fragmented TE)
    """
    overall_counts = {
        "Intact gene": 0,
        "Fragmented gene": 0,
        "Intact TE": 0,
        "SoloLTR": 0,
        "Fragmented TE": 0
    }
    intact_TE_counts = {}
    frag_TE_counts = {}
    label = {
        tc.Category.GENE: "Intact gene",
        tc.Category.GENE_DISRUPTED: "Fragmented gene",
        tc.Category.INTACT: "Intact TE",
        tc.Category.SOLO: "SoloLTR",
        tc.Category.FRAGMENT: "Fragmented TE",
    }

    for f in tc.classify(tc.read_bed(bed_file)):
        overall_counts[label[f.category]] += 1
        fam = f.parsed.family
        if fam is None:
            continue
        key = f"{fam[0]}/{fam[1]}"
        if f.category is tc.Category.INTACT:
            intact_TE_counts[key] = intact_TE_counts.get(key, 0) + 1
        elif f.category is tc.Category.FRAGMENT:
            frag_TE_counts[key] = frag_TE_counts.get(key, 0) + 1

    return overall_counts, intact_TE_counts, frag_TE_counts

def merge_dicts(dict_list, keys):
    """
    Given a list of dictionaries and a set of all keys, return a list of counts
    for each key in sorted order.
    """
    merged = {}
    for key in keys:
        merged[key] = [d.get(key, 0) for d in dict_list]
    return merged

def main():
    parser = argparse.ArgumentParser(
        description="Classify BED entries from multiple files into gene and TE categories and produce summary stats."
    )
    parser.add_argument("--bed", nargs="+", required=True, help="Input BED file(s)")
    parser.add_argument("--out_prefix", required=True, help="Output prefix for stats files")
    args = parser.parse_args()

    overall_list = []
    intact_TE_list = []
    frag_TE_list = []
    file_bases = []

    for bed_file in args.bed:
        file_base = os.path.splitext(os.path.basename(bed_file))[0]

        # Columns are named gen<N>_final_Count; any start file that is not a
        # gen<N>_ file (burnin, a TEgenomeSimulator import, ...) is generation 0
        gen_match = re.match(r"gen(\d+)_", file_base)
        file_base = f"gen{gen_match.group(1)}_final" if gen_match else "gen0000000_final"

        file_bases.append(file_base + "_Count")

        try:
            overall, intact_TE, frag_TE = process_bed_file(bed_file)
        except tc.BedFormatError as e:
            sys.exit(f"ERROR: {e}")
        overall_list.append(overall)
        intact_TE_list.append(intact_TE)
        frag_TE_list.append(frag_TE)

    # Categories to output for overall stats
    categories = ["Intact gene", "Fragmented gene", "Intact TE", "SoloLTR", "Fragmented TE"]
    # Merge overall counts
    overall_merged = merge_dicts(overall_list, categories)
    with open(args.out_prefix + "_overall.tsv", "w") as out:
        header = "\t".join(["Category"] + file_bases)
        out.write(header + "\n")
        for cat in categories:
            counts = "\t".join(str(x) for x in overall_merged[cat])
            out.write(f"{cat}\t{counts}\n")

    # Merge intact TE counts (keys are TE_class/TE_superfamily)
    intact_keys = set()
    for d in intact_TE_list:
        intact_keys.update(d.keys())
    intact_merged = merge_dicts(intact_TE_list, intact_keys)
    with open(args.out_prefix + "_intact.tsv", "w") as out:
        header = "\t".join(["TE_class/TE_superfamily"] + file_bases)
        out.write(header + "\n")
        for key in sorted(intact_keys):
            counts = "\t".join(str(x) for x in intact_merged[key])
            out.write(f"{key}\t{counts}\n")

    # Merge fragmented TE counts
    frag_keys = set()
    for d in frag_TE_list:
        frag_keys.update(d.keys())
    frag_merged = merge_dicts(frag_TE_list, frag_keys)
    with open(args.out_prefix + "_frag.tsv", "w") as out:
        header = "\t".join(["TE_class/TE_superfamily"] + file_bases)
        out.write(header + "\n")
        for key in sorted(frag_keys):
            counts = "\t".join(str(x) for x in frag_merged[key])
            out.write(f"{key}\t{counts}\n")

if __name__ == "__main__":
    main()
