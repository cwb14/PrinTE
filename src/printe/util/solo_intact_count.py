#!/usr/bin/env python3
"""Count solo-LTRs vs intact LTR-RTs in PrinTE BED files and report the ratio.

Categories come from printe.te_classify, the one definition every PrinTE tool uses:

  * Intact LTR-RT  -- category INTACT with TE class "LTR": not a _FRAG or _SOLO
      feature, not a piece of a TE that a nested insertion split, and not cut.

  * SoloLTR        -- category SOLO: a _SOLO feature with no CUT_BY of its own.
      A solo cut by a later insertion is counted as "disrupted solo".

  * solo:intact ratio -- solo / intact (defined as 0.0 when both are 0; reported
      as inf when solo > 0 while intact == 0).

The BED is read whole (one row per TE or gene).
"""
import argparse
import os
import re
import sys
from collections import defaultdict

from .. import te_classify as tc


def extract_generation(path):
    """Generation label for a PrinTE BED.

    'gen<N>_*' -> N ; any other start file (burnin.bed, an imported genome) -> 0.
    """
    m = re.match(r"gen(\d+)_", os.path.basename(path))
    return int(m.group(1)) if m else 0


# --------------------------------------------------------------------------- #
# Core: classify one BED, tally
# --------------------------------------------------------------------------- #
def count_bed(path):
    """Return a dict of counts for one PrinTE BED file."""
    counts = {
        "solo": 0,            # clean solo-LTR
        "intact": 0,          # intact LTR-RT
        "disrupted_solo": 0,  # _SOLO but cut by a later insertion
        "fragmented_ltr": 0,  # LTR-RT cut by a later insertion or a piece of a split host
        "frag": 0,            # _FRAG feature
        "gene": 0,
        "non_ltr": 0,         # non-LTR TE (not solo/intact relevant)
        "total": 0,
    }
    solo_by_super = defaultdict(int)
    intact_by_super = defaultdict(int)

    feats = tc.classify(tc.read_bed(path))
    for f in feats:
        counts["total"] += 1
        nm = f.parsed
        cat = f.category
        if cat in (tc.Category.GENE, tc.Category.GENE_DISRUPTED):
            counts["gene"] += 1
        elif nm.is_frag:
            counts["frag"] += 1
        elif nm.family is None or nm.family[0] != "LTR":
            counts["non_ltr"] += 1
        elif cat is tc.Category.SOLO:
            counts["solo"] += 1
            solo_by_super[nm.family[1]] += 1
        elif cat is tc.Category.INTACT:
            counts["intact"] += 1
            intact_by_super[nm.family[1]] += 1
        elif nm.is_solo:
            counts["disrupted_solo"] += 1
        else:
            counts["fragmented_ltr"] += 1

    counts["solo_by_super"] = dict(solo_by_super)
    counts["intact_by_super"] = dict(intact_by_super)
    return counts


def ratio(solo, intact):
    """solo:intact, with PrinTE's 0/0 := 0.0 convention."""
    if intact > 0:
        return solo / intact
    return 0.0 if solo == 0 else float("inf")


# --------------------------------------------------------------------------- #
# Reporting
# --------------------------------------------------------------------------- #
def fmt_ratio(solo, intact):
    if intact == 0:
        return "0.0000 (no intact LTR-RTs)" if solo == 0 else "inf (intact=0)"
    return f"{solo / intact:.4f}"


def report_file(path, c, verbose):
    gen = extract_generation(path)
    gtag = f"  [generation {gen}]" if gen is not None else ""
    print(f"{path}{gtag}")
    print(f"  SoloLTR (clean) : {c['solo']}")
    print(f"  Intact LTR-RT   : {c['intact']}")
    print(f"  solo:intact     : {fmt_ratio(c['solo'], c['intact'])}")
    if verbose:
        print("  -- detail --")
        print(f"  disrupted solo (excluded)      : {c['disrupted_solo']}")
        print(f"  fragmented LTR, CUT_BY/split    : {c['fragmented_ltr']}")
        print(f"  _FRAG features (excluded)       : {c['frag']}")
        print(f"  genes (skipped)                 : {c['gene']}")
        print(f"  non-LTR TEs (skipped)           : {c['non_ltr']}")
        print(f"  records examined                : {c['total']}")
        if c["intact_by_super"]:
            print("  intact LTR-RT by superfamily:")
            for k in sorted(c["intact_by_super"]):
                print(f"      {k:<24} {c['intact_by_super'][k]}")
        if c["solo_by_super"]:
            print("  solo-LTR by superfamily:")
            for k in sorted(c["solo_by_super"]):
                print(f"      {k:<24} {c['solo_by_super'][k]}")
        # sanity checks
        if c["solo"] == 0 and c["intact"] == 0:
            sys.stderr.write(
                f"  note: {path} has 0 solo and 0 intact LTR-RTs "
                f"(no LTR-RTs, or none survived as intact).\n")
    print()


def main():
    p = argparse.ArgumentParser(
        description="Count solo-LTRs and intact LTR-RTs in PrinTE BED files "
                    "and report the solo:intact ratio. Categories come from "
                    "printe.te_classify, the definition shared by every PrinTE tool.")
    p.add_argument("bed", nargs="+",
                   help="PrinTE BED file(s) (e.g. gen260000_final.bed, "
                        "burnin.bed). Each is counted independently.")
    p.add_argument("-o", "--tsv", metavar="PATH",
                   help="Also write a machine-readable TSV "
                        "(one row per BED) for cross-genome plotting.")
    p.add_argument("-v", "--verbose", action="store_true",
                   help="Per-file breakdown, per-superfamily tables, and "
                        "sanity checks (default output is minimal).")
    args = p.parse_args()

    # Fail fast on bad/foundational input.
    missing = [b for b in args.bed if not os.path.isfile(b)]
    if missing:
        sys.stderr.write("ERROR: BED file(s) not found:\n  " +
                         "\n  ".join(missing) + "\n")
        sys.exit(2)

    rows = []
    tot_solo = tot_intact = 0
    for b in args.bed:
        if args.verbose:
            sys.stderr.write(f"[solo_intact_count] scanning {b} ...\n")
        try:
            c = count_bed(b)
        except tc.BedFormatError as e:
            sys.exit(f"ERROR: {e}")
        report_file(b, c, args.verbose)
        rows.append((b, extract_generation(b), c))
        tot_solo += c["solo"]
        tot_intact += c["intact"]

    if len(args.bed) > 1:
        print("TOTAL (all BED files)")
        print(f"  SoloLTR (clean) : {tot_solo}")
        print(f"  Intact LTR-RT   : {tot_intact}")
        print(f"  solo:intact     : {fmt_ratio(tot_solo, tot_intact)}")
        print()

    if args.tsv:
        with open(args.tsv, "w") as fh:
            fh.write("file\tgeneration\tsolo\tintact\tsolo_intact_ratio"
                     "\tdisrupted_solo\tfragmented_ltr\n")
            for b, gen, c in rows:
                fh.write(
                    f"{b}\t{'' if gen is None else gen}\t{c['solo']}"
                    f"\t{c['intact']}\t{ratio(c['solo'], c['intact'])}"
                    f"\t{c['disrupted_solo']}\t{c['fragmented_ltr']}\n")
        if args.verbose:
            sys.stderr.write(f"[solo_intact_count] wrote {args.tsv}\n")


if __name__ == "__main__":
    main()
