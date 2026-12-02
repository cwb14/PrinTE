#!/usr/bin/env python3

# Extracts an updated TE library from bed and fasta. 
# Non-LTRs are extracted directly.
# LTR-RTs are modified so that the 3' LTR matches the 5' LTR.
# Script works well, but some minor confusion when seq_divergence.py has a tough time identifying exact LTR lengths (probably doesnt matter).
# To resolve, I can consider pre-processing TE library such that the 5' and 3' LTRs are forced to be exactly identical and exact specified length. # I added library mode to do this.
# Our length based deletions leads to pereferential loss of long elements. I added '--weight_by' to offset this. The fasta provided here is the base TE library. 

"""
extract_intact_TEs

Extracts TE sequences from a genome (--bed + --genome) or processes a TE library (--lib),
with optional length-weighted resampling to match a guide distribution.

Genome mode takes the TEs that printe.te_classify calls INTACT. With none left (after the
--exclude_* filters), it writes an empty library and a warning and exits 0. Resampling
needs at least two entries with two distinct lengths and a guide with two distinct
lengths; otherwise the library is written as extracted, with a warning.

Usage:
  Genome mode:
    printe.extract_intact_TEs --bed file1.bed file2.bed --genome genome.fa \
        --out_fasta out.fa [--weight_by guide.fa] [--plot_kde_comparison] [--exclude_missing_ltr_len] [--exclude_truncated] [--seed N]
  Library mode:
    printe.extract_intact_TEs --lib te_library.fa --out_fasta out.fa \
        [--exclude_missing_ltr_len] [--weight_by guide.fa] [--exclude_truncated]

Options:
  -h, --help            Show this help message and exit
  --bed BED [BED ...]   One or more BED files specifying TE coordinates (genome mode)
  --genome FASTA        Reference genome FASTA (required with --bed)
  --lib FASTA           TE library FASTA to correct LTR ends (library mode)
  --out_fasta FILE      Output FASTA path (required)
  --weight_by FASTA     Guide FASTA whose length distribution is targeted and,
                        if --exclude_truncated is set, used as the reference
                        full-length TE set.
  --duplication_mode    Retain all original sequences and duplicate additional copies according to importance weights (only with --weight_by)
  --plot_kde_comparison Save KDE comparison plot as <out_basename>_kde_comparison.pdf
  --exclude_missing_ltr_len  Exclude intact LTR elements that are missing LTR length info (~LTRlen) from output
  --exclude_truncated   Exclude intact TEs that are <90%% of the length of the
                        matching TE in --weight_by (matched by feature_id)
  --seed N              Step seed for the resampling draw (default 42)
"""

import argparse
import os
import sys

import matplotlib
import numpy as np
from scipy.stats import gaussian_kde

matplotlib.use("Agg")  # for non-interactive / cluster use
import matplotlib.pyplot as plt  # noqa: E402

from . import rng as _rng  # noqa: E402
from . import te_classify as tc  # noqa: E402

# ---------- Fast FASTA helpers (replace BioPython SeqIO) ----------

_COMPLEMENT = str.maketrans("ACGTacgtNnRYSWKMBDHVryswkmbdhv",
                            "TGCAtgcaNnYRSWMKVHDByrswmkvhdb")


def reverse_complement(seq):
    """Fast reverse complement without BioPython."""
    return seq.translate(_COMPLEMENT)[::-1]


def parse_fasta(path):
    """
    Yield (header, sequence) tuples from a FASTA file.
    ~5-10x faster than BioPython SeqIO.parse for plain FASTA.
    """
    with open(path) as fh:
        header = None
        chunks = []
        for line in fh:
            if line[0] == ">":
                if header is not None:
                    yield header, "".join(chunks)
                header = line[1:].rstrip()
                chunks = []
            else:
                chunks.append(line.rstrip())
        if header is not None:
            yield header, "".join(chunks)

def parse_attributes(name):
    """Split a name into the text before the first ';' and the ';' tokens after it."""
    base, *rest = name.split(";")
    return base, rest


LINEAGE_PREFIXES = ("shared_", "uniq_")


def strip_lineage_prefix(feature_id):
    """
    Drop a leading lineage tag (see R/LTR_phylo.R) from a BED feature_id.

    The per-generation library is recycled as the insertion source for the next
    generation, so a tag left on a header is inherited verbatim by every new
    insertion drawn from it, and by everything drawn from their descendants.
    """
    for prefix in LINEAGE_PREFIXES:
        if feature_id.startswith(prefix):
            return feature_id[len(prefix):]
    return feature_id


def extract_TE_info(feature_id):
    """(te_name, te_class, te_superfamily, ltr_len) of a name like 'TE#LTR/Copia~LTRlen:100';
    ltr_len only for class LTR. All None when the name has no '#class/superfamily'."""
    nm = tc.parse_name(feature_id)
    if nm.family is None:
        return None, None, None, None
    te_class, te_superfamily = nm.family
    ltr_len = nm.ltr_len if te_class == "LTR" else None
    return nm.base.split("#", 1)[0], te_class, te_superfamily, ltr_len


def intact_features(bed_file):
    """The INTACT TEs of a PrinTE BED (printe.te_classify)."""
    feats = tc.classify(tc.read_bed(bed_file))
    return [f for f in feats if f.category is tc.Category.INTACT]


def load_genome(genome_fasta):
    """
    Open genome FASTA via pysam for indexed random access.
    Requires a .fai index (created automatically if missing).
    Returns a pysam.FastaFile handle.
    """
    import pysam
    return pysam.FastaFile(genome_fasta)


def extract_intact_TEs(features, genome):
    """Sequences of intact TEs (te_classify.Feature) from an indexed genome (pysam).

    A feature on the minus strand is reverse complemented. For an LTR-RT with ~LTRlen:N
    and at least 2N bp, the 3' LTR is replaced by a copy of the 5' LTR.
    Returns [(header, sequence)], the header being the base of the name.
    """
    out = []
    for f in features:
        try:
            seq = genome.fetch(f.chrom, f.start, f.end)
        except (KeyError, ValueError):
            continue
        if not seq:
            continue
        if f.strand == "-":
            seq = reverse_complement(seq)
        fid = f.parsed.base
        _, te_class, _, ltr_len = extract_TE_info(fid)
        if te_class == "LTR" and ltr_len and len(seq) >= 2 * ltr_len:
            five = seq[:ltr_len]
            internal = seq[ltr_len:-ltr_len]
            seq = five + internal + five
        out.append((strip_lineage_prefix(fid), seq))
    return out


def process_library_fasta(lib_fasta):
    """
    Library mode: read an existing TE library FASTA,
    fix LTR entries by copying 5' LTR to 3' end.
    """
    out = []
    for header, seq in parse_fasta(lib_fasta):
        # pull only the first token of the header, then strip any ";"-attrs
        name = header.split()[0]
        feature_id, _ = parse_attributes(name)
        _, te_class, _, ltr_len = extract_TE_info(feature_id)
        if te_class == "LTR" and ltr_len and len(seq) >= 2 * ltr_len:
            five = seq[:ltr_len]
            internal = seq[ltr_len:-ltr_len]
            seq = five + internal + five
        out.append((feature_id, seq))
    return out


def write_fasta(entries, out_file):
    """Write (header, seq) pairs to FASTA, wrapping at 60 bp."""
    with open(out_file, "w", buffering=1 << 20) as f:  # 1 MB buffer
        for header, seq in entries:
            lines = [f">{header}"]
            for i in range(0, len(seq), 60):
                lines.append(seq[i:i+60])
            f.write("\n".join(lines) + "\n")


def resample_problem(entries, guide_lengths):
    """Why a length density cannot be estimated for resampling, or None."""
    lengths = {len(seq) for _, seq in entries}
    if len(entries) < 2 or len(lengths) < 2:
        return f"{len(entries)} entr{'y' if len(entries) == 1 else 'ies'} with {len(lengths)} distinct length(s)"
    if len(set(guide_lengths)) < 2:
        return f"the guide has {len(set(guide_lengths))} distinct length(s)"
    return None


def weighted_resample(entries, guide_fasta, out_base, *,
                      plot=False, rand=None,
                      duplication_mode=False,
                      precomputed_guide_lengths=None):
    """
    KDE-based importance resampling that minimizes the number of unique
    records that are excluded when --duplication_mode is *not* requested.
    rand: numpy RandomState for the draw (printe.rng stream library.kde); needs at least
    two entries with two distinct lengths and a guide with two distinct lengths.

    * If --duplication_mode is given we keep the original behavior
      (retain all originals + add extra copies).
    * Otherwise we:
        1. Convert KDE weights -> expected copy counts.
        2. Give each record floor(expected) copies.
        3. Hand out the still-unassigned copies by a single weighted
           draw **without replacement** using the fractional parts.
    """
    if rand is None:
        rand = _rng.np_rng(42, _rng.LIBRARY_KDE)

    # ----------  KDE densities & importance weights  ----------
    te_lengths   = np.fromiter((len(seq) for _, seq in entries), dtype=float)
    if precomputed_guide_lengths is not None:
        guide_lengths = np.fromiter(precomputed_guide_lengths.values(), dtype=float)
    else:
        guide_lengths = np.fromiter((len(seq) for _, seq in parse_fasta(guide_fasta)),
                                    dtype=float)

    kde_te    = gaussian_kde(te_lengths,    bw_method="scott")
    kde_guide = gaussian_kde(guide_lengths, bw_method="scott")

    dens_te     = kde_te(te_lengths)
    dens_guide  = kde_guide(te_lengths)
    weights     = dens_guide / (dens_te + 1e-8)          # importance weights
    # A guide whose density is zero at every copy (e.g. a superfamily whose few library
    # members cluster far from the copies) gives nothing to resample toward.
    if not np.isfinite(weights).all() or weights.sum() <= 0:
        print("warning: not resampled by length: the guide's lengths lie far from every "
              f"copy's ({out_base})", file=sys.stderr, flush=True)
        return entries

    # ------------------------------------------------------------------
    #  --duplication_mode : keep the original behavior (all originals +
    #                       extra copies proportional to weight)
    # ------------------------------------------------------------------
    if duplication_mode:
        mean_w      = weights.mean()
        dup_counts  = np.maximum(1, np.rint(weights / mean_w).astype(int))
        resampled   = [entry
                       for idx, cnt in enumerate(dup_counts)
                       for entry in [entries[idx]] * cnt]

        print(f"Original sequences : {len(entries)}")
        print(f"Duplicated copies  : {resampled.__len__() - len(entries)}")
        print(f"Total sequences    : {len(resampled)}", flush=True)

    # ------------------------------------------------------------------
    #  default : minimize exclusions, allow duplicates only when floor(ci) ≥ 2
    # ------------------------------------------------------------------
    else:
        n = len(entries)
        probs        = weights / weights.sum()
        exp_counts   = probs * n                   # expected copies (may be <1 or >1)
        base_counts  = np.floor(exp_counts).astype(int)
        remaining    = n - base_counts.sum()      # slots that still need to be filled
        if remaining:                             # distribute the residual slots
            residual = exp_counts - base_counts
            # If all residuals are 0 (rare edge-case), fall back to uniform draw
            residual_prob = residual / residual.sum() if residual.sum() else \
                            np.full_like(residual, 1 / len(residual))
            extra_idx = rand.choice(len(entries), size=remaining,
                                   replace=False, p=residual_prob)
            base_counts[extra_idx] += 1

        # Build the final sample list
        resampled = [entry
                     for idx, cnt in enumerate(base_counts)
                     for entry in [entries[idx]] * cnt]

        lost      = (base_counts == 0).sum()
        dups      = (base_counts > 1).sum()
        print(f"Total sequences   : {n}")
        print(f"Unique lost       : {lost}")
        print(f"Entries duplicated: {dups}", flush=True)

    # ----------  Optional KDE comparison plot  ----------
    if plot:
        sampled_lengths = np.fromiter((len(seq) for _, seq in resampled), dtype=float)
        x = np.linspace(min(te_lengths.min(), guide_lengths.min()),
                        max(te_lengths.max(), guide_lengths.max()), 1000)

        plt.figure()
        plt.plot(x, kde_te(x),                        label="Original TE")
        plt.plot(x, kde_guide(x),                     label="Guide")
        plt.plot(x, gaussian_kde(sampled_lengths)(x), label="Resampled")
        plt.xlabel("Sequence length")
        plt.ylabel("Density")
        plt.legend()
        pdf = f"{out_base}_kde_comparison.pdf"
        plt.savefig(pdf)
        plt.close()
        print(f"KDE plot saved to {pdf}", flush=True)

    return resampled


def resample_by_superfamily(entries, guide_lengths, out_base, *, rand, plot=False,
                            duplication_mode=False):
    """weighted_resample of each class/superfamily toward the guide's lengths of the same
    class/superfamily. An insertion draws its superfamily first (ratios or the genome's
    composition) and then a member, so the library must keep each superfamily's lengths;
    one density over all superfamilies would trade them for the guide's class mix.
    A superfamily without a density (resample_problem) is kept as extracted."""
    def fam(name):
        return tc.parse_name(name).family or ("unknown", "unknown")
    groups, guides = {}, {}
    for h, s in entries:
        groups.setdefault(fam(h), []).append((h, s))
    for h, n in guide_lengths.items():
        guides.setdefault(fam(h), {})[h] = n
    out = []
    for key in sorted(groups):
        ents, guide = groups[key], guides.get(key, {})
        problem = resample_problem(ents, guide.values())
        if problem:
            print(f"warning: {key[0]}/{key[1]} not resampled by length: {problem}",
                  file=sys.stderr, flush=True)
        else:
            ents = weighted_resample(ents, None, f"{out_base}_{key[0]}_{key[1]}", plot=plot,
                                     rand=rand, duplication_mode=duplication_mode,
                                     precomputed_guide_lengths=guide)
        out += ents
    return out


# ========= NEW helper: build guide length dict =========
def build_guide_lengths(guide_fasta):
    """
    Build a dict: feature_id -> length from the guide (weight_by) FASTA.
    Uses the same feature_id parsing logic (first token, strip ';' attrs).
    """
    guide_lengths = {}
    for header, seq in parse_fasta(guide_fasta):
        name = header.split()[0]
        feature_id, _ = parse_attributes(name)
        guide_lengths[feature_id] = len(seq)
    return guide_lengths
# =======================================================


def main():
    parser = argparse.ArgumentParser(
        description="Extract TE sequences (genome or library mode) with optional length-weighted sampling",
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )

    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument('--lib', help='Library-mode input FASTA')
    group.add_argument('--bed', nargs='+', help='Genome-mode input BED file(s)')

    parser.add_argument('--genome', help='Genome FASTA (required with --bed)')
    parser.add_argument('--out_fasta', required=True, help='Output FASTA path')
    parser.add_argument('--weight_by', help='Guide FASTA for length-weighted sampling and truncation checking')
    parser.add_argument('--duplication_mode', action='store_true',
                        help='Retain all original sequences and duplicate additional copies according to importance weights (only with --weight_by)')
    parser.add_argument('--plot_kde_comparison', action='store_true',
                        help='Save KDE comparison plot to PDF')
    parser.add_argument('--exclude_missing_ltr_len', action='store_true',
                        help='Exclude intact LTR elements missing LTR length info (~LTRlen)')
    parser.add_argument('--exclude_truncated', action='store_true',
                        help='Exclude intact TEs that are <90%% of the length of the matching TE in --weight_by')
    parser.add_argument('--seed', type=int, default=42,
                        help='Step seed for the resampling draw (stream library.kde of printe.rng)')

    args = parser.parse_args()

    # Determine entries based on mode
    if args.lib:
        entries = process_library_fasta(args.lib)
    else:
        if not args.genome:
            parser.error('--genome is required when using --bed')
        try:
            feats = [f for b in args.bed for f in intact_features(b)]
        except (OSError, tc.BedFormatError) as e:
            sys.exit(f"Error: {e}")
        genome = load_genome(args.genome)
        entries = extract_intact_TEs(feats, genome)
        genome.close()

    # Optional: filter out intact LTRs missing length info
    if args.exclude_missing_ltr_len:
        filtered = []
        for header, seq in entries:
            _, te_class, _, ltr_len = extract_TE_info(header)
            if te_class == 'LTR' and ltr_len is None:
                continue
            filtered.append((header, seq))
        entries = filtered

    # Pre-parse guide lengths once (used by both --exclude_truncated and --weight_by)
    guide_lengths = None
    if args.weight_by:
        guide_lengths = build_guide_lengths(args.weight_by)

    if args.exclude_truncated:
        if not args.weight_by:
            parser.error('--exclude_truncated requires --weight_by')
        kept = []
        dropped = 0
        missing_guide = 0

        for header, seq in entries:
            guide_len = guide_lengths.get(header)
            if guide_len is None:
                # No reference in weight_by → keep (cannot judge truncation)
                missing_guide += 1
                kept.append((header, seq))
                continue

            if len(seq) >= 0.9 * guide_len:
                kept.append((header, seq))
            else:
                dropped += 1

        entries = kept
        print(
            f"exclude_truncated: removed {dropped} sequences <90% of guide length; "
            f"{missing_guide} sequences had no guide match and were kept.",
            flush=True
        )

    if not entries:
        print(f"warning: no intact TE to put in the library; writing an empty library to "
              f"{args.out_fasta}", file=sys.stderr, flush=True)
    # Genome-mode: weighted resampling (applied *after* truncation filter)
    elif (not args.lib) and args.weight_by:
        base = os.path.splitext(os.path.basename(args.out_fasta))[0]
        entries = resample_by_superfamily(
            entries, guide_lengths, base,
            rand=_rng.np_rng(args.seed, _rng.LIBRARY_KDE),
            plot=args.plot_kde_comparison,
            duplication_mode=args.duplication_mode,
        )

    write_fasta(entries, args.out_fasta)
    print(f"Processed {len(entries)} entries → {args.out_fasta}", flush=True)


if __name__ == '__main__':
    main()
