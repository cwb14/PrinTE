#!/usr/bin/env python3
"""Burn-in: fill a backbone genome (printe.synthetic_genome) with intact and fragmented TEs.

Per chromosome (each with its own random stream, burnin.insert[chromosome] of the -seed):
  1. Draw TEs until the targets are met: -n_intact/-n_frag insertions (shared out by
     chromosome length) or -p_intact/-p_frag percent of the chromosome in TE bases. Each
     draw picks a superfamily by the -TE_ratio weights (renormalized over the superfamilies
     the library has) and then a record of the library uniformly within it (uniformly over
     all records without -TE_ratio); names may repeat, each record is a candidate. A
     library the weights cannot draw from (no record of a superfamily with a row, or with
     a positive weight in a column drawn from) stops the run; library superfamilies with no
     row while rows have no record draw a warning (often one superfamily under two names,
     as Dfam's Ty3 and Ty1 for Gypsy and Copia).
     An intact TE is mutated by a divergence drawn from the decay model (-k, -Mmax) or the
     -mutation_bins (LTR-RTs with ~LTRlen: 3' LTR against 5' LTR; other TEs: whole
     element) and carries its superfamily's TSD; a fragment keeps 10-50% of one end of a
     member, is mutated the same way and has no TSD. Strands are random.
  2. Every draw is kept: what goes in follows the weights whatever the TE lengths.
     Drawing stops early, with a warning, only when the backbone left would be too short to
     keep 20 bp between features (see room_needed) or when fragments of the library keep
     coming out empty; burnin.stat then names the reason and shows what was reached.
  3. The backbone between genes shrinks to make room, so the chromosome keeps its length:
     the stretches between genes keep at least 20 bp (genes given closer than that keep
     their distance, with a warning) and lose their excess in proportion; genes stay whole.
  4. Each TE goes at a random point of the free backbone (no nesting): at least 20 bp of
     backbone between a TE and any other feature, the TSD taken from the backbone before the
     TE and copied after it.

Output: <output>.fasta (input order), <output>.bed (genes and TEs, 0-based half-open,
sorted, 7 columns: every feature is its own element, with element ID e0.<K>, K its coordinate
order on the chromosome, genes included), -stat_out with achieved and requested
composition. The same -seed gives the same
burn-in for any -m and any FASTA record order.
"""

import argparse
import math
import multiprocessing
import os
import re
import sys
from bisect import bisect_right
from collections import Counter

import matplotlib
import numpy as np

matplotlib.use("Agg")  # for non-interactive / cluster use
import matplotlib.pyplot as plt  # noqa: E402

from . import cutpaste_common as _cc  # noqa: E402
from . import rng as _rng  # noqa: E402

# ── Developer toggle (NOT user-facing; PrinTE never sets this) ──────────────
# When True, FRAGMENTED insertions of well-formed LTR-RTs are chopped down to
# their 5' LTR only (the first LTRlen bp) instead of the default random 50–90%
# end-chop. Non-LTR TEs, and LTR headers missing/short on LTRlen, are
# unaffected and keep the stock behavior. Default False = stock behavior.
# A developer edits this constant in-source to activate; because the value is
# baked into the source, it survives both multiprocessing 'fork' (inherited)
# and 'spawn' (re-imported) start methods.
FRAG_LTR_SOLO = False

SPACING = 20            # bp of backbone kept between any two features
MAX_TSD = max([hi for _lo, hi in _cc.TSD_RULES.values()] + [_cc.DEFAULT_TSD])
MAX_EMPTY_FRAGMENTS = 1000   # empty fragment draws tolerated on one chromosome


def parse_fasta_records(file_path, what="FASTA"):
    """[(name, uppercase sequence)] in file order; name = header up to the first whitespace.
    Names may repeat. A file that cannot be read stops with a one-line error naming `what`
    (the option it came from)."""
    records = []
    header = None
    seq_chunks = []
    try:
        with open(file_path) as f:
            for line in f:
                line = line.strip()
                if not line:
                    continue
                if line.startswith('>'):
                    if header is not None:
                        records.append((header, ''.join(seq_chunks).upper()))
                    words = line[1:].split()
                    header = words[0] if words else ""
                    seq_chunks = []
                else:
                    seq_chunks.append(line)
            if header is not None:
                records.append((header, ''.join(seq_chunks).upper()))
    except OSError as e:
        sys.exit(f"Error: cannot read {what} {file_path}: {e.strerror or e}")
    return records


def parse_fasta(file_path, what="FASTA"):
    """{name: uppercase sequence} in file order; a repeated name stops with an error."""
    fasta_dict = {}
    for header, seq in parse_fasta_records(file_path, what):
        if header in fasta_dict:
            sys.exit(f"Error: {file_path}: sequence name {header!r} appears twice.")
        fasta_dict[header] = seq
    return fasta_dict


def write_fasta(file_path, fasta_dict):
    with open(file_path, 'w') as f:
        for header, sequence in fasta_dict.items():
            f.write(f">{header}\n")
            for i in range(0, len(sequence), 60):
                f.write(sequence[i:i+60] + '\n')


def write_bed(file_path, bed_entries):
    with open(file_path, 'w') as f:
        for entry in bed_entries:
            f.write(f"{entry['chromosome']}\t{entry['start']}\t{entry['end']}\t{entry['name']}\t"
                    f"{entry['tsd']}\t{entry['strand']}\t{entry['eid']}\n")


def merge_intervals(intervals):
    if not intervals:
        return []
    sorted_intervals = sorted(intervals, key=lambda x: x[0])
    merged = [sorted_intervals[0]]
    for current in sorted_intervals[1:]:
        last = merged[-1]
        if current[0] <= last[1]:
            merged[-1] = (last[0], max(last[1], current[1]))
        else:
            merged.append(current)
    return merged


def parse_gene_bed(file_path, lengths):
    """Genes (chromosome, start, end, name) of a BED with at least 4 columns, checked
    against the chromosome lengths; a bad row stops with file and line."""
    genes = []
    try:
        with open(file_path) as f:
            for lineno, line in enumerate(f, 1):
                line = line.strip()
                if not line or line.startswith('#'):
                    continue
                fields = line.split('\t')
                where = f"{file_path}:{lineno}"
                if len(fields) < 4:
                    sys.exit(f"Error: {where}: expected at least 4 tab-separated columns.")
                try:
                    start, end = int(fields[1]), int(fields[2])
                except ValueError:
                    sys.exit(f"Error: {where}: start and end must be integers.")
                chrom = fields[0]
                if chrom not in lengths:
                    sys.exit(f"Error: {where}: chromosome {chrom!r} is not in the genome FASTA.")
                if not 0 <= start < end <= lengths[chrom]:
                    sys.exit(f"Error: {where}: need 0 <= start < end <= {lengths[chrom]}, "
                             f"got {start}-{end}.")
                genes.append({'chromosome': chrom, 'start': start, 'end': end, 'name': fields[3]})
    except OSError as e:
        sys.exit(f"Error: cannot read gene BED {file_path}: {e.strerror or e}")
    return genes


# ── Free backbone ("gaps") for placement ─────────────────────────────────────
# Positions are points of the shrunken backbone (point q goes before backbone base q).
# A TE with TSD length t can go at q when [q - t, q) lies in a gap; it then excludes
# [q - t - SPACING, q + SPACING) from later TEs. Genes exclude [start - SPACING,
# end + SPACING). The gaps are kept as parallel arrays and split in place.

def compute_gaps(chr_length, exclusion_intervals):
    """Return (gap_lo, gap_hi) int64 arrays = the complement of the (already
    sorted+merged) exclusion intervals within [0, chr_length]."""
    if not exclusion_intervals:
        return (np.array([0], dtype=np.int64),
                np.array([chr_length], dtype=np.int64))
    ex = np.asarray(exclusion_intervals, dtype=np.int64)
    m = ex.shape[0]
    starts = np.empty(m + 1, dtype=np.int64)
    ends = np.empty(m + 1, dtype=np.int64)
    starts[0] = 0
    starts[1:] = ex[:, 1]
    ends[:-1] = ex[:, 0]
    ends[-1] = chr_length
    keep = starts < ends
    return starts[keep], ends[keep]


def sample_position(gap_lo, gap_hi, tsd_length, length, randint):
    """A uniform draw among the positions where a feature of `length` bp with a TSD of
    tsd_length bp before it fits inside one gap: start in [lo + tsd, hi - length].
    randint is called once. Returns (start, gap_index) or (None, -1)."""
    lo = gap_lo + tsd_length
    hi = gap_hi - length
    sizes = hi - lo + 1
    if sizes.size:
        np.clip(sizes, 0, None, out=sizes)      # gaps too small -> 0 candidates
    csum = np.cumsum(sizes)
    total = int(csum[-1]) if csum.size else 0
    if total <= 0:
        return None, -1
    r = randint(0, total - 1)
    i = int(np.searchsorted(csum, r, side='right'))
    prev = int(csum[i - 1]) if i > 0 else 0
    return int(lo[i] + (r - prev)), i


def split_gap(gap_lo, gap_hi, i, es, ee):
    """The gap arrays after excluding [es, ee), which reaches at most SPACING bp beyond gap
    i (neighboring gaps are at least 2 * SPACING apart), so only gap i changes."""
    a = gap_lo[i]
    b = gap_hi[i]
    left = es > a
    right = ee < b
    if left and right:                     # exclusion strictly inside -> two gaps
        gap_lo = np.concatenate((gap_lo[:i], np.array((a, ee), dtype=np.int64), gap_lo[i + 1:]))
        gap_hi = np.concatenate((gap_hi[:i], np.array((es, b), dtype=np.int64), gap_hi[i + 1:]))
    elif left:                             # right edge consumed -> shrink in place
        gap_hi[i] = es
    elif right:                            # left edge consumed -> shrink in place
        gap_lo[i] = ee
    else:                                  # whole gap consumed -> drop it
        gap_lo = np.concatenate((gap_lo[:i], gap_lo[i + 1:]))
        gap_hi = np.concatenate((gap_hi[:i], gap_hi[i + 1:]))
    return gap_lo, gap_hi


def room_needed(n_gene_blocks, n_tes, tsd_sum):
    """Backbone bases that guarantee every one of n_tes TEs (TSD lengths summing to tsd_sum)
    finds a place, whatever the order and points drawn. Before each placement the gaps hold
    at least (backbone - 2*SPACING per gene block - (2*SPACING + t) per TE placed) bases in
    at most (blocks + 1 + TEs placed) gaps; when that total is at least MAX_TSD per gap,
    some gap fits the next TE. The formula, (2*SPACING + MAX_TSD) * (blocks + TEs) + MAX_TSD
    + sum of t, asks for that condition after the last placement, not only before it, so it
    is conservative by at most 2*SPACING + MAX_TSD + t of the last TE."""
    unit = 2 * SPACING + MAX_TSD
    return unit * n_gene_blocks + MAX_TSD + unit * n_tes + tsd_sum


# ── Mutation ─────────────────────────────────────────────────────────────────

def mutate_sequence(seq, mutation_rate, ts_tv_ratio, rand):
    ts_map = {'A': 'G', 'G': 'A', 'C': 'T', 'T': 'C'}
    tv_map = {
        'A': ['C', 'T'], 'G': ['C', 'T'],
        'C': ['A', 'G'], 'T': ['A', 'G']
    }

    transitioned = 0
    transverted = 0
    mutated_bases = 0
    mutated = []

    for base in seq:
        if rand.random() < mutation_rate:
            b = base.upper()
            if b in ts_map:
                p_ts = ts_tv_ratio / (ts_tv_ratio + 1.0)
                if rand.random() < p_ts:
                    new = ts_map[b]
                    transitioned += 1
                else:
                    new = rand.choice(tv_map[b])
                    transverted += 1
                mutated_bases += 1
                mutated.append(new if base.isupper() else new.lower())
            else:
                mutated.append(base)
        else:
            mutated.append(base)

    return ''.join(mutated), mutated_bases, transitioned, transverted


def plot_decay_with_empirical(k, Mmax, mutation_bins, intact_percents, frag_percents, pdf_out):
    # Decide x-range (in percent units)
    if mutation_bins is not None:
        xmax = max(1.0, max(b['end'] for b in mutation_bins) * 100.0)  # rates -> %
    else:
        xmax = max(1.0, float(Mmax))

    plt.figure(figsize=(6,4))

    # Use a common plotting grid so "target" and "empirical" are comparable
    plot_edges = np.linspace(0.0, xmax, 60)
    plot_widths = np.diff(plot_edges)
    plot_mids = (plot_edges[:-1] + plot_edges[1:]) / 2.0

    if mutation_bins is not None:
        # Convert original bins (in 0–1 rate space) into a smooth density on plot_edges
        # by distributing each bin's probability mass into overlapping plot bins.
        target_mass = np.zeros(len(plot_widths), dtype=float)

        prev = 0.0
        for b in mutation_bins:
            w = b['cum'] - prev   # probability mass in this original bin
            prev = b['cum']
            if w <= 0:
                continue

            s = b['start'] * 100.0  # to %
            e = b['end']   * 100.0
            if e <= s:
                continue

            # distribute mass proportional to overlap length
            # find overlap with each plot bin
            for i in range(len(plot_widths)):
                a = plot_edges[i]
                c = plot_edges[i+1]
                overlap = max(0.0, min(e, c) - max(s, a))
                if overlap > 0:
                    target_mass[i] += w * (overlap / (e - s))

        # Convert mass per plot bin to density per percent
        target_density = np.divide(
            target_mass, plot_widths,
            out=np.zeros_like(target_mass),
            where=plot_widths > 0
        )

        plt.plot(plot_mids, target_density, lw=2, label="Target (bins)")

    else:
        M_values = np.linspace(0, xmax, 500)
        norm_const = 1 - math.exp(-k)
        f_values = (k / (xmax * norm_const)) * np.exp(-k * (M_values / xmax))
        plt.plot(M_values, f_values, lw=2, label="Target (exponential)")

    # Helper for empirical curves (histogram density -> line) using the SAME plot_edges
    def plot_empirical(data, label):
        if not data:
            return
        data = np.array(data, dtype=float)
        data = data[(data >= 0) & (data <= xmax)]
        if data.size == 0:
            return
        hist, _ = np.histogram(data, bins=plot_edges, density=True)
        plt.plot(plot_mids, hist, lw=2, label=label)

    plot_empirical(intact_percents, "Empirical intact")
    plot_empirical(frag_percents, "Empirical fragmented")

    plt.xlabel("Mutation Percent (%)", fontsize=12)
    plt.ylabel("Probability Density", fontsize=12)
    plt.title("Target vs Empirical Mutation Distributions", fontsize=14)
    plt.grid(True, linestyle='--', alpha=0.6)
    plt.legend()
    plt.tight_layout()
    plt.savefig(pdf_out, format='pdf')
    plt.close()
    print(f"Target + empirical mutation plot saved to {pdf_out}.")


def parse_mutation_bins(file_path):
    """
    Parse a mutation bin file:
        <bin_start> <bin_end> <frequency>

    bin_start / bin_end are mutation *rates* (0–1, e.g. 0.006 = 0.6% of bases mutated).
    frequency is a weight; the script normalizes them so they sum to 1.
    """
    bins = []
    try:
        with open(file_path) as f:
            for line in f:
                line = line.strip()
                if not line or line.startswith('#'):
                    continue
                parts = line.split()
                if len(parts) < 3:
                    continue
                start = float(parts[0])
                end = float(parts[1])
                freq = float(parts[2])
                bins.append({'start': start, 'end': end, 'freq': freq})
    except OSError as e:
        sys.exit(f"Error: cannot read mutation bin file {file_path}: {e.strerror or e}")

    if not bins:
        sys.exit(f"Error: Mutation bin file {file_path} contained no valid rows.")

    total = sum(b['freq'] for b in bins)
    if total <= 0:
        sys.exit(f"Error: Mutation bin frequencies in {file_path} sum to zero or negative.")

    # Normalize and build cumulative distribution
    cum = 0.0
    for b in bins:
        cum += b['freq'] / total
        b['cum'] = cum
    bins[-1]['cum'] = 1.0  # ensure final bin closes at 1.0

    return bins


def sample_mutation_rate(mutation_bins, k, Mmax, rand):
    """
    Return a mutation RATE (0–1).

    If mutation_bins is not None:
        1) choose a bin according to its frequency
        2) draw uniformly between [bin_start, bin_end] for that bin
    Else:
        the exponential decay model with k and Mmax.
    """
    if mutation_bins is not None:
        r = rand.random()
        for b in mutation_bins:
            if r <= b['cum']:
                if b['start'] == b['end']:
                    return b['start']
                return rand.uniform(b['start'], b['end'])
        last = mutation_bins[-1]
        return (last['start'] + last['end']) / 2.0

    if Mmax <= 0:
        return 0.0
    u = rand.random()
    mutation_percent = - (Mmax / k) * math.log(1 - u * (1 - math.exp(-k)))
    return mutation_percent / 100.0


def extract_ltr_length(header):
    """
    LTR length from TE header metadata like '...#LTR/Copia~LTRlen:1000'.
    Returns (int or None, warning or None); with several different values the first is used.
    """
    matches = re.findall(r"LTRlen:(\d+)", header)
    if not matches:
        return None, None
    vals = [int(x) for x in matches]
    warning = None
    if len(set(vals)) > 1:
        warning = f"Warning: Multiple different LTRlen values in header '{header}'. Using first: {vals[0]}"
    return vals[0], warning


def mutate_ltr3_from_ltr5(ltr5, target_divergence_percent, ts_tv_ratio, rand):
    """
    Create a mutated 3' LTR by copying the 5' LTR and mutating EXACTLY
    round(LTRlen * divergence%) positions.

    Returns: (ltr3_mut, n_mut, n_ts, n_tv)
    """
    ltr5 = ltr5.upper()
    L = len(ltr5)
    if L == 0:
        return ltr5, 0, 0, 0

    # exact number of differences
    n_mut = int(round(L * (target_divergence_percent / 100.0)))
    n_mut = max(0, min(L, n_mut))
    if n_mut == 0:
        return ltr5, 0, 0, 0

    ts_map = {'A': 'G', 'G': 'A', 'C': 'T', 'T': 'C'}
    tv_map = {
        'A': ['C', 'T'], 'G': ['C', 'T'],
        'C': ['A', 'G'], 'T': ['A', 'G']
    }

    transitioned = 0
    transverted = 0

    ltr3 = list(ltr5)
    positions = rand.sample(range(L), k=n_mut)

    p_ts = ts_tv_ratio / (ts_tv_ratio + 1.0) if (ts_tv_ratio is not None) else 0.5

    for i in positions:
        b = ltr5[i]
        if b not in ts_map:
            # non-ACGT bases stay as they are, so the divergence can come out slightly lower
            continue

        if rand.random() < p_ts:
            new = ts_map[b]
            transitioned += 1
        else:
            new = rand.choice(tv_map[b])
            transverted += 1

        ltr3[i] = new

    return ''.join(ltr3), n_mut, transitioned, transverted


def fragment_te(te_sequence_full, rand, te_class=None, ltr_len=None, frag_ltr_solo=False):
    """
    Decide the fragmented subsequence to insert for a FRAGMENTED insertion.

    Default behavior: chop between 50% and 90% off one (randomly chosen) end,
    returning the remaining 10–50% of the sequence.

    If frag_ltr_solo is True AND the TE is a well-formed LTR-RT
    (te_class == 'ltr', case-insensitive; a valid ltr_len > 0; and the full
    sequence is at least 2*ltr_len so it actually has the
    [5' LTR][internal][3' LTR] structure), return ONLY the 5' LTR
    (the first ltr_len bp), ignoring the 50–90% logic.

    Anything that is not a well-formed LTR-RT (non-LTR TEs, or LTR headers
    missing/short on LTRlen) falls back to the default chop.
    """
    if (frag_ltr_solo
            and (te_class or "").strip().lower() == "ltr"
            and ltr_len is not None and ltr_len > 0
            and len(te_sequence_full) >= 2 * ltr_len):
        # solo 5' LTR (recombination-product-like fragment)
        return te_sequence_full[:ltr_len]

    # default: chop between 50% and 90% from one end
    pct_chop = rand.randint(50, 90) / 100.0
    chop_left = rand.choice([True, False])
    cut = int(round(len(te_sequence_full) * pct_chop))
    if chop_left:
        return te_sequence_full[cut:]
    else:
        return te_sequence_full[:len(te_sequence_full) - cut]


def add_frag_tag(header):
    """
    Insert _FRAG before the first '#' in header; if no '#', append.
    Example:
      TE_00004120#DNA/Helitron -> TE_00004120_FRAG#DNA/Helitron
    """
    if '#' in header:
        i = header.index('#')
        return header[:i] + "_FRAG" + header[i:]
    else:
        return header + "_FRAG"


# ── Weights ──────────────────────────────────────────────────────────────────

def ratio_weights(rows, column, present):
    """{family: weight} of one ratios column for the families with a member in the library,
    normalized; later rows replace earlier ones. Returns (weights or None when no present
    family has a positive weight, families with a positive weight and no member)."""
    raw = {}
    for r in rows:
        raw[r.family] = r.intact if column == "intact" else r.frag
    missing = sorted(f for f, w in raw.items() if w and f not in present)
    kept = {f: w for f, w in sorted(raw.items()) if w and f in present}
    total = sum(kept.values())
    if total <= 0:
        return None, missing
    return {f: w / total for f, w in kept.items()}, missing


def library_shares(families):
    """{family: share of the library's records}."""
    counts = Counter(families)
    n = sum(counts.values())
    return {f: c / n for f, c in sorted(counts.items())}


def fam_str(fam):
    return f"{fam[0]}/{fam[1]}"


# ── One chromosome ───────────────────────────────────────────────────────────

def build_chromosome(task):
    """Fill one chromosome. Returns a dict with the new sequence, BED entries, totals,
    family counts, empirical divergences and log lines."""
    (chrom, seq, genes, mode_intact, target_intact, mode_frag, target_frag,
     lib, info, by_family, intact_weights, frag_weights, mutation_bins, k, Mmax,
     master_seed, ts_tv_ratio) = task
    rand = _rng.py_rng(master_seed, _rng.BURNIN_INSERT, chrom)
    L = len(seq)
    blocks = merge_intervals([(g['start'], g['end']) for g in genes])
    backbone_bp = L - sum(e - s for s, e in blocks)

    def pick_record(weights):
        """Index of a library record: a family by the weights, then a record within it."""
        if weights:
            keys = list(weights)
            fam = rand.choices(keys, weights=[weights[f] for f in keys], k=1)[0]
            return rand.choice(by_family[fam])
        return rand.randrange(len(lib))

    def remaining(mode, target, n, bp):
        if mode == 'n':
            return max(0, int(target) - n)
        if mode == 'p':
            return max(0.0, float(target) - bp)
        return 0

    done = {'intact': [0, 0], 'frag': [0, 0]}

    def choose_type():
        """Interleave by remaining requirement."""
        ri = remaining(mode_intact, target_intact, *done['intact'])
        rf = remaining(mode_frag, target_frag, *done['frag'])
        if ri == 0 and rf == 0:
            return None
        if ri == 0:
            return 'frag'
        if rf == 0:
            return 'intact'
        return rand.choices(['intact', 'frag'], weights=[ri, rf], k=1)[0]

    tes, emp_intact, emp_frag, lines = [], [], [], []
    inserted = tsd_sum = 0
    stopped = None
    empty_frags = 0
    while True:
        which = choose_type()
        if which is None:
            break
        if which == 'intact':
            i = pick_record(intact_weights)
            name, full = lib[i]
            fam, ltr_len = info[i]
            tsd_length = _cc.tsd_length(fam, rand)
            rate = sample_mutation_rate(mutation_bins, k, Mmax, rand)
            if fam[0].strip().lower() == "ltr" and ltr_len and len(full) >= 2 * ltr_len:
                ltr3, n_mut, _, _ = mutate_ltr3_from_ltr5(full[:ltr_len], rate * 100.0, ts_tv_ratio, rand)
                te_seq = full[:len(full) - ltr_len] + ltr3
                emp_intact.append(100.0 * n_mut / ltr_len)
            else:
                te_seq, n_mut, _, _ = mutate_sequence(full, rate, ts_tv_ratio, rand)
                emp_intact.append(100.0 * n_mut / len(full))
            bed_name = name
        else:
            i = pick_record(frag_weights)
            name, full = lib[i]
            fam, ltr_len = info[i]
            piece = fragment_te(full, rand, fam[0], ltr_len, FRAG_LTR_SOLO)
            if not piece:
                empty_frags += 1
                if empty_frags > MAX_EMPTY_FRAGMENTS:
                    stopped = "fragments of the library come out empty"
                    break
                continue
            rate = sample_mutation_rate(mutation_bins, k, Mmax, rand)
            te_seq, n_mut, _, _ = mutate_sequence(piece, rate, ts_tv_ratio, rand)
            emp_frag.append(100.0 * n_mut / len(piece))
            tsd_length = 0
            bed_name = add_frag_tag(name)
        strand = rand.choice(['+', '-'])
        cost = len(te_seq) + tsd_length
        need = room_needed(len(blocks), len(tes) + 1, tsd_sum + tsd_length)
        if backbone_bp - inserted - cost < need:
            stopped = f"the backbone left would be too short to keep {SPACING} bp between features"
            break
        inserted += cost
        tsd_sum += tsd_length
        if strand == '-':
            te_seq = _cc.reverse_complement(te_seq)
        tes.append((which, bed_name, te_seq, tsd_length, strand, fam))
        done[which][0] += 1
        done[which][1] += len(te_seq)

    # shrink the backbone between gene blocks, keeping the chromosome length: a stretch
    # between two genes keeps up to SPACING bp; the excess shrinks in proportion
    keep = backbone_bp - inserted
    regions, prev = [], 0
    for s, e in blocks:
        regions.append((prev, s))
        prev = e
    regions.append((prev, L))
    sizes = [b - a for a, b in regions]
    floors = [0 if j in (0, len(sizes) - 1) else min(n, SPACING) for j, n in enumerate(sizes)]
    close = sum(1 for j, n in enumerate(sizes) if 0 < j < len(sizes) - 1 and n < SPACING)
    if close:
        lines.append(f"warning: {chrom}: {close} pair(s) of genes closer than {SPACING} bp in the "
                     f"gene BED keep their distance.")
    excess = [n - f for n, f in zip(sizes, floors)]
    total_excess = sum(excess)
    shrink = backbone_bp - keep
    if shrink > total_excess:
        raise RuntimeError(f"{chrom}: {shrink} bp to remove but {total_excess} bp to spare")
    new = list(sizes)
    if shrink and total_excess:
        exact = [x * (total_excess - shrink) / total_excess for x in excess]
        new = [f + int(x) for f, x in zip(floors, exact)]
        order = sorted(range(len(new)), key=lambda j: (int(exact[j]) - exact[j], j))
        for j in order[:keep - sum(new)]:
            new[j] += 1
    parts, gene_shift, at = [], [], 0      # gene_shift[j]: block j's start in the new backbone
    for j, (a, _b) in enumerate(regions):
        parts.append(seq[a:a + new[j]])
        at += new[j]
        if j < len(blocks):
            s, e = blocks[j]
            gene_shift.append(at - s)
            parts.append(seq[s:e])
            at += e - s
    bb = "".join(parts)

    # place the TEs at random points of the free backbone
    excl = merge_intervals([(max(0, s + d - SPACING), min(len(bb), e + d + SPACING))
                            for (s, e), d in zip(blocks, gene_shift)])
    gap_lo, gap_hi = compute_gaps(len(bb), excl)
    placed = []
    for which, bed_name, te_seq, t, strand, fam in tes:
        q, gi = sample_position(gap_lo, gap_hi, t, 0, rand.randint)
        if q is None:
            raise RuntimeError(f"{chrom}: no room for a TE although room_needed was met")
        gap_lo, gap_hi = split_gap(gap_lo, gap_hi, gi, q - t - SPACING, q + SPACING)
        placed.append((q, which, bed_name, te_seq, t, strand, fam))
    placed.sort(key=lambda x: x[0])

    # assemble
    out, entries, pos, shift = [], [], 0, 0
    q_list, shifts = [], []
    for q, _which, bed_name, te_seq, t, strand, _fam in placed:
        out.append(bb[pos:q])
        tsd = bb[q - t:q]
        out.append(te_seq)
        out.append(tsd)
        entries.append({'chromosome': chrom, 'start': q + shift, 'end': q + shift + len(te_seq),
                        'name': bed_name, 'strand': strand, 'tsd': tsd if t else 'NA'})
        shift += len(te_seq) + t
        pos = q
        q_list.append(q)
        shifts.append(shift)
    out.append(bb[pos:])
    new_seq = "".join(out)
    assert len(new_seq) == L, (chrom, len(new_seq), L)
    block_starts = [s for s, _ in blocks]
    for g in genes:
        b = bisect_right(block_starts, g['start']) - 1
        s = g['start'] + gene_shift[b]
        i = bisect_right(q_list, s)
        d = shifts[i - 1] if i else 0
        entries.append({'chromosome': chrom, 'start': s + d, 'end': g['end'] + gene_shift[b] + d,
                        'name': g['name'], 'strand': '+', 'tsd': 'NA'})
    entries.sort(key=lambda e: (e['start'], e['end']))
    for k, e in enumerate(entries):
        e['eid'] = f"e0.{k}"
    if stopped:
        lines.append(f"warning: {chrom}: burn-in target not reached ({stopped}); placed "
                     f"{done['intact'][0]} intact TEs ({done['intact'][1]} bp) and "
                     f"{done['frag'][0]} fragments ({done['frag'][1]} bp) on {L} bp.")
    counts = Counter((which, fam) for which, _n, _s, _t, _st, fam in tes)
    return dict(chrom=chrom, seq=new_seq, entries=entries, n_intact=done['intact'][0],
                bp_intact=done['intact'][1], n_frag=done['frag'][0], bp_frag=done['frag'][1],
                counts=counts, emp_intact=emp_intact, emp_frag=emp_frag, lines=lines,
                stopped=stopped)


# ── Main ─────────────────────────────────────────────────────────────────────

def main(argv=None):
    parser = argparse.ArgumentParser(
        description=("Fill a backbone genome with intact TEs (with TSDs) and fragmented TEs "
                     "(without), keeping its genes whole and its length; mutation percents "
                     "from an exponential decay distribution or -mutation_bins.")
    )
    parser.add_argument('-genome', required=True, help='Path to the genome FASTA file (genome.fa)')
    parser.add_argument('-TE', required=True, help='Path to the TE FASTA file (TE.fa)')

    # Intact target: count OR percent
    group_intact = parser.add_mutually_exclusive_group()
    group_intact.add_argument('-n_intact', type=int, help='Total number of INTACT TE insertions to perform (distributed across chromosomes)')
    group_intact.add_argument('-p_intact', type=float, help='Target percent of genome to be INTACT TE bp per chromosome (e.g. 20 for 20%%)')

    # Fragmented target: count OR percent
    group_frag = parser.add_mutually_exclusive_group()
    group_frag.add_argument('-n_frag', type=int, help='Total number of FRAGMENTED TE insertions to perform (distributed across chromosomes)')
    group_frag.add_argument('-p_frag', type=float, help='Target percent of genome to be FRAGMENTED TE bp per chromosome (e.g. 5 for 5%%)')

    parser.add_argument('-bed', required=True, help='Path to the gene BED file')
    parser.add_argument('-output', required=True, help='Prefix for output files (will create prefix.fasta and prefix.bed)')
    parser.add_argument('-seed', type=int, default=None, help='Seed for the random streams (drawn and printed when not given)')
    parser.add_argument('-TE_ratio', help='Path to TE ratios file (see docs below)', default=None)
    parser.add_argument('-stat_out', help='File to output statistics (optional)', default=None)

    # Mutation parameters
    parser.add_argument('-k', type=float, default=10.0, help='Exponential decay parameter (default 10)')
    parser.add_argument('-Mmax', type=float, default=10.0, help='Maximum mutation percent (default 10)')
    parser.add_argument('-pdf_out', help='Output PDF file for mutation decay function plot (default mutation_decay.pdf)', default="mutation_decay.pdf")

    parser.add_argument(
        '-mutation_bins',
        help='Optional file of mutation bins: <bin_start> <bin_end> <frequency> per line. '
             'If provided, overrides -k and -Mmax.',
        default=None
    )

    # Multiprocessing
    parser.add_argument('-m', type=int, default=1, help='Number of chromosomes to process concurrently (default 1)')

    parser.add_argument('-TsTv', type=float, default=1.0,
                        help='Transition/transversion ratio (default 1.0: Ts and Tv equally likely)')

    args = parser.parse_args(argv)

    provided = [args.n_intact, args.p_intact, args.n_frag, args.p_frag]
    if not any(v for v in provided):
        sys.exit("Error: You must provide at least one of -n_intact, -p_intact, -n_frag, or -p_frag.")
    if any(v is not None and v < 0 for v in provided):
        sys.exit("Error: -n_intact, -p_intact, -n_frag and -p_frag must be >= 0.")
    if args.m < 1:
        sys.exit("Error: -m must be >= 1.")

    master_seed = args.seed
    if master_seed is None:
        master_seed = int.from_bytes(os.urandom(4), "little")
        print(f"No -seed given; using seed {master_seed}.")
    else:
        print(f"Random seed: {master_seed}.")

    if FRAG_LTR_SOLO:
        print("[dev] FRAG_LTR_SOLO enabled: fragmented LTR-RTs chopped to 5' LTR only.")

    mutation_bins = None
    if args.mutation_bins:
        print(f"Reading mutation bin file: {args.mutation_bins}")
        mutation_bins = parse_mutation_bins(args.mutation_bins)

    print("Reading genome FASTA file...")
    genome_dict = parse_fasta(args.genome, "-genome")
    if not genome_dict:
        sys.exit(f"Error: the genome FASTA {args.genome} holds no sequence.")
    print(f"Loaded {len(genome_dict)} chromosome(s) from genome.")

    print("Reading TE FASTA file...")
    te_records = []
    skipped = Counter()
    not_dna = 0
    for name, seq in parse_fasta_records(args.TE, "-TE"):
        if not name or ";" in name:
            skipped["a name that is empty or contains ';'"] += 1
        elif not seq:
            skipped["no sequence"] += 1
        else:
            seq, n = _cc.dna_only(seq)
            not_dna += n
            te_records.append((name, seq))
    for why, n in sorted(skipped.items()):
        print(f"warning: {args.TE}: skipped {n} record(s) with {why}", file=sys.stderr)
    _cc.not_dna_warning(args.TE, not_dna)
    if not te_records:
        sys.exit(f"Error: the TE library {args.TE} holds no usable sequence.")
    print(f"Loaded {len(te_records)} TE sequence(s).")

    info, by_family, warned = [], {}, set()
    for i, (header, _seq) in enumerate(te_records):
        fam = _cc.parse_family(header)
        ltr_len, warning = extract_ltr_length(header)
        if warning and header not in warned:
            warned.add(header)
            print(warning)
        info.append((fam, ltr_len))
        by_family.setdefault(fam, []).append(i)
    for fam in sorted(by_family):
        if not _cc.has_tsd_rule(fam):
            print(f"Warning: TSD length not defined for TE class '{fam[0]}' and superfamily "
                  f"'{fam[1]}'. Using default TSD length of {_cc.DEFAULT_TSD}.")

    need_intact = bool(args.n_intact or args.p_intact)
    need_fragmented = bool(args.n_frag or args.p_frag)
    intact_weights = frag_weights = None
    if args.TE_ratio:
        try:
            rows = _cc.read_ratios(args.TE_ratio)
        except (OSError, _cc.RatiosError) as e:
            sys.exit(f"Error reading TE ratios file: {e}")
        if need_fragmented and any(r.frag is None for r in rows):
            sys.exit(f"Error: fragmented insertions were asked for, but the ratios file "
                     f"{args.TE_ratio} has no 4th column of fragmented weights.")
        # A library the ratios cannot draw from stops here; library superfamilies without a
        # row while rows lack a library member (one superfamily under two names) warn.
        found = _cc.library_ratio_check(
            {f: len(ix) for f, ix in by_family.items()}, rows, args.TE, args.TE_ratio,
            [c for c, on in (("intact", need_intact), ("frag", need_fragmented)) if on])
        if found:
            fatal, message = found
            if fatal:
                sys.exit(message)
            print(message, file=sys.stderr)
        intact_weights, miss_i = ratio_weights(rows, "intact", by_family)
        missing = set(miss_i)
        if need_fragmented:
            frag_weights, miss_f = ratio_weights(rows, "frag", by_family)
            missing |= set(miss_f)
        if missing:
            print(f"warning: TE_ratio families with no member in the TE library (weights "
                  f"renormalized over the others): {', '.join(fam_str(f) for f in sorted(missing))}",
                  file=sys.stderr)
        print("TE ratio weights (normalized):")
        for key, weight in (intact_weights or {}).items():
            print(f"  intact {key[0]} {key[1]}: {weight:.4f}")
        if need_fragmented:
            for key, weight in (frag_weights or {}).items():
                print(f"  frag   {key[0]} {key[1]}: {weight:.4f}")
    elif need_fragmented:
        print("Warning: Fragmented insertions requested but no TE_ratio provided. Sampling uniformly for both intact and fragmented.")

    print("Reading gene BED file...")
    lengths = {c: len(s) for c, s in genome_dict.items()}
    original_genes = parse_gene_bed(args.bed, lengths)
    genes_by_chrom = {c: [] for c in genome_dict}
    for g in original_genes:
        genes_by_chrom[g['chromosome']].append(g)
    names = sorted(genome_dict)
    total_genome_bp = sum(lengths.values())

    def dist_counts(total_count):
        """Counts in proportion to chromosome length (sorted names), at least 1 per
        non-empty chromosome, summing to total_count."""
        alloc = []
        running = 0
        for chrom in names:
            chr_len = lengths[chrom]
            n = int(round(total_count * (chr_len / total_genome_bp))) if total_genome_bp > 0 else 0
            if chr_len > 0 and total_count > 0 and n == 0:
                n = 1
            alloc.append(n)
            running += n
        delta = running - total_count
        i = 0
        while delta > 0 and any(a > 0 for a in alloc):
            if alloc[i % len(alloc)] > 0:
                alloc[i % len(alloc)] -= 1
                delta -= 1
            i += 1
        while delta < 0:
            alloc[i % len(alloc)] += 1
            delta += 1
            i += 1
        return dict(zip(names, alloc))

    def dist_bp(percent):
        return {chrom: lengths[chrom] * (percent / 100.0) for chrom in names}

    def targets(n_arg, p_arg, label):
        if n_arg:
            print(f"Performing a total of {n_arg} {label} insertions distributed across chromosomes.")
            return 'n', dist_counts(n_arg)
        if p_arg:
            print(f"Performing {label} insertions on each chromosome until ~{p_arg}% TE content is reached.")
            return 'p', dist_bp(p_arg)
        return None, dict.fromkeys(names, 0)

    mode_intact, t_intact = targets(args.n_intact, args.p_intact, "INTACT")
    mode_frag, t_frag = targets(args.n_frag, args.p_frag, "FRAGMENTED")

    tasks = [(chrom, genome_dict[chrom], sorted(genes_by_chrom[chrom], key=lambda g: (g['start'], g['end'])),
              mode_intact, t_intact[chrom], mode_frag, t_frag[chrom],
              te_records, info, by_family, intact_weights, frag_weights, mutation_bins,
              args.k, args.Mmax, master_seed, args.TsTv)
             for chrom in genome_dict]
    if args.m > 1 and len(tasks) > 1:
        with multiprocessing.Pool(processes=min(args.m, len(tasks))) as pool:
            results = pool.map(build_chromosome, tasks)
    else:
        results = [build_chromosome(t) for t in tasks]
    by_name = {r['chrom']: r for r in results}

    for chrom in names:
        for line in by_name[chrom]['lines']:
            print(line, file=sys.stderr if line.startswith("warning") else sys.stdout)

    emp_i = [x for c in names for x in by_name[c]['emp_intact']]
    emp_f = [x for c in names for x in by_name[c]['emp_frag']]
    print(f"Empirical counts: intact={len(emp_i)} frag={len(emp_f)}")
    if args.Mmax > 0 or mutation_bins is not None:
        plot_decay_with_empirical(args.k, args.Mmax, mutation_bins, emp_i, emp_f, args.pdf_out)
    else:
        print("Mmax is 0 and no mutation bins provided. Skipping mutation plot.")

    output_bed = sorted((e for r in results for e in r['entries']),
                        key=lambda x: (x['chromosome'], x['start'], x['end']))
    output_genome_path = f"{args.output}.fasta"
    output_bed_path = f"{args.output}.bed"
    print(f"Writing modified genome to {output_genome_path}...")
    write_fasta(output_genome_path, {r['chrom']: r['seq'] for r in results})
    print(f"Writing BED file to {output_bed_path}...")
    write_bed(output_bed_path, output_bed)

    genome_length = sum(len(r['seq']) for r in results)
    gene_total_bp = sum(g['end'] - g['start'] for g in original_genes)
    n_i = sum(r['n_intact'] for r in results)
    bp_i = sum(r['bp_intact'] for r in results)
    n_f = sum(r['n_frag'] for r in results)
    bp_f = sum(r['bp_frag'] for r in results)
    TE_total_bp = bp_i + bp_f

    def pct(x):
        return (x / genome_length) * 100 if genome_length > 0 else 0

    reasons = sorted({by_name[c]['stopped'] for c in names if by_name[c]['stopped']})

    def requested(n_arg, p_arg, label):
        if n_arg:
            return f"{label} {n_arg} insertions"
        if p_arg:
            return f"{label} {p_arg:.2f}% of genome"
        return f"{label} none"

    req = (f"Requested: {requested(args.n_intact, args.p_intact, 'INTACT')}, "
           f"{requested(args.n_frag, args.p_frag, 'FRAG')} "
           + (f"(not reached: {'; '.join(reasons)}; see the warning)" if reasons else "(reached)"))
    if reasons:
        print(f"warning: burn-in targets not reached: INTACT {pct(bp_i):.2f}% and FRAG "
              f"{pct(bp_f):.2f}% of the genome placed; {req[len('Requested: '):]}", file=sys.stderr)

    counts = Counter()
    for r in results:
        counts.update(r['counts'])
    shares = library_shares(fam for fam, _ltr in info)
    want_i = (intact_weights or shares) if (args.n_intact or args.p_intact) else {}
    want_f = (frag_weights or shares) if need_fragmented else {}
    fams = sorted(set(want_i) | set(want_f) | {f for _k, f in counts})
    rows_out = []
    for fam in fams:
        ci, cf = counts[('intact', fam)], counts[('frag', fam)]
        rows_out.append(f"{fam[0]}\t{fam[1]}\t{want_i.get(fam, 0):.4f}\t"
                        f"{(ci / n_i if n_i else 0):.4f}\t{ci}\t{want_f.get(fam, 0):.4f}\t"
                        f"{(cf / n_f if n_f else 0):.4f}\t{cf}")

    stat_message = (
        f"The burn-in genome is {genome_length}bp in length with {len(original_genes)} genes "
        f"({pct(gene_total_bp):.2f}%) and {n_i + n_f} TEs ({pct(TE_total_bp):.2f}%).\n"
        f"  INTACT:  insertions={n_i}, TE bp inserted={bp_i}, ({pct(bp_i):.2f}% of genome)\n"
        f"  FRAG   : insertions={n_f}, TE bp inserted={bp_f}, ({pct(bp_f):.2f}% of genome)\n"
        f"{req}\n"
        "Composition by superfamily (requested = TE_ratio weight, renormalized over the "
        "superfamilies in the TE library, or their share of the library without TE_ratio; "
        "achieved = share of the insertions):\n"
        "class\tsuperfamily\tintact_requested\tintact_achieved\tintact_n\t"
        "frag_requested\tfrag_achieved\tfrag_n\n"
        + "\n".join(rows_out)
    )

    print("Replacement process completed successfully.")
    print(stat_message)

    if args.stat_out:
        try:
            with open(args.stat_out, 'w') as stat_file:
                stat_file.write(stat_message + "\n")
            print(f"Statistics also written to {args.stat_out}.")
        except OSError as e:
            sys.exit(f"Error: cannot write the statistics file {args.stat_out}: {e.strerror or e}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
