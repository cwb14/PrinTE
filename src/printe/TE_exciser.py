#!/usr/bin/env python3
"""Simulate TE deletions from a genome FASTA and its PrinTE BED (0-based, half-open).

One step:
  1. Count. Rate mode: lambda = --rate * --generations * (sum of the weights of disrupted
     genes); fixed mode (--fix_ex): lambda = --fix_ex * genome size * --generations.
     The number of deletions is Poisson(lambda).
  2. Select, genome-wide, that many TE features (genes are never deleted) without
     replacement, weighted by length (exp(-k * (1 - min(L, L95) / L95)), L95 the 95th
     percentile of the lengths in --length_scale_lib, the run's TE library, so it is the
     same in every step; without it, of the whole TEs in the BED), chromatin (--euch_het_bias for midpoints within
     --euch_het_buffer of a gene, rate mode) and selection (a TE that alone splits a
     gene gets 1 + --sel_coeff * gene weight * --generations).
  3. Apply, chromosome by chromosome (-m sets only how many run at once):
     * a selected intact LTR-RT with ~LTRlen:N and length >= 2N becomes a solo LTR (its
       first N bp, name + _SOLO, same element ID) with probability --soloLTR_freq percent;
       every other selected feature is deleted, removing exactly its interval [start, end);
     * the pieces of an element are the rows sharing its element ID (column 7; a BED
       without IDs gets them from its names, te_classify); when an element loses a piece,
       its other pieces are marked _FRAG;
     * consecutive pieces of one element with every row between them deleted join into one
       row (never rows that disagree on gene-ness, family, name, TSD or strand): the removed
       TEs' TSD copies stay between them as scars. The joined name drops
       the healed cut (te_classify.join_names); an element whole again, not _FRAG, keeps no
       CUT_BY token when it is a gene or a TE not inserted into anything. Names only keep
       the history readable.
  4. Cut-and-paste families (5th column 'cutpaste' in --TE_ratio): every full deletion of
     an intact member is owed as a re-insertion, written to --debt_out (always written
     when given).

Random streams (printe.rng, from --seed): gene weights, the count, the selection, and
one solo stream per chromosome. Output: FASTA in input order, BED sorted by chromosome
and start with seven columns (the six of PrinTE BEDs and the element ID), debt sorted by
family; identical for any -m.
"""
import argparse
import bisect
import concurrent.futures
import math
import os
import sys
from collections import Counter, defaultdict

import matplotlib
import numpy as np

matplotlib.use("Agg")  # for non-interactive / cluster use
import matplotlib.pyplot as plt  # noqa: E402

from . import cutpaste_common as _cc  # noqa: E402
from . import rng as _rng  # noqa: E402
from . import te_classify as tc  # noqa: E402

GENE_SELECTION = "./gene_selection.tsv"
DEFAULT_DEBT = "cutpaste_debt.tsv"


# =============================================================================
# FASTA
# =============================================================================

def read_fasta(path):
    """[(name, sequence)] in file order; name is the header up to the first whitespace."""
    out, name, chunks = [], None, []
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    out.append((name, "".join(chunks)))
                name = line[1:].split()[0] if line[1:].strip() else ""
                chunks = []
            else:
                chunks.append(line.strip())
    if name is not None:
        out.append((name, "".join(chunks)))
    return out


def write_fasta(records, path):
    with open(path, "w") as fh:
        for name, seq in records:
            fh.write(f">{name}\n")
            for i in range(0, len(seq), 60):
                fh.write(seq[i:i + 60] + "\n")


# =============================================================================
# Weighted sampling without replacement
# =============================================================================

class _FenwickTree:
    """Binary indexed tree for O(log n) weighted sampling without replacement."""
    __slots__ = ("n", "tree")

    def __init__(self, weights):
        self.n = len(weights)
        self.tree = [0.0] * (self.n + 1)
        for i in range(self.n):
            self.tree[i + 1] = weights[i]
        for i in range(1, self.n + 1):
            parent = i + (i & -i)
            if parent <= self.n:
                self.tree[parent] += self.tree[i]

    def update(self, i, delta):
        i += 1
        while i <= self.n:
            self.tree[i] += delta
            i += i & (-i)

    def total(self):
        s, i = 0.0, self.n
        while i > 0:
            s += self.tree[i]
            i -= i & (-i)
        return s

    def find(self, target):
        """Smallest 0-based position whose prefix sum exceeds target."""
        pos, bit = 0, 1
        while bit <= self.n:
            bit <<= 1
        bit >>= 1
        cur = 0.0
        while bit > 0:
            nxt = pos + bit
            if nxt <= self.n and cur + self.tree[nxt] <= target:
                cur += self.tree[nxt]
                pos = nxt
            bit >>= 1
        return pos


def weighted_sample(weights, k, rand):
    """Indices of up to k draws without replacement, probability proportional to weight."""
    w = list(weights)
    tree = _FenwickTree(w)
    picked = []
    while len(picked) < k:
        total = tree.total()
        if total <= 0:
            break
        idx = min(tree.find(rand.random() * total), len(w) - 1)
        while w[idx] <= 0 and idx > 0:      # floating-point edge at the very end
            idx -= 1
        if w[idx] <= 0:
            break
        tree.update(idx, -w[idx])
        w[idx] = 0.0
        picked.append(idx)
    return picked


# =============================================================================
# Genes: weights, disruption, chromatin
# =============================================================================

def gene_weights_for(genes, sigma, step_seed, path=GENE_SELECTION, draw=True):
    """Weights from `path` when it exists; else one log-normal(mu=sigma^2, sigma) draw per
    gene (sorted names, stream excise.gene_weights), rounded as written to `path`."""
    weights = {}
    if os.path.exists(path):
        with open(path) as fh:
            for line in fh:
                if line.strip() and not line.startswith("#"):
                    g, w = line.rstrip("\n").split("\t")[:2]
                    weights[g] = float(w)
        return weights
    if not draw:
        return weights
    rand = _rng.py_rng(step_seed, _rng.EXCISE_GENE_WEIGHTS)
    mu = sigma ** 2
    for g in sorted(genes):
        weights[g] = round(rand.lognormvariate(mu, sigma), 4)
    with open(path, "w") as fh:
        for g in sorted(weights):
            fh.write(f"{g}\t{weights[g]:.4f}\n")
    return weights


def disrupted_genes(parses, promoter_boundary=0):
    """Genes split by an insertion, plus (promoter_boundary > 0) genes with any TE within
    promoter_boundary bp of their interval."""
    out = set()
    for cp in parses.values():
        genes, tes = [], []
        for i, f in enumerate(cp.feats):
            nm = f.parsed
            if nm.is_gene:
                genes.append(f)
                if cp.categories[i] is tc.Category.GENE_DISRUPTED:
                    out.add(nm.base)
            else:
                tes.append(f)
        if promoter_boundary <= 0 or not genes or not tes:
            continue
        tes.sort(key=lambda x: x.start)
        starts = [t.start for t in tes]
        max_end, m = [], 0
        for t in tes:
            m = max(m, t.end)
            max_end.append(m)
        for g in genes:
            lo, hi = max(0, g.start - promoter_boundary), g.end + promoter_boundary
            k = bisect.bisect_left(starts, hi)       # TEs starting before hi
            if k and max_end[k - 1] > lo:
                out.add(g.parsed.base)
    return out


def euchromatin_intervals(parses, buffer):
    merged = {}
    for chrom, cp in parses.items():
        ivs = sorted((max(0, f.start - buffer), f.end + buffer) for f in cp.feats if f.parsed.is_gene)
        out = []
        for s, e in ivs:
            if out and s <= out[-1][1]:
                out[-1][1] = max(out[-1][1], e)
            else:
                out.append([s, e])
        if out:
            merged[chrom] = [tuple(x) for x in out]
    return merged


# =============================================================================
# One chromosome
# =============================================================================

def apply_deletions(chrom, seq, cp, selected, solo_freq, solo_rand, cutpaste_set=frozenset()):
    """Apply one step's deletions to one chromosome (a pure function of its arguments).

    cp: te_classify.ChromParse of the chromosome's features (its eids say which rows are
    pieces of one element); selected: indices into cp.feats. Returns dict(seq, feats (sorted,
    with element IDs), lines, debt Counter, cuts)."""
    feats, rank, order, eids = cp.feats, cp.rank, cp.order, cp.eids
    names = [f.parsed for f in feats]
    sel = sorted(set(selected), key=lambda i: rank[i])
    solos, dels = {}, set()
    for i in sel:
        f, nm = feats[i], names[i]
        if (cp.categories[i] is tc.Category.INTACT and nm.family is not None
                and nm.family[0] == "LTR" and nm.ltr_len and f.length >= 2 * nm.ltr_len
                and solo_rand.random() < solo_freq / 100.0):
            solos[i] = nm.ltr_len
        else:
            dels.add(i)

    cuts = sorted((feats[i].start + solos[i], feats[i].end, i) if i in solos
                  else (feats[i].start, feats[i].end, i) for i in sel)
    prev = 0
    for a, b, i in cuts:
        if not 0 <= a < b <= len(seq) or a < prev:
            raise ValueError(f"{chrom}: removal {a}-{b} of {feats[i].name} is empty, outside "
                             f"the chromosome ({len(seq)} bp) or overlaps the one before (ends {prev})")
        prev = b
    parts, p = [], 0
    for a, b, _ in cuts:
        parts.append(seq[p:a])
        p = b
    parts.append(seq[p:])
    new_seq = "".join(parts)
    ends, cum, run = [], [], 0
    for a, b, _ in cuts:
        run += b - a
        ends.append(b)
        cum.append(run)

    def shift(x):
        k = bisect.bisect_right(ends, x)
        return x - (cum[k - 1] if k else 0)

    lines = []
    for a, b, i in cuts:
        f = feats[i]
        if i in solos:
            lines.append(f"Partial excision: {chrom}:{f.start}-{f.end} reduced to "
                         f"{chrom}:{f.start}-{a} (removed {b - a} bases)")
        else:
            lines.append(f"Full excision: {chrom}:{f.start}-{f.end} (removed {b - a} bases)")

    debt = Counter()
    for i in dels:
        if cp.categories[i] is tc.Category.INTACT and names[i].family in cutpaste_set:
            debt[names[i].family] += 1

    name = {i: cp.names[i] for i in range(len(feats)) if i not in dels}
    for i in solos:
        base, sep, tail = name[i].partition(";")
        name[i] = base + "_SOLO" + sep + tail
    lost = {eids[i] for i in dels}
    for i in name:
        if eids[i] in lost and not names[i].is_gene:
            name[i] = tc.mark_frag(name[i])

    # consecutive pieces of one element with every row between them deleted join
    out, joined, last, run_start = [], set(), None, 0
    for i in order:
        if i in dels:
            continue
        f = feats[i]
        s = shift(f.start)
        e = s + solos[i] if i in solos else shift(f.end)
        if last is not None and eids[last] == eids[i] and tc.disagreement(feats[last], f) is None:
            o = out[-1]
            out[-1] = tc.Feature(chrom, o.start, e, tc.join_names(o.name, name[i]), o.tsd, o.strand,
                                 eid=eids[i])
            joined.add(eids[i])
            what = ("joined side-by-side pieces of one element" if rank[i] == rank[last] + 1
                    else "joined after removing the features between them")
            lines.append(f"Excision (nest group consolidation): {chrom}:{run_start}-{f.end} {what}")
        else:
            out.append(tc.Feature(chrom, s, e, name[i], f.tsd, f.strand, eid=eids[i]))
            run_start = f.start
        last = i
    rows = Counter(o.eid for o in out)
    for k, o in enumerate(out):
        if o.eid in joined and rows[o.eid] == 1 and not o.parsed.is_frag:
            out[k] = tc.Feature(chrom, o.start, o.end, tc.strip_own_cuts(o.name), o.tsd, o.strand,
                                eid=o.eid)
    return dict(seq=new_seq, feats=out, lines=lines, debt=debt, cuts=[(a, b) for a, b, _ in cuts])


def _run_task(task):
    chrom, seq, cp, selected, solo_freq, step_seed, cutpaste_set = task
    if cp is None:
        return dict(seq=seq, feats=[], lines=[], debt=Counter(), cuts=[])
    rand = _rng.py_rng(step_seed, _rng.EXCISE_SOLO, chrom)
    return apply_deletions(chrom, seq, cp, selected, solo_freq, rand, cutpaste_set)


# =============================================================================
# Figures
# =============================================================================

def plot_lognormal(sigma, outname):
    """The log-normal gene selection curve (mu = sigma^2)."""
    mu = sigma ** 2
    x_max = math.exp(mu + 3 * sigma)
    x = np.linspace(0.001, x_max, 500)
    pdf = (1 / (x * sigma * np.sqrt(2 * math.pi)) * np.exp(- (np.log(x) - mu) ** 2 / (2 * sigma ** 2)))
    plt.figure(figsize=(6, 4))
    plt.plot(x, pdf, lw=2)
    plt.xlabel("Gene Weight")
    plt.ylabel("Probability Density")
    plt.title(f"Log-normal Distribution (μ = {mu:.2f}, σ = {sigma:.2f})")
    plt.tight_layout()
    plt.savefig(outname)
    plt.close()
    print(f"Log-normal distribution figure saved as {outname}")


def plot_weighted_candidate_curve(k, L95, outname):
    """Deletion weight exp(-k * (1 - min(L, L95) / L95)) against length."""
    L = np.linspace(0, L95, 500)
    weight = np.exp(-k * (1 - (L / L95)))
    plt.figure(figsize=(6, 4))
    plt.plot(L, weight, lw=2)
    plt.xlabel("Feature Length (L)")
    plt.ylabel("Excision Weight")
    plt.title(f"Weighted Candidate Selection Curve (k = {k:.2f})")
    plt.tight_layout()
    plt.savefig(outname)
    plt.close()
    print(f"Weighted candidate selection curve figure saved as {outname}")


# =============================================================================
# Main
# =============================================================================

def parse_args(argv=None):
    parser = argparse.ArgumentParser(
        description="Simulate TE deletions from a genome FASTA and its PrinTE BED (0-based, "
                    "half-open): count, select genome-wide, then delete (or turn intact "
                    "LTR-RTs into solo LTRs) chromosome by chromosome. The same --seed gives "
                    "the same output for any -m.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    parser.add_argument("--genome", required=True, help="Input genome FASTA file.")
    parser.add_argument("--bed", required=True,
                        help="PrinTE BED of the genome (7 columns with element IDs; a BED without "
                             "them gets them from its names; later columns are ignored).")
    parser.add_argument("--output", required=True, help="Output prefix (writes <prefix>.fasta and <prefix>.bed).")
    parser.add_argument("--rate", type=float, default=1e-4,
                        help="Deletion rate per generation per unit of disrupted-gene weight.")
    parser.add_argument("--generations", type=int, default=1, help="Number of generations to simulate.")
    parser.add_argument("--seed", type=int, default=42, help="Step seed for the random streams.")
    parser.add_argument("--soloLTR_freq", type=float, default=0,
                        help="Percent of deleted intact LTR-RTs that leave a solo LTR.")
    parser.add_argument("--sigma", type=float, default=1.0, help="Sigma of the log-normal gene weights.")
    parser.add_argument("--k", type=float, default=1.0,
                        help="Length bias of the deletion weights: exp(-k * (1 - min(L, S) / S)) "
                             "for a TE of length L and the length scale S (0 = off).")
    parser.add_argument("--length_scale_lib", metavar="FASTA",
                        help="TE library whose 95th-percentile length is the length scale S "
                             "(PrinTE passes the run's library). Default: the 95th percentile "
                             "of the whole TEs (not fragments or solo LTRs) in --bed.")
    parser.add_argument("--no_fig", action="store_true", help="Do not write PDF figures.")
    parser.add_argument("--fix_ex", type=float,
                        help="Fixed deletion rate per bp per generation (count = fix_ex * genome size * generations).")
    parser.add_argument("--sel_coeff", type=float, default=0.0,
                        help="Selection coefficient favoring the deletion of TEs that split a gene.")
    parser.add_argument("--euch_het_buffer", type=int, default=0, help="Buffer (bp) around genes treated as euchromatin.")
    parser.add_argument("--euch_het_bias", type=float, default=1.0, help="Weight factor for TEs in euchromatin.")
    parser.add_argument("-m", "--max-chrom", type=int, default=1, help="Chromosomes processed in parallel.")
    parser.add_argument("--TE_ratio", dest="te_ratio_file", default=None,
                        help="ratios.tsv; families marked 'cutpaste' (5th column) owe re-insertions.")
    parser.add_argument("--debt_out", default=None,
                        help="Write the cut-and-paste debt here, always (empty when nothing is owed). "
                             f"Without it, {DEFAULT_DEBT} is written when --TE_ratio has cut-and-paste "
                             "families.")
    parser.add_argument("--promoter-boundary", type=int, default=0,
                        help="bp up- and downstream of genes within which a TE also disrupts the gene "
                             "(rate mode); 0 counts only genes split by an insertion.")
    return parser.parse_args(argv)


def main(argv=None):
    args = parse_args(argv)
    genome = read_fasta(args.genome)
    lengths = {}
    for name, seq in genome:
        if name in lengths:
            sys.exit(f"Error: {args.genome}: sequence name {name!r} appears twice.")
        lengths[name] = len(seq)
    try:
        feats = tc.read_bed(args.bed)
    except (OSError, tc.BedFormatError) as e:
        sys.exit(f"Error: {e}")
    for f in feats:
        if f.chrom not in lengths:
            sys.exit(f"Error: {args.bed}:{f.lineno}: chromosome {f.chrom!r} is not in {args.genome}.")
        if f.end > lengths[f.chrom]:
            sys.exit(f"Error: {args.bed}:{f.lineno}: {f.chrom}:{f.start}-{f.end} runs past the "
                     f"chromosome end ({lengths[f.chrom]} bp).")
    prev = {}
    for f in sorted(feats, key=lambda x: (x.chrom, x.start, x.end)):
        p = prev.get(f.chrom)
        if p is not None and f.start < p.end:
            first, second = sorted((p, f), key=lambda x: x.lineno)
            sys.exit(f"Error: {args.bed}:{second.lineno}: {second.chrom}:{second.start}-{second.end} "
                     f"overlaps {first.chrom}:{first.start}-{first.end} (line {first.lineno}); "
                     f"PrinTE features must not overlap.")
        if p is None or f.end > p.end:
            prev[f.chrom] = f
    genome_size = sum(lengths.values())
    try:
        cutpaste_set = _cc.load_cutpaste_set(args.te_ratio_file)
    except (OSError, _cc.RatiosError) as e:
        sys.exit(f"Error: {e}")
    by_chrom = defaultdict(list)
    for f in feats:
        by_chrom[f.chrom].append(f)
    try:
        parses = {c: tc.ChromParse(by_chrom[c]) for c in sorted(by_chrom)}
    except tc.BedFormatError as e:
        sys.exit(f"Error: {args.bed}: {e}")
    if any(cp.legacy for cp in parses.values()):
        print("BED without element IDs: element IDs assigned from names.")

    genes = {f.parsed.base for f in feats if f.parsed.is_gene}
    gene_weights = gene_weights_for(genes, args.sigma, args.seed, draw=args.fix_ex is None)
    if not args.no_fig and args.fix_ex is None:
        plot_lognormal(args.sigma, "lognormal_distribution.pdf")

    eligible = [(c, i) for c, cp in parses.items() for i in cp.order
                if not cp.feats[i].parsed.is_gene]
    # The length scale of -k: the library's, the same in every step; without a library, that
    # of the whole TEs (not fragments or solo LTRs) here, so short pieces do not pull it down.
    if args.length_scale_lib:
        try:
            L95 = tc.length_scale(args.length_scale_lib)
        except (OSError, tc.InputError) as e:
            sys.exit(f"Error: --length_scale_lib: {e}")
        source = f"95th percentile of {args.length_scale_lib}"
    else:
        whole = [parses[c].feats[i].length for c, i in eligible
                 if not (parses[c].feats[i].parsed.is_frag or parses[c].feats[i].parsed.is_solo)]
        lens = whole or [parses[c].feats[i].length for c, i in eligible]
        L95 = float(np.percentile(lens, 95)) if lens else 0.0
        source = "95th percentile of the whole TEs in the BED"
    if eligible:
        print(f"Length scale of the deletion bias (-k {args.k:g}): {L95:.0f} bp ({source})")
    if eligible and not args.no_fig:
        plot_weighted_candidate_curve(args.k, L95, "weighted_candidate_selection.pdf")

    if args.fix_ex is not None:
        lam = args.fix_ex * genome_size * args.generations
    else:
        disrupted = disrupted_genes(parses, args.promoter_boundary)
        wsum = math.fsum(gene_weights.get(g, 1.0) for g in sorted(disrupted))
        print(f"Disrupted genes (unique): {len(disrupted)}")
        print(f"Sum of disrupted gene weights: {wsum:.4f}")
        if args.promoter_boundary > 0:
            print(f"Promoter boundary enabled: ±{args.promoter_boundary} bp")
        lam = args.rate * args.generations * wsum
    count = int(_rng.np_rng(args.seed, _rng.EXCISE_COUNT).poisson(lam))
    if args.fix_ex is None:
        print(f"Lambda for Poisson (rate mode): {lam:.4f}")
        print(f"Number of TE excisions to simulate: {count}")
    print(f"Calculated number of TE excisions: {count}")

    euch = (euchromatin_intervals(parses, args.euch_het_buffer)
            if args.fix_ex is None and args.euch_het_buffer > 0 else {})
    euch_starts = {c: [s for s, _ in iv] for c, iv in euch.items()}
    gene_of_middle = {}
    for c, cp in parses.items():
        for p, m, _n in cp.nest_groups():
            if cp.feats[p].parsed.is_gene:
                gene_of_middle[(c, m)] = cp.feats[p].parsed.base
    weights = []
    for c, i in eligible:
        f = parses[c].feats[i]
        w = math.exp(-args.k * (1 - min(f.length, L95) / L95)) if L95 > 0 else 1.0
        if c in euch:
            mid = (f.start + f.end) // 2
            k = bisect.bisect_right(euch_starts[c], mid) - 1
            if k >= 0 and euch[c][k][0] <= mid <= euch[c][k][1]:
                w *= args.euch_het_bias
        if (c, i) in gene_of_middle:
            w *= 1 + args.sel_coeff * gene_weights.get(gene_of_middle[(c, i)], 1.0) * args.generations
        weights.append(w)
    picked = weighted_sample(weights, count, _rng.py_rng(args.seed, _rng.EXCISE_SELECT))
    print(f"Selected {len(picked)} removal events.")
    selected = defaultdict(list)
    for k in picked:
        c, i = eligible[k]
        selected[c].append(i)

    tasks = [(name, seq, parses.get(name), selected.get(name, []), args.soloLTR_freq, args.seed,
              frozenset(cutpaste_set)) for name, seq in genome]
    if args.max_chrom > 1 and len(tasks) > 1:
        with concurrent.futures.ProcessPoolExecutor(max_workers=args.max_chrom) as exe:
            results = list(exe.map(_run_task, tasks))
    else:
        results = [_run_task(t) for t in tasks]

    debt = Counter()
    for res in results:
        for line in res["lines"]:
            print(line)
        debt.update(res["debt"])
    if cutpaste_set or args.debt_out:
        path = args.debt_out or DEFAULT_DEBT
        _cc.write_debt(path, debt)
        print(f"Cut-and-paste relocation: {sum(debt.values())} intact element(s) excised "
              f"-> {path} ({len(debt)} families).")
    write_fasta([(name, res["seq"]) for (name, _), res in zip(genome, results)], args.output + ".fasta")
    print(f"Updated FASTA written to {args.output}.fasta")
    out = sorted((f for res in results for f in res["feats"]), key=lambda f: (f.chrom, f.start, f.end))
    with open(args.output + ".bed", "w") as fh:
        for f in out:
            fh.write(f.bed7() + "\n")
    print(f"Updated BED written to {args.output}.bed")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
