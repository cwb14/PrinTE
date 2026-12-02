#!/usr/bin/env python3
"""Insert TEs into a genome that already contains genes and TEs (one PrinTE step).

One step:
  1. Count. Rate mode: lambda = --rate x intact TEs of copy-and-paste families x
     --generations (intact as printe.te_classify defines it); fixed mode (--fix_in):
     lambda = --fix_in x genome size x --generations. The count is Poisson(lambda).
  2. Families and donors. Rate mode: families in proportion to the intact TEs of each
     family in the genome (its current composition); fixed mode: the --TE_ratio weights of
     the copy-and-paste families that have a member in --TE. The donor is a record of --TE
     drawn uniformly within the family: --TE holds one record per intact copy (names may
     repeat), so an element with more copies is drawn more often and the new copy inherits
     the drawn copy's own sequence. A family with no record falls back to the
     copy-and-paste records of --TE, and with none of those the event is dropped and counted
     as unplaced.
     Births (rate mode): Poisson(--birth_rate x N0 x --generations) more, N0 from
     --birth_count (or the first line of a -bf file), families from the --TE_ratio
     weights, donors drawn the same way from the records of --birth_lib.
     Cut-and-paste debt (--debt_in, else ./cutpaste_debt.tsv when present): each element
     an earlier step excised is re-inserted --cutpaste_reinsertion times on average, from
     its own family; debt no member of the family can pay is logged and dropped.
  3. Chromosomes. Each event goes to a chromosome in proportion to its insertion weight:
     the number of insertion points, those within --euch_het_buffer bp of a gene counting
     --euch_het_bias times (rate mode), those strictly inside a gene not at all
     (--disable_genes, fixed mode).
  4. Placement, chromosome by chromosome in event order: a point drawn from the same
     weights in the coordinates of the moment (the gene windows move and split as
     insertions shift and cut the genes), the family's TSD duplicated after the TE, a random
     strand. A TE landing strictly inside a feature splits it: both pieces are named
     <feature>;CUT_BY:<header> and keep its TSD and strand; the TE is named
     <header>;NESTED_IN:<feature>.

Element IDs (BED column 7, e<G>.<K>, te_classify): every input row keeps its ID, and both
pieces of a feature split by an insertion keep it. Every TE inserted in the step (a
transposition, a birth or a debt repayment) gets e<g>.<k>: g = --generation (the step's end
generation, >= 1; generation 0 is the genome before the first step), k = its insertion order
on its chromosome, from 0 with no gap. An input BED that already holds an element of
generation g is refused. A BED without element IDs (six columns, or a bare new_TE column from
an earlier PrinTE) gets them from te_classify, as TE_exciser does; bare new_TE flags are
dropped with a warning (the driver's legacy mutation pass consumes them first).

Random streams (printe.rng, from --seed): insert.count, insert.family (families and
donors), insert.births, insert.debt, insert.assign (event order and chromosomes) and one
insert.place stream per chromosome. The births' count is drawn on insert.births and their
families and donors on insert.births with the key 'family'. Chromosomes are drawn over in
sorted name order.
Output: FASTA in input order (one line per sequence); BED sorted by chromosome and start
(0-based, half-open) with exactly 7 columns, the 7th the element ID; per-insertion log lines
in sorted chromosome order, ending in " (born)" for born TEs. The same --seed gives the same
output for any -m and any FASTA record order.

Example:
  python -m printe.nest_inserter --genome genome.fasta --TE lib.fa --bed genome.bed \\
      --output gen100_nest --rate 1e-8 --generations 100 --generation 100 --seed 42 \\
      --TE_ratio ratios.tsv \\
      -b 1e-8 --birth_count 2000 --birth_lib lib_clean.fa --debt_in gen0_cutpaste_debt.tsv
"""

import argparse
import multiprocessing
import os
import re
import sys
from collections import Counter

from . import cutpaste_common as _cc
from . import rng as _rng
from . import te_classify as tc

# Read when --debt_in is not given (standalone use); never deleted.
DEFAULT_DEBT = "cutpaste_debt.tsv"


def parse_args(argv=None):
    parser = argparse.ArgumentParser(
        allow_abbrev=False,
        description="Insert TE sequences at random positions of a genome, nesting them in "
                    "existing features; writes the updated FASTA and BED (0-based, half-open).")
    parser.add_argument("--genome", required=True, help="Input genome FASTA file.")
    parser.add_argument("--TE", required=True,
                        help="FASTA of the TEs that can transpose (may be empty).")
    parser.add_argument("--rate", type=float, default=1e-8,
                        help="Rate of TE insertions per intact TE per generation. Default=1e-8")
    parser.add_argument("--generations", type=int, default=1,
                        help="Number of generations to simulate. Default=1")
    parser.add_argument("--generation", default=None,
                        help="Required: the step's end generation, a whole number >= 1 (0 is "
                             "the genome before the first step). The TEs inserted in this step "
                             "get element IDs e<generation>.<k>.")
    parser.add_argument("--bed", required=True,
                        help="PrinTE BED of the genome (7 columns with element IDs; a BED "
                             "without them gets them from te_classify).")
    parser.add_argument("--output", required=True, help="Output prefix (for .bed and .fasta).")
    parser.add_argument("--seed", type=int, default=None,
                        help="Step seed for the random streams (drawn and printed when not given).")
    parser.add_argument("--fix_in", type=float, default=None,
                        help="Fixed rate of TE insertions per base per generation "
                             "(overrides --rate and --birth_rate, if provided).")
    parser.add_argument("-b", "--birth_rate", type=float, default=0.0,
                        help="Birth rate of new TEs per TE of the starting genome per generation "
                             "(rate mode). Supports scientific (e.g. 1e-2) and numeric (e.g. 10) "
                             "formats. Default=0.0")
    parser.add_argument("--birth_count", type=int, default=None,
                        help="N0, the number of TEs in the starting genome that --birth_rate "
                             "scales (python -m printe.te_classify survey: the 'te' line).")
    parser.add_argument("-bf", "--birth_file",
                        help="Older way to give N0: a file whose first line reads like "
                             "'... 49 TEs ...' (burnin.stat). --birth_count takes precedence.")
    parser.add_argument("--birth_lib", default=None,
                        help="FASTA the born TEs are copied from: the original clean library "
                             "(default: --TE).")
    parser.add_argument("--TE_ratio", dest="TE_ratio_file",
                        help="File with TE category ratios. Format: <te_class> <te_superfamily> "
                             "<non-normalized ratio> per line ('#' lines are comments).")
    parser.add_argument("--debt_in", default=None,
                        help="Cut-and-paste debt the previous step left "
                             f"(gen<N>_cutpaste_debt.tsv); read, never deleted. Without it, "
                             f"./{DEFAULT_DEBT} is read when present.")
    parser.add_argument("--euch_het_buffer", type=int, default=None,
                        help="Buffer (in bp) around gene features to be considered euchromatin. "
                             "Only interpreted in rate mode.")
    parser.add_argument("--euch_het_bias", type=float, default=None,
                        help="Bias factor to increase probability of TE insertion in euchromatin. "
                             "Only interpreted in rate mode.")
    parser.add_argument("-m", "--max_processes", type=int, default=1,
                        help="Number of chromosomes to process simultaneously. Default=1")
    parser.add_argument("--disable_genes", action="store_true",
                        help="Disable insertion into genes (only effective if --fix_in is provided).")
    parser.add_argument("--cutpaste_reinsertion", type=float, default=1.0,
                        help="Expected successful re-insertions per excised cut-and-paste "
                             "element. 1.0 conserves copy number (strict one-to-one "
                             "excision-reinsertion); <1.0 models failed re-insertion "
                             "(net loss); >1.0 models replication/repair-coupled "
                             "amplification (net gain). Default=1.0")
    args = parser.parse_args(argv)
    for name in ("rate", "fix_in", "birth_rate", "birth_count", "euch_het_buffer",
                 "euch_het_bias", "cutpaste_reinsertion", "generations"):
        v = getattr(args, name)
        if v is not None and v < 0:
            parser.error(f"--{name} must be >= 0.")
    if args.max_processes < 1:
        parser.error("--max_processes must be >= 1.")
    if args.generation is None:
        sys.exit("Error: --generation is required: the step's end generation, a whole number "
                 ">= 1 (the new TEs' element IDs are e<generation>.<k>).")
    if not re.fullmatch(r"[0-9]+", args.generation) or int(args.generation) < 1:
        sys.exit(f"Error: --generation must be a whole number >= 1 (generation 0 is the genome "
                 f"before the first step), got {args.generation!r}.")
    args.generation = int(args.generation)
    return args


# --------------------------------------------------------------------------------------
# Inputs
# --------------------------------------------------------------------------------------

def _fasta_records(path, what):
    """Yield (name, sequence) in file order, one record at a time; name = the header up to
    the first whitespace. Exits with a one-line error when the file cannot be read."""
    try:
        fh = open(path)
    except OSError as e:
        sys.exit(f"Error: cannot read {what} {path}: {e.strerror or e}")
    name, chunks = None, []
    with fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(chunks)
                words = line[1:].split()
                name, chunks = (words[0] if words else ""), []
            elif name is not None:
                chunks.append(line.strip())
    if name is not None:
        yield name, "".join(chunks)


def read_genome(path):
    """[(name, bytearray)] in file order. Exits on a duplicate or empty name."""
    out, seen = [], set()
    for name, seq in _fasta_records(path, "--genome"):
        if not name or name in seen:
            sys.exit(f"Error: {path}: sequence name {name!r} is empty or appears twice.")
        seen.add(name)
        out.append((name, bytearray(seq.encode("ascii"))))
    if not out:
        sys.exit(f"Error: {path}: no sequences.")
    return out


def read_library(path, what="--TE"):
    """[(name, uppercase sequence)], every record in file order (names = header up to the
    first whitespace; several records may share a name, one per copy). Records whose name
    contains ';' (the BED tag separator) or that have no sequence cannot be inserted:
    skipped with a warning."""
    out, skipped, not_dna = [], Counter(), 0
    for name, seq in _fasta_records(path, what):
        if not name or ";" in name:
            skipped["a name that is empty or contains ';'"] += 1
        elif not seq:
            skipped["no sequence"] += 1
        else:
            seq, n = _cc.dna_only(seq.upper())
            not_dna += n
            out.append((name, seq))
    for why, n in sorted(skipped.items()):
        print(f"warning: {path}: skipped {n} record(s) with {why}", file=sys.stderr)
    _cc.not_dna_warning(path, not_dna)
    return out


def read_features(path, lengths):
    """Features of a PrinTE BED (te_classify.read_bed, strict), checked against the genome."""
    try:
        feats = tc.read_bed(path)
    except (OSError, tc.BedFormatError) as e:
        sys.exit(f"Error: {e}")
    for f in feats:
        if f.chrom not in lengths:
            sys.exit(f"Error: {path}:{f.lineno}: chromosome {f.chrom!r} is not in the genome FASTA.")
        if f.end > lengths[f.chrom]:
            sys.exit(f"Error: {path}:{f.lineno}: {f.chrom}:{f.start}-{f.end} runs past the "
                     f"chromosome end ({lengths[f.chrom]} bp).")
    return feats


def birth_count_from_file(path):
    """N0 from the first line of a -bf file ('... 49 TEs ...')."""
    try:
        with open(path) as fh:
            line = fh.readline().strip()
    except OSError as e:
        sys.exit(f"Error reading birth_file: {e}")
    m = re.search(r"(\d+)\s+TEs", line)
    if not m:
        sys.exit(f"Error: could not read the number of TEs from the first line of {path}.")
    return int(m.group(1))


def family_of(name):
    return tc.parse_name(name).family or ("unknown", "unknown")


def fam_str(fam):
    return f"{fam[0]}/{fam[1]}"


# --------------------------------------------------------------------------------------
# Insertion weights along a chromosome
# --------------------------------------------------------------------------------------
# Insertion points of a sequence of length L are 0..L (point p goes before base p). Every
# point weighs 1, except points inside "windows" [a, c) that all weigh `weight`:
#   rate mode, chromatin bias:  points within buffer bp of a gene, weight = bias
#   fixed mode, --disable_genes: points strictly inside a gene, weight = 0

def merge(intervals):
    out = []
    for a, c in sorted(intervals):
        if out and a <= out[-1][1]:
            if c > out[-1][1]:
                out[-1][1] = c
        else:
            out.append([a, c])
    return out


def windows(genes, length, mode, buffer):
    """Sorted, disjoint windows of insertion points for the gene intervals [(start, end)]."""
    if mode == "bias":
        return merge((max(0, s - buffer), min(length + 1, e + buffer + 1)) for s, e in genes)
    if mode == "nogene":
        return merge((s + 1, e) for s, e in genes if e - s > 1)
    return []


def total_weight(length, wins, weight):
    return (length + 1) + (weight - 1) * sum(c - a for a, c in wins)


def draw_point(length, wins, weight, u):
    """The insertion point (0..length) at quantile u (uniform in [0, 1)) of the weights."""
    r = u * total_weight(length, wins, weight)
    extra, prev = 0.0, 0          # extra = (weight - 1) x window points so far
    for a, c in wins:
        start = a + extra
        if r < start:
            return max(prev, min(int(r - extra), a - 1))
        span = weight * (c - a)
        if r < start + span:
            return max(a, min(a + int((r - start) / weight), c - 1))
        extra += (weight - 1) * (c - a)
        prev = c
    return max(prev, min(int(r - extra), length))


def shift_genes(genes, p, shift):
    """Gene intervals after inserting `shift` bp at point p (a gene containing p splits)."""
    out = []
    for s, e in genes:
        if e <= p:
            out.append((s, e))
        elif s >= p:
            out.append((s + shift, e + shift))
        else:
            out += [(s, p), (p + shift, e + shift)]
    return out


# --------------------------------------------------------------------------------------
# One chromosome
# --------------------------------------------------------------------------------------

def insert_chromosome(chrom, seq, feats, events, rand, density=("uniform", 1.0, 0), generation=0):
    """Apply one chromosome's insertion events in order.

    seq: bytearray, edited in place. feats: [start, end, name, tsd, strand, eid] lists.
    events: [(header, sequence, record)] in order, record = (library, index) with library
    'TE' or 'birth' (born TEs, logged with "(born)"); the k-th event's TE gets element ID
    e<generation>.<k>.
    density: (mode, weight, buffer) with mode 'uniform', 'bias' or 'nogene'.
    rand: the chromosome's insert.place stream. Returns (features sorted by start,
    log lines, nested count, non-nested count)."""
    mode, weight, buffer = density
    genes = sorted((f[0], f[1]) for f in feats if tc.parse_name(f[2]).is_gene) \
        if mode != "uniform" else []
    lines, nested, non_nested = [], 0, 0
    oriented = {}
    for k, (header, te_seq, record) in enumerate(events):
        length = len(seq)
        wins = windows(genes, length, mode, buffer)
        p = draw_point(length, wins, weight, rand.random())
        t = _cc.tsd_length(family_of(header), rand)
        strand = "+" if rand.random() < 0.5 else "-"
        key = (record, strand)
        if key not in oriented:
            s = te_seq if strand == "+" else _cc.reverse_complement(te_seq)
            oriented[key] = s.encode("ascii")
        te = oriented[key]
        if t > p:
            lines.append(f"Warning: TSD length {t} is greater than insertion position {p} on "
                         f"{chrom}. Reducing.")
            t = p
        tsd = bytes(seq[p - t:p])
        tsd_text = tsd.decode("ascii") if t else "NA"
        seq[p:p] = te + tsd
        shift = len(te) + t
        hosts, out = [], []
        for f in feats:
            if f[1] <= p:
                out.append(f)
            elif f[0] >= p:
                f[0] += shift
                f[1] += shift
                out.append(f)
            else:
                name = f"{f[2]};CUT_BY:{header}"
                out.append([f[0], p, name, f[3], f[4], f[5]])
                out.append([p + shift, f[1] + shift, name, f[3], f[4], f[5]])
                hosts.append(f[2])
        name = header + "".join(f";NESTED_IN:{h}" for h in hosts)
        out.append([p, p + len(te), name, tsd_text, strand, f"e{generation}.{k}"])
        feats = out
        if genes:
            genes = shift_genes(genes, p, shift)
        lines.append(f"Insertion on {chrom}: Inserted TE '{header}' at position {p}, "
                     f"strand={strand}, TSD={tsd_text}" + (" (born)" if record[0] == "birth" else ""))
        if hosts:
            lines.append(f"  => Nested inside an existing feature. TE name now: {name}")
            nested += 1
        else:
            non_nested += 1
    feats.sort(key=lambda f: (f[0], f[1]))
    return feats, lines, nested, non_nested


def _run_task(task):
    chrom, seq, feats, events, step_seed, density, generation = task
    rand = _rng.py_rng(step_seed, _rng.INSERT_PLACE, chrom)
    feats, lines, nested, non_nested = insert_chromosome(chrom, seq, feats, events, rand, density,
                                                         generation)
    return chrom, seq, feats, lines, nested, non_nested


# --------------------------------------------------------------------------------------
# Events
# --------------------------------------------------------------------------------------

def pools_by_family(lib):
    """{family: [indices of its records in library order]}."""
    pools = {}
    for i, (name, _seq) in enumerate(lib):
        pools.setdefault(family_of(name), []).append(i)
    return pools


def ratio_weights(rows, pools, what, exclude=frozenset()):
    """{family: intact weight} of the ratio rows (later rows replace earlier ones) whose
    family has a member in pools, minus `exclude`. Prints one warning line naming the
    families with a positive weight and no member."""
    weights = {}
    for r in rows:
        if r.family not in exclude:
            weights[r.family] = r.intact
    missing = sorted(f for f, w in weights.items() if w > 0 and f not in pools)
    if missing:
        print(f"warning: --TE_ratio families with no member in the {what} (weights renormalized "
              f"over the others): {', '.join(fam_str(f) for f in missing)}", file=sys.stderr)
    return {f: w for f, w in sorted(weights.items()) if f in pools and w > 0}


def draw_families(rand, weights, n):
    fams = list(weights)
    if not fams or n == 0:
        return [None] * n
    return rand.choices(fams, weights=[weights[f] for f in fams], k=n)


def allocate_families(rand, counts, n):
    """n families in proportion to counts: rounded shares, the remainder drawn at random."""
    fams = sorted(counts)
    total = sum(counts.values())
    if n == 0 or total == 0:
        return []
    out = []
    for f in fams:
        out += [f] * round(n * counts[f] / total)
    diff = n - len(out)
    if diff > 0:
        out += rand.choices(fams, weights=[counts[f] for f in fams], k=diff)
    for _ in range(-diff):
        out.pop(rand.randrange(len(out)))
    return out


def main(argv=None):
    args = parse_args(argv)
    if args.fix_in is not None and args.euch_het_bias not in (None, 1.0):
        print("Note: --euch_het_buffer and --euch_het_bias apply in rate mode only; ignored with --fix_in.")
    step_seed = args.seed
    if step_seed is None:
        step_seed = int.from_bytes(os.urandom(4), "little")
        print(f"No --seed given; using seed {step_seed}.")

    print("Reading genome FASTA ...")
    genome = read_genome(args.genome)
    lengths = {name: len(seq) for name, seq in genome}
    genome_size = sum(lengths.values())
    print(f"Genome size: {genome_size} bases")

    print("Reading TE FASTA ...")
    lib = read_library(args.TE)
    pools = pools_by_family(lib)
    print(f"TE library: {len(lib)} record(s) in {len(pools)} famil{'y' if len(pools) == 1 else 'ies'}")

    print("Reading BED file ...")
    feats = read_features(args.bed, lengths)

    rows = []
    if args.TE_ratio_file:
        try:
            rows = _cc.read_ratios(args.TE_ratio_file)
        except (OSError, _cc.RatiosError) as e:
            sys.exit(f"Error reading TE_ratio_file: {e}")
    cutpaste = frozenset(r.family for r in rows if r.cutpaste)

    legacy = bool(feats) and feats[0].eid is None
    flags = sum(1 for f in feats if f.eid is None and f.extra[:1] == ("new_TE",))
    survey = tc.survey(feats)          # on a BED without element IDs, also assigns them
    if legacy:
        print("BED without element IDs: element IDs assigned from names.")
    if flags:
        print(f"warning: {args.bed}: dropped {flags} bare new_TE flag(s) of an earlier PrinTE; "
              f"the driver's legacy mutation pass should consume them before this step.",
              file=sys.stderr)
    for f in feats:
        if int(f.eid[1:].partition(".")[0]) == args.generation:
            sys.exit(f"Error: {args.bed}: element {f.eid} ({f.chrom}:{f.start}-{f.end}) already has "
                     f"generation {args.generation}; this step (--generation {args.generation}) "
                     f"would give its new TEs the same element IDs.")
    intact = dict(survey.intact_by_family)
    excluded = sorted(f for f in intact if f in cutpaste)
    if cutpaste:
        print(f"Cut-and-paste: excluded {len(excluded)} family(ies) present in the genome from "
              f"replicative insertion ({len(cutpaste)} flagged in ratios).")
    replicative = {f: n for f, n in intact.items() if f not in cutpaste}
    intact_count = sum(replicative.values())
    if args.fix_in is None and intact and intact_count == 0:
        print("Warning: all intact TEs in the genome belong to cut-and-paste families; "
              "replicative insertion rate is 0 this generation (relocation debt, if any, "
              "still applies).")
    print(f"Total number of intact TEs from BED: {intact_count}")
    print("Distribution of intact TEs by (te_class, te_superfamily):")
    for fam, n in sorted(replicative.items()):
        print(f"  {fam_str(fam)}: {n}")

    # 1. count
    if args.fix_in is not None:
        lam = args.fix_in * genome_size * args.generations
        print(f"Using fixed insertion rate: {args.fix_in} per base per generation")
    else:
        lam = args.rate * intact_count * args.generations
        print(f"Rate (per intact TE per generation): {args.rate}")
        print(f"Generations: {args.generations}")
    n_ins = int(_rng.np_rng(step_seed, _rng.INSERT_COUNT).poisson(lam))
    print(f"Lambda (expected insertions): {lam}")
    print(f"Simulated total TE insertions to perform: {n_ins}")

    # 2. families and donors: events are (header, source library)
    fam_rand = _rng.py_rng(step_seed, _rng.INSERT_FAMILY)
    if args.fix_in is not None:
        if not args.TE_ratio_file:
            sys.exit("Error: --TE_ratio file must be provided if --fix_in is used.")
        if not rows:
            sys.exit("Error: No TE ratio information loaded from TE_ratio_file.")
        if not any(r.family not in cutpaste for r in rows):
            sys.exit("Error: all TE ratio families are cut-and-paste; "
                     "no replicative families to insert in fix_in mode.")
        families = draw_families(fam_rand, ratio_weights(rows, pools, "TE library", cutpaste), n_ins)
    else:
        families = allocate_families(fam_rand, replicative, n_ins)
    fallback = [i for i, (name, _seq) in enumerate(lib) if family_of(name) not in cutpaste]
    events, unplaced, fell_back = [], 0, Counter()
    for fam in families:
        pool = pools.get(fam) if fam is not None else None
        if not pool:
            if not fallback:
                unplaced += 1
                continue
            pool = fallback
            fell_back[fam_str(fam) if fam else "a family with no member"] += 1
        events.append(("TE", fam_rand.choice(pool)))
    for what, n in sorted(fell_back.items()):
        print(f"Note: {n} insertion(s) of {what} have no donor of their family in the TE "
              f"library; drawn uniformly from its copy-and-paste records instead.")

    # births (rate mode)
    birth_lib = lib
    if args.fix_in is None and args.birth_rate > 0:
        n0 = args.birth_count
        if n0 is None and args.birth_file:
            n0 = birth_count_from_file(args.birth_file)
            print(f"warning: N0 = {n0} TEs from the first line of {args.birth_file} (every TE of "
                  f"the burn-in, fragments included); pass --birth_count N0 instead.", file=sys.stderr)
        elif n0 is not None and args.birth_file:
            print(f"Note: --birth_count {n0} given; {args.birth_file} is not read.")
        if n0 is None:
            print("Note: no --birth_count (or -bf) given, so no TEs are born.")
        elif not rows:
            print("Note: births need --TE_ratio weights; no TEs are born.")
        else:
            if args.birth_lib:
                birth_lib = read_library(args.birth_lib, "--birth_lib")
            else:
                print("Note: no --birth_lib given; born TEs are copied from --TE.")
            birth_pools = pools_by_family(birth_lib)
            lam_b = args.birth_rate * n0 * args.generations
            n_born = int(_rng.np_rng(step_seed, _rng.INSERT_BIRTHS).poisson(lam_b))
            # the families and donors of the births draw on the key 'family' of the same
            # purpose: a stream of their own, apart from the count
            b_rand = _rng.py_rng(step_seed, _rng.INSERT_BIRTHS, "family")
            print(f"Number of born TEs to insert: {n_born} (lambda {lam_b:.6g} = birth_rate "
                  f"{args.birth_rate} x N0 {n0} x generations {args.generations})")
            weights = ratio_weights(rows, birth_pools, "birth library")
            if n_born and not weights:
                print("Note: no --TE_ratio family has a member in the birth library; born TEs "
                      "are drawn uniformly from it.")
            for fam in draw_families(b_rand, weights, n_born):
                pool = birth_pools.get(fam) if fam is not None else list(range(len(birth_lib)))
                if not pool:
                    unplaced += 1
                    continue
                events.append(("birth", b_rand.choice(pool)))
            print(f"Total insertion events after adding born TEs: {len(events)}")

    # cut-and-paste debt
    debt_path = args.debt_in
    if debt_path is None and os.path.exists(DEFAULT_DEBT):
        debt_path = DEFAULT_DEBT
    if debt_path is not None:
        if not os.path.exists(debt_path):
            sys.exit(f"Error: --debt_in {debt_path} does not exist.")
        debt = _cc.read_debt(debt_path)
        d_rand = _rng.py_rng(step_seed, _rng.INSERT_DEBT)
        excised = added = dropped = 0
        for fam in sorted(debt):
            cnt = debt[fam]
            pool = pools.get(fam)
            if not pool:
                dropped += cnt
                continue
            excised += cnt
            expected = cnt * args.cutpaste_reinsertion
            n = int(expected)
            if expected - n > 0 and d_rand.random() < expected - n:
                n += 1
            events += [("TE", d_rand.choice(pool)) for _ in range(n)]
            added += n
        print(f"Cut-and-paste relocation: {excised} excised element(s) -> {added} re-inserted "
              f"(reinsertion ratio {args.cutpaste_reinsertion}); dropped {dropped} (no member of "
              f"the family in the library) from {debt_path}.")
    if unplaced:
        print(f"Insertion events unplaced (no donor): {unplaced}")
    seqs = {"TE": lib, "birth": birth_lib}
    for fam in sorted({family_of(seqs[src][i][0]) for src, i in events}):
        if not _cc.has_tsd_rule(fam):
            print(f"Warning: TSD length not defined for TE class '{fam[0]}' and superfamily "
                  f"'{fam[1]}'. Using default of {_cc.DEFAULT_TSD}.")

    # 3. chromosomes
    if args.fix_in is None and args.euch_het_bias is not None and args.euch_het_buffer is not None \
            and args.euch_het_bias != 1.0:
        density = ("bias", float(args.euch_het_bias), int(args.euch_het_buffer))
        print("Computing euchromatin/heterochromatin intervals based on gene features and buffer ...")
    elif args.fix_in is not None and args.disable_genes:
        density = ("nogene", 0.0, 0)
    else:
        density = ("uniform", 1.0, 0)
    by_chrom = {name: [] for name in lengths}
    for f in feats:
        by_chrom[f.chrom].append([f.start, f.end, f.name, f.tsd, f.strand, f.eid])
    names = sorted(lengths)
    chrom_weights = []
    for c in names:
        if lengths[c] == 0:
            chrom_weights.append(0.0)
            continue
        genes = [(f[0], f[1]) for f in by_chrom[c] if tc.parse_name(f[2]).is_gene]
        wins = windows(genes, lengths[c], density[0], density[2])
        chrom_weights.append(total_weight(lengths[c], wins, density[1]))
    a_rand = _rng.py_rng(step_seed, _rng.INSERT_ASSIGN)
    a_rand.shuffle(events)
    assigned = {c: [] for c in names}
    if events and sum(chrom_weights) > 0:
        for c, ev in zip(a_rand.choices(names, weights=chrom_weights, k=len(events)), events):
            assigned[c].append(ev)
    elif events:
        print(f"Insertion events unplaced (no insertion point): {len(events)}")

    # 4. placement, FASTA in input order, log lines in chromosome name order
    out_fasta, out_bed = f"{args.output}.fasta", f"{args.output}.bed"
    tmp_fasta, tmp_bed = out_fasta + ".tmp", out_bed + ".tmp"
    tasks = []
    for name, seq in genome:
        events_c = [(*seqs[src][i], (src, i)) for src, i in assigned[name]]
        tasks.append((name, seq, sorted(by_chrom[name], key=lambda f: (f[0], f[1])), events_c,
                      step_seed, density, args.generation))
    del genome
    print(f"Processing {len(tasks)} chromosomes using up to {args.max_processes} processes...")
    print(f"Writing updated FASTA to {out_fasta}")
    results, total_nested, total_non_nested = {}, 0, 0
    with open(tmp_fasta, "wb") as fout:
        n_busy = sum(1 for t in tasks if t[3])
        if args.max_processes > 1 and n_busy > 1:
            ctx = multiprocessing.get_context("fork" if "fork" in multiprocessing.get_all_start_methods()
                                              else None)
            with ctx.Pool(processes=min(args.max_processes, n_busy)) as pool:
                done = pool.imap(_run_task, _handed_over([t for t in tasks if t[3]]))
                for i in range(len(tasks)):
                    task, tasks[i] = tasks[i], None
                    res = next(done) if task[3] else _run_task(task)
                    del task
                    results[res[0]] = _write(fout, res)
        else:
            for i in range(len(tasks)):
                task, tasks[i] = tasks[i], None
                res = _run_task(task)
                del task
                results[res[0]] = _write(fout, res)
    all_feats = []
    for name in names:
        feats_c, lines, nested, non_nested = results[name]
        for line in lines:
            print(line)
        total_nested += nested
        total_non_nested += non_nested
        all_feats += [(name, f) for f in feats_c]
    print(f"Writing updated BED to {out_bed}")
    with open(tmp_bed, "w") as fh:
        for name, f in sorted(all_feats, key=lambda x: (x[0], x[1][0], x[1][1])):
            fh.write(f"{name}\t{f[0]}\t{f[1]}\t{f[2]}\t{f[3]}\t{f[4]}\t{f[5]}\n")
    os.replace(tmp_fasta, out_fasta)
    os.replace(tmp_bed, out_bed)
    print(f"Total TE insertions performed: {total_nested + total_non_nested} "
          f"(Nested: {total_nested}, Non-nested: {total_non_nested})")
    print("Done.")
    return 0


def _handed_over(items):
    """Yield the items, dropping the list's reference to each once it is handed out."""
    for i in range(len(items)):
        item, items[i] = items[i], None
        yield item


def _write(fout, res):
    chrom, seq, feats, lines, nested, non_nested = res
    fout.write(b">" + chrom.encode("utf-8") + b"\n")
    fout.write(seq)
    fout.write(b"\n")
    return feats, lines, nested, non_nested


if __name__ == "__main__":
    raise SystemExit(main())
