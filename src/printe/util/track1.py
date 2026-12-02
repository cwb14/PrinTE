#!/usr/bin/env python3
"""
track1.py: input helper for the Track 1 tutorial (ancestor reconstruction on a
dated tree, then a burn-in genome built from it).

Subcommands:
    check        tree tips match the <tip>.fa files in a directory
    node         ancestral node id of the smallest clade holding given tips
    branch       branch length (Myr) from the ancestor of two tips to a target tip
    burnin-args  genome size, LTR fraction and -mb bin file for one node, or for a living
                 genome (the settings of its digital replica)
    ratios       TE class/superfamily weights (element-count or bp share) from LTR_peel tables

Every input file may be gzipped, whatever its name.
"""
import argparse
import gzip
import math
import os
import sys
import zlib
from collections import defaultdict
from contextlib import contextmanager

from ..grid.summary_stats import bin_counts
from ..te_classify import open_text


class Track1Error(Exception):
    """Bad input; the message is shown to the user."""


def log(msg):
    print(msg, file=sys.stderr)


@contextmanager
def _reading(path):
    """A text handle on path, plain or gzipped; a file that cannot be opened, decoded or
    decompressed raises Track1Error naming it."""
    try:
        f = open_text(path)
    except OSError as e:
        raise Track1Error(f"cannot read {path}: {e.strerror or e}") from None
    try:
        with f:
            yield f
    except UnicodeDecodeError as e:
        raise Track1Error(f"{path} is neither plain text nor gzip ({e.reason})") from None
    except (EOFError, zlib.error, gzip.BadGzipFile) as e:
        raise Track1Error(f"cannot decompress {path} ({e})") from None


# ---------------------------------------------------------------- Newick

class _Node:
    __slots__ = ("name", "length", "children", "parent")

    def __init__(self, parent=None):
        self.name = ""
        self.length = None             # None: the tree gives none
        self.children = []
        self.parent = parent


def parse_newick(text):
    """Return the root of a Newick tree; a branch without a length has length None."""
    s = "".join(text.split())
    if not s.endswith(";"):
        raise Track1Error("Newick tree must end with ';'")
    s = s[:-1]
    root = _Node()
    cur = root
    i = 0
    n = len(s)
    while i < n:
        c = s[i]
        if c == "(":
            child = _Node(cur)
            cur.children.append(child)
            cur = child
            i += 1
        elif c == ",":
            if cur.parent is None:
                raise Track1Error("Newick tree has a ',' outside parentheses")
            child = _Node(cur.parent)
            cur.parent.children.append(child)
            cur = child
            i += 1
        elif c == ")":
            if cur.parent is None:
                raise Track1Error("Newick tree has unbalanced parentheses")
            cur = cur.parent
            i += 1
        elif c == ":":
            j = i + 1
            while j < n and s[j] not in ",)":
                j += 1
            try:
                cur.length = float(s[i + 1:j])
            except ValueError:
                raise Track1Error(f"bad branch length '{s[i + 1:j]}' in Newick tree") from None
            i = j
        else:
            j = i
            while j < n and s[j] not in ",():":
                j += 1
            cur.name = s[i:j].strip("'")
            i = j
    if cur is not root:
        raise Track1Error("Newick tree has unbalanced parentheses")
    return root


def tips_of(root):
    out, stack = {}, [root]
    while stack:
        nd = stack.pop()
        if nd.children:
            stack.extend(nd.children)
        elif nd.name:
            out[nd.name] = nd
    return out


def read_tree(path):
    with _reading(path) as f:
        return parse_newick(f.read())


# ---------------------------------------------------------------- check

def cmd_check(args):
    tips = list(tips_of(read_tree(args.newick)))
    if not os.path.isdir(args.fasta_dir):
        raise Track1Error(f"FASTA directory not found: {args.fasta_dir}")
    fastas = {f[:-3] for f in os.listdir(args.fasta_dir) if f.endswith(".fa")}
    missing = sorted(t for t in tips if t not in fastas)
    stray = sorted(fastas - set(tips))
    msgs = []
    if missing:
        msgs.append("missing FASTA for tip(s): " + ", ".join(missing))
    if stray:
        msgs.append("FASTA with no tip in the tree: " + ", ".join(stray))
    if msgs:
        raise Track1Error("\n".join(msgs) +
                          "\nTree tip names must equal the FASTA file names "
                          "(tip X needs X.fa).")
    if args.verbose:
        log(f"{len(tips)} tips, all matched to FASTA files")
    return 0


# ---------------------------------------------------------------- node

def cmd_node(args):
    best = None
    seen = set()
    with _reading(args.node_map) as f:
        header = f.readline().rstrip("\n").split("\t")
        for col in ("node_id", "clade_size", "descendant_tips"):
            if col not in header:
                raise Track1Error(f"{args.node_map}: missing column '{col}'")
        ix = {c: header.index(c) for c in header}
        for n, line in enumerate(f, 2):
            if not line.strip():
                continue
            p = line.rstrip("\n").split("\t")
            if len(p) < len(header):
                raise Track1Error(f"{args.node_map}: line {n}: expected "
                                  f"{len(header)} columns, found {len(p)}")
            members = set(p[ix["descendant_tips"]].split(";"))
            seen |= members
            if set(args.tips) <= members:
                size = _num(args.node_map, n, "clade_size", p[ix["clade_size"]], int)
                if best is None or size < best[0]:
                    best = (size, p[ix["node_id"]])
    unknown = sorted(set(args.tips) - seen)
    if unknown:
        raise Track1Error("tip(s) not in node map: " + ", ".join(unknown))
    if best is None:
        raise Track1Error("no clade contains all of: " + ", ".join(args.tips))
    if args.verbose:
        log(f"smallest clade with {', '.join(args.tips)} has {best[0]} tips")
    print(best[1])
    return 0


# ---------------------------------------------------------------- branch

def _fmt(x):
    return f"{x:.9f}".rstrip("0").rstrip(".")


def cmd_branch(args):
    if len(set(args.ancestor)) < 2:
        raise Track1Error(f"--ancestor needs two different tips, whose most recent common "
                          f"ancestor is where the branch starts; got {' '.join(args.ancestor)}")
    tips = tips_of(read_tree(args.newick))
    wanted = list(args.ancestor) + [args.target]
    unknown = [t for t in wanted if t not in tips]
    if unknown:
        raise Track1Error("tip(s) not in the tree: " + ", ".join(sorted(set(unknown))))

    def ancestors(nd):
        out = []
        while nd is not None:
            out.append(nd)
            nd = nd.parent
        return out

    chains = [ancestors(tips[t]) for t in args.ancestor]
    common = set(map(id, chains[0]))
    for ch in chains[1:]:
        common &= set(map(id, ch))
    mrca = next(nd for nd in chains[0] if id(nd) in common)
    total, missing, nd = 0.0, False, tips[args.target]
    while nd is not mrca:
        if nd is None:
            raise Track1Error(f"target {args.target} is not below the ancestor of "
                              f"{' and '.join(args.ancestor)}")
        if nd.length is None:
            missing = True
        else:
            total += nd.length
        nd = nd.parent
    if missing or not total > 0:
        raise Track1Error(f"{args.newick}: the tree has no branch lengths from the ancestor of "
                          f"{' and '.join(args.ancestor)} down to {args.target} (missing or 0); "
                          f"a dated tree in millions of years is needed")
    if total > 1000:
        log(f"warning: the branch is {_fmt(total)} long, over 1000 million years; is the tree "
            f"dated in years rather than millions of years?")
    if args.verbose:
        log(f"MRCA of {', '.join(args.ancestor)} to {args.target}: {_fmt(total)} Myr")
    print(_fmt(total))
    return 0


# ---------------------------------------------------------------- burnin-args

def _num(path, line_no, col, value, kind=float):
    try:
        return kind(value)
    except ValueError:
        raise Track1Error(f"{path}: line {line_no}: column '{col}' is not a "
                          f"number: '{value}'") from None


def _read_table(path, need):
    with _reading(path) as f:
        header = f.readline().rstrip("\n").split("\t")
        for col in need:
            if col not in header:
                raise Track1Error(f"{path}: missing column '{col}'")
        ix = {c: header.index(c) for c in header}
        rows = []
        for n, line in enumerate(f, 2):
            if not line.strip():
                continue
            r = line.rstrip("\n").split("\t")
            if len(r) < len(header):
                raise Track1Error(f"{path}: line {n}: expected {len(header)} "
                                  f"columns, found {len(r)}")
            rows.append((n, r))
    return ix, rows


def _node_row(path, node):
    ix, rows = _read_table(path, ["node", "bp_est", "bp_CI_lower", "bp_CI_upper"])
    for n, r in rows:
        if r[ix["node"]] == node:
            row = {c: r[i] for c, i in ix.items()}
            for c in ("bp_est", "bp_CI_lower", "bp_CI_upper"):
                _num(path, n, c, row[c])
            return row
    raise Track1Error(f"node {node} not found in {path}")


NODE_ARGS = ("sizes", "ltr_sizes", "bins", "node")
LIVING_ARGS = ("genome", "ltr_table")


def _flags(names):
    return ", ".join("--" + n.replace("_", "-") for n in names)


def _genome_bp(path):
    """Bases in a FASTA: the lengths in its .fai when there is one, else counted while
    streaming the file (gzipped too), which is never held in memory."""
    fai = path + ".fai"
    if os.path.isfile(fai):
        total = 0
        with open(fai) as f:
            for n, line in enumerate(f, 1):
                cols = line.rstrip("\n").split("\t")
                if len(cols) < 2:
                    raise Track1Error(f"{fai}: line {n}: expected at least 2 columns")
                total += _num(fai, n, "length", cols[1], int)
        return total
    total = 0
    with _reading(path) as f:
        for line in f:
            if not line.startswith(">"):
                total += len(line.strip())
    return total


def _living_ltr_table(path, pdist_col):
    """(rows, summed seq_len, p-distances, rows without a usable p-distance) of an LTR_peel
    table."""
    with _reading(path) as f:
        first = _ltr_header(path, f)
        if pdist_col not in first:
            raise Track1Error(f"{path}: no '{pdist_col}' column (the LTR-LTR p-distance); "
                              "name its column with --pdist-col")
        i_len, i_p = first.index("seq_len"), first.index(pdist_col)
        rows, bp, ages, undated = 0, 0, [], 0
        for n, line in enumerate(f, 2):
            if not line.strip() or line.startswith("#"):
                continue
            p = line.rstrip("\n").split("\t")
            try:
                bp += int(p[i_len])
            except (ValueError, IndexError):
                raise Track1Error(f"{path}: line {n}: bad seq_len") from None
            rows += 1
            try:
                age = float(p[i_p])
            except (ValueError, IndexError):
                age = math.nan
            if math.isfinite(age) and age >= 0:
                ages.append(age)
            else:
                undated += 1
    return rows, bp, ages, undated


def _burnin_args_living(args):
    if args.n_bins < 2:
        raise Track1Error("--n-bins must be at least 2")
    if not args.bin_max > 0:
        raise Track1Error("--bin-max must be above 0")
    genome_bp = _genome_bp(args.genome)
    if genome_bp <= 0:
        raise Track1Error(f"{args.genome}: no bases")
    rows, ltr_bp, ages, undated = _living_ltr_table(args.ltr_table, args.pdist_col)
    if ltr_bp >= genome_bp:
        raise Track1Error(f"{args.ltr_table} holds {ltr_bp} bp of LTR-RTs, as much as or more "
                          f"than the {genome_bp} bp of {args.genome}; are they the same genome?")
    bins = bin_counts(ages, args.n_bins, args.bin_max)
    dated = sum(c for _, _, c in bins)
    if dated == 0:
        raise Track1Error(f"{args.ltr_table}: no LTR-RT with a {args.pdist_col} of at most "
                          f"--bin-max {args.bin_max}, so there are no ages to bin")
    if undated:
        log(f"note: {undated} LTR-RT(s) without a numeric {args.pdist_col} count toward ITP "
            "but not the age bins")
    over = len(ages) - dated
    if over:
        log(f"note: {over} LTR-RT(s) with a {args.pdist_col} above --bin-max {args.bin_max} "
            "are left out of the age bins")
    try:
        out = open(args.out_bins, "w")
    except OSError as e:
        raise Track1Error(f"cannot write {args.out_bins}: {e.strerror}") from None
    with out:
        for s, e, c in bins:
            out.write(f"{s:.7g}\t{e:.7g}\t{c / dated!r}\n")
    if args.verbose:
        log(f"{args.genome}: {genome_bp} bp; {rows} LTR-RTs, {ltr_bp} bp; {dated} dated in "
            f"{args.n_bins} bins; wrote {args.out_bins}")
    print(f"SIZE={genome_bp / 1e6:.2f}Mb")
    print(f"ITP={100 * ltr_bp / genome_bp:.3f}")
    return 0


def cmd_burnin_args(args):
    node_given = [a for a in NODE_ARGS if getattr(args, a) is not None]
    living_given = [a for a in LIVING_ARGS if getattr(args, a) is not None]
    if living_given:
        if node_given:
            raise Track1Error(f"give an ancestral node ({_flags(NODE_ARGS)}) or a living "
                              f"genome ({_flags(LIVING_ARGS)}), not both")
        missing = [a for a in LIVING_ARGS if a not in living_given]
        if missing:
            raise Track1Error(f"a living genome needs {_flags(missing)} as well")
        return _burnin_args_living(args)
    missing = [a for a in NODE_ARGS if a not in node_given]
    if missing:
        raise Track1Error(f"give an ancestral node ({_flags(NODE_ARGS)}) or a living genome "
                          f"({_flags(LIVING_ARGS)}); missing {_flags(missing)}")
    node = str(args.node)
    gs = _node_row(args.sizes, node)
    ltr = _node_row(args.ltr_sizes, node)
    genome_bp = float(gs["bp_est"])
    if genome_bp <= 0:
        raise Track1Error(f"node {node}: genome size estimate is not positive")
    ltr_bp = float(ltr["bp_est"])
    if ltr_bp >= genome_bp:
        raise Track1Error(f"node {node}: the intact LTR-RT size ({ltr_bp:.0f} bp, --ltr-sizes "
                          f"{args.ltr_sizes}) is not smaller than the genome size "
                          f"({genome_bp:.0f} bp, --sizes {args.sizes}), which would make "
                          f"ITP {100 * ltr_bp / genome_bp:.1f}%; are --sizes and --ltr-sizes "
                          f"swapped?")
    ix, rows = _read_table(args.bins, ["stat_type", "node", "bin_start", "bin_end", "est"])
    bins = [(r[ix["bin_start"]], r[ix["bin_end"]],
             round(_num(args.bins, n, "est", r[ix["est"]])))
            for n, r in rows
            if r[ix["stat_type"]] == "bin_count" and r[ix["node"]] == node]
    if not bins:
        raise Track1Error(f"no bin_count rows for node {node} in {args.bins}")
    total = sum(b[2] for b in bins)
    if total <= 0:
        raise Track1Error(f"node {node}: bin counts sum to zero")
    try:
        out = open(args.out_bins, "w")
    except OSError as e:
        raise Track1Error(f"cannot write {args.out_bins}: {e.strerror}") from None
    with out:
        for s, e, c in bins:
            out.write(f"{s}\t{e}\t{c / total!r}\n")
    if args.verbose:
        log(f"node {node}: {len(bins)} bins, {total} total count, wrote {args.out_bins}")
    print(f"SIZE={genome_bp / 1e6:.2f}Mb")
    print(f"ITP={100 * ltr_bp / genome_bp:.3f}")
    print(f"SIZE_CI_BP={round(float(gs['bp_CI_lower']))}-{round(float(gs['bp_CI_upper']))}")
    return 0


# ---------------------------------------------------------------- ratios

def _ltr_header(path, f):
    """The columns of an LTR_peel table's '#seq_id ... seq_len' header line."""
    first = f.readline().rstrip("\n").split("\t")
    if not (first and first[0].startswith("#") and
            first[0].lstrip("#").strip() == "seq_id" and "seq_len" in first):
        raise Track1Error(
            f"{path}: no '#seq_id ... seq_len' header line. Expected an "
            "LTR_peel *_depth0_clean_ltr.tsv table; refusing to guess columns.")
    return first


def _read_ltr_table(path, shares, weights="count"):
    with _reading(path) as f:
        first = _ltr_header(path, f)
        i_len = first.index("seq_len")
        for n, line in enumerate(f, 2):
            if not line.strip() or line.startswith("#"):
                continue
            p = line.rstrip("\n").split("\t")
            try:
                length = int(p[i_len])
            except (ValueError, IndexError):
                raise Track1Error(f"{path}: line {n}: bad seq_len") from None
            if "#" not in p[0]:
                raise Track1Error(f"{path}: line {n}: seq_id has no '#CLASS/SUPERFAMILY'")
            levels = p[0].rsplit("#", 1)[1].split("/")
            if len(levels) < 2 or not levels[0] or not levels[1]:
                raise Track1Error(f"{path}: line {n}: seq_id lacks class/superfamily "
                                  f"after '#': {p[0]}")
            shares[(levels[0], levels[1])] += length if weights == "bp" else 1


def cmd_ratios(args):
    if args.filler.count("/") != 1 or not all(args.filler.split("/")):
        raise Track1Error("--filler must look like CLASS/SUPERFAMILY, e.g. MITE/DTA")
    filler = tuple(args.filler.split("/"))
    shares = defaultdict(int)
    for t in args.ltr_tables:
        _read_ltr_table(t, shares, args.weights)
    total = sum(shares.values())
    if total <= 0:
        raise Track1Error("no LTR elements found in the given tables")
    if filler in shares:
        raise Track1Error(f"filler {args.filler} also occurs in the LTR tables; "
                          "pick a filler that is not an LTR class")
    # largest-remainder rounding: integer micro-units that sum to exactly 1e6
    keys = sorted(shares)
    units = {k: shares[k] * 1000000 // total for k in keys}
    short = 1000000 - sum(units.values())
    by_rem = sorted(keys, key=lambda k: -(shares[k] * 1000000 % total))
    for k in by_rem[:short]:
        units[k] += 1
    try:
        out = open(args.output, "w")
    except OSError as e:
        raise Track1Error(f"cannot write {args.output}: {e.strerror}") from None
    with out:
        out.write("# TE_class\tTE_superfamily\tintact_frequency\tfragmented_frequency\n")
        for (c, s) in keys:
            out.write(f"{c}\t{s}\t{units[(c, s)] // 1000000}."
                      f"{units[(c, s)] % 1000000:06d}\t0\n")
        out.write(f"{filler[0]}\t{filler[1]}\t0\t1\n")
    if args.verbose:
        unit = "bp" if args.weights == "bp" else "elements"
        log(f"{len(shares)} class/superfamily pairs, {total} {unit}, wrote {args.output}")
    return 0


# ---------------------------------------------------------------- CLI

def build_parser():
    ap = argparse.ArgumentParser(
        prog="printe-track1",
        description="Input helper for the Track 1 tutorial. Results go to stdout, "
                    "messages to stderr; errors exit with status 1.")
    sub = ap.add_subparsers(dest="cmd", required=True, metavar="{check,node,branch,burnin-args,ratios}")

    def add(name, help_, func):
        p = sub.add_parser(name, help=help_, description=help_)
        p.add_argument("-v", "--verbose", action="store_true",
                       help="print progress and sanity checks to stderr")
        p.set_defaults(func=func)
        return p

    p = add("check", "Check that every tree tip has <tip>.fa and no .fa lacks a tip.", cmd_check)
    p.add_argument("--newick", required=True, help="dated Newick tree")
    p.add_argument("--fasta-dir", required=True, help="directory holding <tip>.fa files")

    p = add("node", "Print the node id of the smallest clade containing all given tips.", cmd_node)
    p.add_argument("--node-map", required=True,
                   help="node_map.tsv (node_id, clade_size, clade_signature, descendant_tips)")
    p.add_argument("--tips", required=True, nargs="+", help="tip names that must be in the clade")

    p = add("branch", "Print summed branch length (Myr) from the ancestor of two tips down to a target tip.", cmd_branch)
    p.add_argument("--newick", required=True, help="dated Newick tree (branch lengths in Myr)")
    p.add_argument("--ancestor", required=True, nargs="+", metavar="TIP",
                   help="tips whose most recent common ancestor is the start")
    p.add_argument("--target", required=True, help="tip to measure down to")

    p = add("burnin-args", "Write the -mb age-bin file and print SIZE and ITP as shell lines, for "
            "an ancestral node (also SIZE_CI_BP) or for a living genome, whose burn-in is then "
            "its digital replica.", cmd_burnin_args)
    g = p.add_argument_group("an ancestral node (Ancestor -> present)")
    g.add_argument("--sizes", help="*.ancestral_genome_sizes.tsv for whole-genome size")
    g.add_argument("--ltr-sizes", help="*.ancestral_genome_sizes.tsv for LTR-RT size")
    g.add_argument("--bins", help="ancestral_summary_bins.tsv (bin_count rows are used)")
    g.add_argument("--node", help="ancestral node id")
    g = p.add_argument_group("a living genome (a digital replica, Present -> future)")
    g.add_argument("--genome", help="the genome's FASTA, for its size (its .fai when there is "
                                    "one; gzipped is read too)")
    g.add_argument("--ltr-table", help="the genome's LTR_peel *_depth0_clean_ltr.tsv (header "
                                       "required): ITP from seq_len, the age bins from the "
                                       "p-distances")
    g.add_argument("--pdist-col", default="p_dist",
                   help="column of the LTR-LTR p-distance (default: p_dist)")
    g.add_argument("--n-bins", type=int, default=50,
                   help="age bins, the first for p-distance 0 (default: 50, as for an ancestor)")
    g.add_argument("--bin-max", type=float, default=0.15,
                   help="largest p-distance binned; older LTR-RTs are left out of the bins "
                        "(default: 0.15, as for an ancestor)")
    p.add_argument("--out-bins", required=True,
                   help="output -mb file: bin_start, bin_end, frequency")

    p = add("ratios", "Write a TE ratios file from LTR superfamily shares (element counts by default), plus a fragmented-only filler row. Pair it with a library holding every superfamily it names.", cmd_ratios)
    p.add_argument("--ltr-tables", required=True, nargs="+",
                   help="LTR_peel *_depth0_clean_ltr.tsv tables (header required), pooled")
    p.add_argument("--filler", required=True, help="filler superfamily as CLASS/SUPERFAMILY, e.g. MITE/DTA")
    p.add_argument("--weights", choices=("count", "bp"), default="count",
                   help="what a superfamily's weight is: 'count' = its share of elements (table "
                        "rows), 'bp' = its share of summed seq_len. Default count, because PrinTE "
                        "draws one superfamily per insertion, so weights are per-insertion "
                        "probabilities (bp shares over-weight long superfamilies)")
    p.add_argument("-o", "--output", required=True, help="output ratios file")
    return ap


def main(argv=None):
    args = build_parser().parse_args(argv)
    try:
        return args.func(args)
    except Track1Error as e:
        print(f"printe-track1 {args.cmd}: error: {e}", file=sys.stderr)
        return 1
    except (OSError, ValueError, IndexError) as e:
        print(f"printe-track1 {args.cmd}: error: unexpected problem with the "
              f"input ({type(e).__name__}: {e})", file=sys.stderr)
        return 1


if __name__ == "__main__":
    sys.exit(main())
