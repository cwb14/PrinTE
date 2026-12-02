"""Classification of PrinTE BED features: genes, intact TEs, solo LTRs and fragments.

Every PrinTE module that asks "is this TE intact?" uses this module.

BED (0-based, half-open): chrom, start, end, name, TSD, strand, eid, then any extra columns.
The element ID (eid) ``e<G>.<K>`` is shared by every piece of one element (a TE or a gene)
and is unique on its chromosome: G is the generation at the end of the step that inserted
the element (0 for features present before the first step) and K its insertion order on the
chromosome in that step (for G = 0, its coordinate order).

Categories, from the eids and the marks in the names (exact):
  GENE / GENE_DISRUPTED   a gene (no '#' in the name's base) in one row / in several rows
  FRAGMENT                a TE whose base carries _FRAG, or whose eid has several rows
  SOLO                    otherwise, a base ending in _SOLO
  INTACT                  otherwise
The pieces of an element are the rows of its chromosome that share its eid; they agree on
gene-ness, family, name base (but for a _FRAG mark), TSD and strand (read_bed checks). The
CUT_BY and NESTED_IN tags in the names keep a readable history and link nothing.

A legacy BED (six columns, or a seventh column that is not an eid, such as the bare new_TE
flag of earlier versions) is converted once, in memory by ChromParse, classify() and
survey(), or on disk by the assign-ids command: eids get G = 0 and K = the coordinate order
of each element's first piece, where
  * the pieces of a gene share its name and strand (gene names are unique);
  * TE pieces are linked through the names the inserter writes (below);
  * two pieces of one kind (below) with no row between them that share a cut, have a TSD
    other than NA, and lie as far apart as deleting their cutter left them in PrinTE before
    1.0.4 (1.0.3 and the 1.0.4 development code) are one element: that exciser deleted the
    cutter without joining them and, removing [start, end - 1), left its last base and its
    TSD copy (1 bp plus a TSD length of the cutter's family). A same-family TE inserted right
    after another copy's TSD copy repeats its TSD but lies only the TSD length away. A cutter
    split once and deleted with its pieces leaves a longer scar; those pieces are not linked;
  * a TE row that is not nested in anything, carries a CUT_BY token and has no linked piece
    is a piece whose other pieces cannot be found; it gets _FRAG, as it can never be whole
    again, so the converted BED reads as the legacy one did. So does a piece left without
    its possible partner in a kind whose links were not certain (below).
The linking can be wrong where names are ambiguous (see below); it applies to that one
conversion only.

Name grammar, as the inserter writes it (nest_inserter):
  * a TE inserted into feature F at a point strictly inside F splits F into two pieces,
    both named ``F.name + ";CUT_BY:" + <header>``, and the new TE is named
    ``<header> + ";NESTED_IN:" + F.name``. So a name is a base followed by ';' tokens:
    ``base;NESTED_IN:h1;NESTED_IN:h2...;CUT_BY:c1;CUT_BY:c2...``: the NESTED_IN run is the
    host chain, and the CUT_BY run holds the host's cuts at insertion time followed by
    the feature's own cuts. Nothing in the name says where one ends and the other begins.
  * the base carries ``_FRAG`` before '#' for a fragment that can never become whole
    again, and ``_SOLO`` at its end for a solo LTR; ``~LTRlen:N`` gives the LTR length.
  * a gene's base has no '#'.
  * names imported by util/gff_to_bed can carry their own CUT_BY tokens before a
    NESTED_IN token; such CUT_BY tokens are always the feature's own cuts.

Linking legacy TE pieces. Two TE rows are consecutive pieces of one TE when they lie on the
same chromosome, have the same TSD and strand, the same identity (base without _FRAG/_SOLO,
and the NESTED_IN tokens as written), the same _FRAG and _SOLO marks (the simulator marks
all pieces of a TE together), both carry a CUT_BY token with value v, and a cutter lies
between them: a feature named ``v;NESTED_IN:<their base>;<their NESTED_IN chain>...`` that is
not inside another pair of pieces of their kind found between them. Structures nest as
properly nested intervals. A TSD of 'NA' never links two features by itself; the cutter
does. One insertion made one gap, so a cutter element (its rows linked as pieces of one TE)
serves one link.

Among all ways to link pieces of one kind (identity, TSD, strand and marks), the parser
takes one with the most links. When several parses link equally many pieces (the BED alone
cannot always tell them apart), it takes the one whose linked pieces lie closest together
(smallest total distance in rows), and among those the one a left-to-right scan reaches
first when it prefers closing a pair to opening one and nearer open pieces to farther ones.
Kinds are parsed apart, so two of their links can need one cutter element; each link may
use any cutter of its value between its pieces, and when no assignment gives every link its
own cutter element, the longer of two links that need one goes (a gap holds only what was
inserted into it later, so a link between pieces of two TEs spans more) and its kind is
parsed again without it, starting with the conflict that rests on the fewest other links.
Links still in a conflict after 256 rounds all go; their pieces become _FRAG when left alone.
A cutter whose own host is gone can still sit between two same-named pieces that are not
siblings; the BED then reads as if they were (the parse with more links wins).

The search of a kind is exact unless it reaches a limit: six pieces of the kind open inside
one another, or 128 partial parses kept per step. A kind whose search reaches one is not
parsed further; as a false link would later join pieces of two TEs into one row while a
missed link only leaves a piece as a fragment, it links pieces only where the local nesting
structure determines the partner: two pieces consecutive among the kind's pieces in row
order, whose names share their leading tokens up to a CUT_BY token (the last cut both went
through), with a cutter of that cut between them; along a chain of such links, the
shallowest cut of every stretch must be unique, as successive cuts of one TE make it (where
two links share it, both go). This assumes that the pieces of one TE are consecutive among
the pieces of their kind. A TE of the same kind inserted at a boundary inside another's gap,
then cut, breaks that and can still give a false link; it can only happen in a kind whose
search reached a limit. The kind's other pieces are left unlinked; those the names show to
be pieces become _FRAG: a row not nested in anything that records a cut, or a row with a
possible partner (consecutive, sharing its last cut, a cutter of it between them) left
unlinked. A nested row without one keeps its name, as it may be whole: its trailing CUT_BY
tokens can be its host's cuts. A warning per chromosome names these kinds and counts the
rows marked _FRAG.

CLI:
  python -m printe.te_classify survey --bed X.bed               intact and TE counts
  python -m printe.te_classify assign-ids --bed X.bed --out Y.bed  a generation-0 BED
  python -m printe.te_classify check --bed X.bed --fasta X.fa [--ratios R.tsv]
                                                               a starting BED against its FASTA
"""
import argparse
import bisect
import enum
import gzip
import io
import os
import re
import sys
import tempfile
import zlib
from collections import Counter, defaultdict
from dataclasses import dataclass, field

_FAMILY_RE = re.compile(r"#([^/]+)/([^/~;]+)")
_LTRLEN_RE = re.compile(r"~LTRlen:(\d+)")
CUT = "CUT_BY:"
NEST = "NESTED_IN:"
EID_RE = re.compile(r"^e(0|[1-9][0-9]*)\.(0|[1-9][0-9]*)$")


class BedFormatError(ValueError):
    """A BED row that PrinTE cannot read; the message names file and line."""


class InputError(ValueError):
    """An input file PrinTE cannot run from; the message names the file (and line)."""


def open_text(path):
    """A text handle on a plain or gzipped file, told apart by its first two bytes rather than
    its name, so a gzipped file named without .gz reads too (and a plain pipe still does).
    Raises OSError as open() does."""
    raw = open(path, "rb")
    try:
        gz = raw.peek(2)[:2] == b"\x1f\x8b"
    except BaseException:
        raw.close()
        raise
    if gz:
        # Decompress from the handle already open (peek consumed nothing), since a pipe or
        # process substitution cannot be reopened. Setting myfileobj makes the GzipFile close
        # that handle with itself, as it does for a file it opened by name.
        gzf = gzip.GzipFile(fileobj=raw)
        gzf.myfileobj = raw
        return io.TextIOWrapper(gzf)
    return io.TextIOWrapper(raw)


def length_scale(path, q=95.0):
    """The q-th percentile (linear, as numpy's default) of the sequence lengths in a FASTA,
    plain or gzipped: the length scale of the deletion length bias (-k), taken from the run's
    TE library so that it is the same in every step and does not depend on how many short
    fragments the genome holds. Raises InputError for a file without sequences."""
    lengths, n = [], None
    with open_text(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if n:
                    lengths.append(n)
                n = 0
            elif n is not None:
                n += len(line.strip())
    if n:
        lengths.append(n)
    if not lengths:
        raise InputError(f"{path}: no sequences, so it gives no length scale for -k")
    lengths.sort()
    pos = (len(lengths) - 1) * q / 100
    lo = int(pos)
    hi = min(lo + 1, len(lengths) - 1)
    return lengths[lo] + (lengths[hi] - lengths[lo]) * (pos - lo)


def is_eid(token: str) -> bool:
    """Is token an element ID, e<G>.<K> (non-negative integers without leading zeros)?"""
    return EID_RE.match(token) is not None


class Category(enum.Enum):
    GENE = "gene"
    GENE_DISRUPTED = "gene_disrupted"
    INTACT = "intact"
    SOLO = "solo"
    FRAGMENT = "fragment"


def stem(base: str) -> str:
    """A base without the _SOLO and _FRAG marks the simulator adds over time."""
    if base.endswith("_SOLO"):
        base = base[:-5]
    head, sep, rest = base.partition("#")
    if head.endswith("_FRAG"):
        head = head[:-5]
    return head + sep + rest


def mark_frag(name: str) -> str:
    """The name with _FRAG put before the '#' of its base (once)."""
    base, sep, tail = name.partition(";")
    head, hsep, rest = base.partition("#")
    if not head.endswith("_FRAG"):
        head += "_FRAG"
    return head + hsep + rest + sep + tail


@dataclass(frozen=True)
class Name:
    """A parsed feature name."""
    raw: str
    base: str
    tokens: tuple            # the ';' tokens after the base
    is_gene: bool
    is_frag: bool
    is_solo: bool
    family: tuple            # (class, superfamily), or None for genes / unclassified names
    ltr_len: int             # None when the name has no ~LTRlen
    nested_in: tuple         # values of the NESTED_IN tokens, in order
    cut_by: tuple            # values of the CUT_BY tokens, in order
    nested: bool             # the name starts with a NESTED_IN chain (inserter grammar)
    ident: tuple             # (base stem, NESTED_IN chain stems): shared by the pieces of one TE
    hostkey: tuple           # ident of the host this feature was inserted into, or None
    cap: tuple               # CUT_BY values that can separate this feature from a sibling


def parse_name(raw: str) -> Name:
    base, *tokens = raw.split(";")
    is_gene = "#" not in base
    fam = _FAMILY_RE.search(base)
    ltr = _LTRLEN_RE.search(base)
    nested_in = tuple(t[len(NEST):] for t in tokens if t.startswith(NEST))
    cut_by = tuple(t[len(CUT):] for t in tokens if t.startswith(CUT))
    chain = []
    for t in tokens:
        if not t.startswith(NEST):
            break
        chain.append(stem(t[len(NEST):]))
    nested = bool(chain)
    if nested:
        # own cuts can only be the CUT_BY run after the last NESTED_IN token
        last_nest = max(i for i, t in enumerate(tokens) if t.startswith(NEST))
        cap = tuple(stem(t[len(CUT):]) for t in tokens[last_nest + 1:] if t.startswith(CUT))
        hostkey = (chain[0], tuple(chain[1:]))
    else:
        cap = tuple(stem(v) for v in cut_by)
        hostkey = None
    return Name(
        raw=raw, base=base, tokens=tuple(tokens), is_gene=is_gene,
        is_frag=base.partition("#")[0].endswith("_FRAG"), is_solo=base.endswith("_SOLO"),
        family=(fam.group(1), fam.group(2)) if fam else None,
        ltr_len=int(ltr.group(1)) if ltr else None,
        nested_in=nested_in, cut_by=cut_by, nested=nested,
        ident=(stem(base), tuple(chain)), hostkey=hostkey, cap=cap,
    )


@dataclass
class Feature:
    chrom: str
    start: int
    end: int
    name: str
    tsd: str
    strand: str
    extra: tuple = ()        # columns after the eid (legacy BEDs: after the strand)
    lineno: int = 0
    category: Category = None
    eid: str = None          # element ID; None until a legacy BED is converted
    _parsed: Name = field(default=None, repr=False, compare=False)

    @property
    def parsed(self) -> Name:
        if self._parsed is None or self._parsed.raw != self.name:
            self._parsed = parse_name(self.name)
        return self._parsed

    @property
    def length(self) -> int:
        return self.end - self.start

    def bed6(self) -> str:
        return f"{self.chrom}\t{self.start}\t{self.end}\t{self.name}\t{self.tsd}\t{self.strand}"

    def bed7(self) -> str:
        """The row as PrinTE writes it: six columns and the eid."""
        if self.eid is None:
            raise ValueError(f"{self.chrom}:{self.start}-{self.end} {self.name} has no element ID "
                             f"(classify() assigns one to a legacy BED)")
        return f"{self.bed6()}\t{self.eid}"


def _unfrag(base):
    """A base without its _FRAG mark."""
    head, sep, rest = base.partition("#")
    return (head[:-5] if head.endswith("_FRAG") else head) + sep + rest


def disagreement(f, g):
    """How two rows that share an eid disagree (None when they are consistent): gene-ness,
    family, name base (ignoring _FRAG), TSD and strand must match."""
    nf, ng = f.parsed, g.parsed
    for what, a, b in (("gene or TE", "gene" if nf.is_gene else "TE", "gene" if ng.is_gene else "TE"),
                       ("family", nf.family, ng.family),
                       ("name", _unfrag(nf.base), _unfrag(ng.base)),
                       ("TSD", f.tsd, g.tsd), ("strand", f.strand, g.strand)):
        if a != b:
            return f"{what} (line {f.lineno}: {a}, line {g.lineno}: {b})"
    return None


def _eid_conflicts(rows):
    """(row, first row with its eid, how they disagree) for rows that share an eid on their
    chromosome with an earlier row they disagree with."""
    first, out = {}, []
    for g in rows:
        f = first.setdefault((g.chrom, g.eid), g)
        if f is not g:
            what = disagreement(f, g)
            if what:
                out.append((g, f, what))
    return out


def read_bed(path, strict=True):
    """Read a PrinTE BED (plain or gzipped). Skips blank lines and lines starting with '#'.
    Column 7 is the eid when it is one (Feature.eid; Feature.extra holds the columns after
    it); otherwise the BED is legacy (eid None; extra holds the columns after the strand),
    and a column 7 that is neither an eid nor new_TE draws one warning. Rows that share an
    eid on a chromosome must agree on gene-ness, family, name base (ignoring _FRAG), TSD and
    strand.
    strict: a malformed row, a row whose eid presence differs from the first row's, or rows
    that share an eid but disagree raise BedFormatError naming file and line(s). Otherwise
    malformed rows are skipped, the rows of the kind (with or without eids) that fewer rows
    have are skipped, and disagreeing rows are kept, each with one warning."""
    out, bad = [], 0
    first = None                   # (has eid, line number) of the first row
    odd = None                     # first line whose column 7 is neither an eid nor new_TE
    with open_text(path) as fh:
        for lineno, line in enumerate(fh, 1):
            line = line.rstrip("\n").rstrip("\r")
            if not line.strip() or line.startswith("#"):
                continue
            cols = line.split("\t")
            problem = None
            eid = cols[6] if len(cols) > 6 and is_eid(cols[6]) else None
            if len(cols) < 6:
                problem = f"expected 6 tab-separated columns, found {len(cols)}"
            else:
                try:
                    start, end = int(cols[1]), int(cols[2])
                except ValueError:
                    problem = "start and end must be integers"
                else:
                    if not 0 <= start < end:
                        problem = f"need 0 <= start < end, got {start}-{end}"
                    elif cols[5] not in ("+", "-"):
                        problem = f"strand must be + or -, got {cols[5]!r}"
                    elif not cols[3]:
                        problem = "empty name"
                    elif strict and first is not None and (eid is not None) != first[0]:
                        problem = (f"{'an' if eid else 'no'} element ID in column 7, unlike line "
                                   f"{first[1]}; every row needs one (e<G>.<K>) or none does")
            if problem:
                if strict:
                    raise BedFormatError(f"{path}:{lineno}: {problem}: {line[:120]}")
                bad += 1
                continue
            if first is None:
                first = (eid is not None, lineno)
            if eid is None and len(cols) > 6 and cols[6] != "new_TE" and odd is None:
                odd = lineno
            out.append(Feature(cols[0], start, end, cols[3], cols[4], cols[5],
                               tuple(cols[7:] if eid else cols[6:]), lineno, eid=eid))
    if bad:
        print(f"warning: {path}: skipped {bad} malformed BED row(s)", file=sys.stderr)
    n_eid = sum(f.eid is not None for f in out)
    if 0 < n_eid < len(out):
        keep = n_eid > len(out) - n_eid or (2 * n_eid == len(out) and first[0])
        print(f"warning: {path}: {n_eid} rows with element IDs and {len(out) - n_eid} without; "
              f"kept only the rows {'with' if keep else 'without'}", file=sys.stderr)
        out = [f for f in out if (f.eid is not None) == keep]
    if odd is not None and out and out[0].eid is None:
        print(f"warning: {path}:{odd}: column 7 is neither an element ID (e<G>.<K>) nor new_TE; "
              f"the BED is read without element IDs", file=sys.stderr)
    conflicts = _eid_conflicts(out) if out and out[0].eid is not None else []
    if conflicts:
        g, f, what = conflicts[0]
        msg = (f"{path}:{g.lineno}: rows sharing element ID {g.eid} on {g.chrom} differ in {what}")
        if strict:
            raise BedFormatError(msg)
        print(f"warning: {msg}" + (f"; {len(conflicts) - 1} more such row(s)" if len(conflicts) > 1 else ""),
              file=sys.stderr)
    return out


# --------------------------------------------------------------------------------------
# Pieces of one element: from the eids, or (legacy BEDs) linked through the names
# --------------------------------------------------------------------------------------

_BEAM = 128               # partial parses kept per step of the search
_CLOSE_DEPTH = 4          # open pieces tried as partners, nearest first
_MAX_OPEN = 6             # open pieces of one type nested in one another
_RESOLVE_ROUNDS = 256     # link conflicts settled per chromosome
_AUGMENT_DEPTH = 64       # links moved to another cutter element to free one


def _remove_one(values, v):
    i = values.index(v)
    return values[:i] + values[i + 1:]


def _match_type(events, caps, rank, limits=None, forbidden=frozenset(), stop_at_limit=False):
    """Link pieces of one type (same identity, TSD and strand).

    events: coordinate-ordered ('p', idx) for pieces and, between two pieces, ('g', ((v, idx),
    ...)) for the first cutter of each value v in that gap whose host identity is this
    type's identity (in row order). caps: idx -> sorted tuple of CUT_BY values.
    limits: optional Counter; counts pieces not opened at the nesting limit ('nesting') and
    partial parses dropped at the beam limit ('beam'), both only in partial parses that
    lead in links at that point. Apart from these two limits the search is exact for the
    number of links (it drops only partial parses that cannot gain on the best one).
    stop_at_limit: return None as soon as a limit is reached in a leading partial parse (the
    parse could no longer be exact). rank: idx -> row number on the chromosome. Returns links
    (left, right, v, cutter): a
    pair of pieces with a cutter of value v at the top level between them. Maximizes the
    number of links, then minimizes the total row distance between linked pieces; further
    ties go to the parse a left-to-right scan reaches first when it prefers closing a pair
    over opening one and nearer open pieces over farther ones.
    """
    cut_pos = defaultdict(list)     # v -> event positions of gaps holding a cutter of value v
    last_piece = {}                 # v -> last event position of a piece carrying v
    for e, ev in enumerate(events):
        if ev[0] == "g":
            for v, _c in ev[1]:
                cut_pos[v].append(e)
        else:
            for v in caps[ev[1]]:
                last_piece[v] = e

    def can_close_later(avail, e):
        for v in set(avail):
            cp = cut_pos.get(v)
            if cp and v in last_piece:
                k = bisect.bisect_right(cp, e)
                if k < len(cp) and cp[k] < last_piece[v]:
                    return True
        return False

    # A state is a stack of open pieces. Its key holds, per open piece, the values still
    # free for a right gap and the cutter values seen at its top level: states with equal
    # keys have the same future, so only the first one reached is kept. Its info holds,
    # per open piece, the piece and the cutters seen ((v, idx), ...).
    # score = (links, -total distance in rows between linked pieces)
    states = {(): ((0, 0), None, ())}
    best = 0
    for e, ev in enumerate(events):
        nxt = {}
        if ev[0] == "g":
            for key, (score, node, info) in states.items():
                if key:
                    avail, seenv = key[-1]
                    add = tuple((v, c) for v, c in ev[1] if v in avail and v not in seenv)
                    if add:
                        key = key[:-1] + ((avail, seenv + tuple(v for v, _c in add)),)
                        p, seen = info[-1]
                        info = info[:-1] + ((p, seen + add),)
                old = nxt.get(key)
                if old is None or score > old[0]:
                    nxt[key] = (score, node, info)
        else:
            pidx = ev[1]
            pos = rank[pidx]
            cap = caps[pidx]
            capset = set(cap)
            push_ok = can_close_later(cap, e)
            for key, (score, node, info) in states.items():
                opts = []
                tried = 0
                for d in range(len(key) - 1, -1, -1):
                    common = sorted(capset.intersection(key[d][1]))
                    for v in common:
                        p, seen = info[d]
                        if (p, pidx) in forbidden:
                            continue
                        cidx = next(c for w, c in seen if w == v)
                        link_node = ((p, pidx, v, cidx), node)
                        linked = (score[0] + 1, score[1] - (pos - rank[p]))
                        rest = _remove_one(cap, v)
                        if rest and can_close_later(rest, e):
                            if d < _MAX_OPEN:
                                opts.append((key[:d] + ((rest, ()),), linked, link_node,
                                             info[:d] + ((pidx, ()),)))
                            elif limits is not None and linked[0] >= best:
                                limits["nesting"] += 1
                        opts.append((key[:d], linked, link_node, info[:d]))
                    if common:
                        tried += 1
                        if tried >= _CLOSE_DEPTH:
                            break
                if push_ok:
                    if len(key) < _MAX_OPEN:
                        opts.append((key + ((cap, ()),), score, node, info + ((pidx, ()),)))
                    elif limits is not None and score[0] >= best:
                        limits["nesting"] += 1
                opts.append((key, score, node, info))
                for k2, s2, n2, i2 in opts:
                    old = nxt.get(k2)
                    if old is None or s2 > old[0]:
                        nxt[k2] = (s2, n2, i2)
        best = max(v[0][0] for v in nxt.values())
        states = {k: v for k, v in nxt.items() if v[0][0] + len(k) >= best}
        if len(states) > _BEAM:
            ranked = sorted(states.items(), key=lambda kv: (-kv[1][0][0], -kv[1][0][1]))
            if limits is not None:
                limits["beam"] += sum(1 for _k, v in ranked[_BEAM:] if v[0][0] >= best)
            states = dict(ranked[:_BEAM])
        if stop_at_limit and (limits["nesting"] or limits["beam"]):
            return None
    best = max(v[0] for v in states.values())
    node = next(v[1] for v in states.values() if v[0] == best)
    links = []
    while node is not None:
        links.append(node[0])
        node = node[1]
    links.reverse()
    return links


def _shared_cut(na, nb):
    """(cut value, depth) of the last token two names share from the start when it is a CUT_BY
    token both can have as their own cut (their last cut in common); else None. depth is the
    token's position, so the deeper of two such cuts happened later."""
    ta, tb = na.tokens, nb.tokens
    m = 0
    while m < min(len(ta), len(tb)) and ta[m] == tb[m]:
        m += 1
    if not m or not ta[m - 1].startswith(CUT):
        return None
    v = stem(ta[m - 1][len(CUT):])
    return (v, m - 1) if v in na.cap and v in nb.cap else None


def _successive(chain):
    """The links of a chain (consecutive links sharing pieces, as (left, right, v, cutter,
    depth)) that successive cuts can explain: the cut of a stretch of pieces happened before
    every cut inside its two halves, so in every stretch the link of the shallowest cut must
    be unique; where two share the shallowest depth, both go."""
    out, todo = [], [chain]
    while todo:
        ch = todo.pop()
        if not ch:
            continue
        low = min(ln[4] for ln in ch)
        at = [i for i, ln in enumerate(ch) if ln[4] == low]
        if len(at) == 1:
            out.append(ch[at[0]][:4])
        bounds = [-1] + at + [len(ch)]
        todo += [ch[bounds[j] + 1:bounds[j + 1]] for j in range(len(bounds) - 1)]
    return out


def _old_deletion_gap(values, gap):
    """Can `gap` bp be what deleting a cutter of one of these cut values left in PrinTE before
    1.0.4 (1.0.3 and the 1.0.4 development code)? Its exciser removed [start, end - 1) (it read
    the strand column as the TSD), so a deleted cutter left its last base and its TSD copy:
    gap = 1 + t, t in the TSD length range of the cutter's family (cutpaste_common.TSD_RULES;
    the default length for a family the table does not know; t = 0 for families without a
    TSD, such as Helitrons)."""
    # imported here, not at the top: cutpaste_common imports this module
    from . import cutpaste_common as _cc
    for v in values:
        fam = _FAMILY_RE.search(v)
        rule = (_cc.TSD_RULES.get((fam.group(1).strip().lower(), fam.group(2).strip().lower()))
                if fam else None)
        lo, hi = rule if rule is not None else (_cc.DEFAULT_TSD, _cc.DEFAULT_TSD)
        if lo + 1 <= gap <= hi + 1:
            return True
    return False


def _kind_label(kind):
    (base, chain), tsd, strand = kind[0], kind[1], kind[2]
    return base + "".join(f" in {h}" for h in chain) + f" (TSD {tsd}, strand {strand})"


def _name_links(feats, order, rank, names):
    """Legacy BEDs: links (left, right, cut value, cutter) between consecutive pieces of one
    TE read from the names; a report of the limits reached (_limits_warning); and the rows
    whose partner may have been left out (they become _FRAG when left alone)."""
    types, kind_of = defaultdict(list), {}
    for i in order:
        nm = names[i]
        if nm.cap and not nm.is_gene:
            head = tuple(t for t in nm.tokens if t.startswith(NEST))
            kind_of[i] = (nm.ident, feats[i].tsd, feats[i].strand, nm.is_frag, nm.is_solo, head)
            types[kind_of[i]].append(i)
    # cutters by (host identity, cut value), in row order
    cut_ranks, cut_idx = defaultdict(list), defaultdict(list)
    for i in order:
        if names[i].hostkey is not None:
            key = (names[i].hostkey, names[i].ident[0])
            cut_ranks[key].append(rank[i])
            cut_idx[key].append(i)
    hosts = {hk for hk, _v in cut_ranks}
    problems = {}
    for tkey, pieces in types.items():
        ident = tkey[0]
        if len(pieces) < 2 or ident not in hosts:
            continue
        values = sorted({v for i in pieces for v in names[i].cap})
        arrays = [(v, cut_ranks[(ident, v)], cut_idx[(ident, v)])
                  for v in values if (ident, v) in cut_ranks]
        # No piece of this type lies between two consecutive ones, so the cutters in that
        # gap count only through the values present (first cutter of each).
        events, gaps = [], 0
        for k, i in enumerate(pieces):
            events.append(("p", i))
            if k + 1 == len(pieces):
                break
            lo, hi = rank[i], rank[pieces[k + 1]]
            found = []
            for v, ranks, idxs in arrays:
                j = bisect.bisect_right(ranks, lo)
                if j < len(ranks) and ranks[j] < hi:
                    found.append((ranks[j], v, idxs[j]))
            if found:
                found.sort()
                events.append(("g", tuple((v, c) for _r, v, c in found)))
                gaps += 1
        if gaps:
            problems[tkey] = (events, {i: tuple(sorted(names[i].cap)) for i in pieces})

    possible = defaultdict(set)    # kind -> its rows with a possible partner (certain())

    def certain(k, forbidden):
        """Links of a kind whose search was cut short, only where the local nesting structure
        determines the partner: two pieces consecutive among the kind's pieces, whose names
        share their last cut, with a cutter of that cut between them, kept where successive
        cuts can explain the chain. This assumes that no piece of another TE of the kind lies
        between two pieces of one TE; a TE of the kind inserted at a boundary inside such a
        gap breaks it and can still give a false link (module doc)."""
        cands, out = [], []
        for a, b in zip(types[k], types[k][1:]):
            sc = (a, b) not in forbidden and _shared_cut(names[a], names[b])
            if not sc:
                continue
            ranks = cut_ranks.get((k[0], sc[0]), ())
            j = bisect.bisect_right(ranks, rank[a])
            if j < len(ranks) and ranks[j] < rank[b]:
                cands.append((a, b, sc[0], cut_idx[(k[0], sc[0])][j], sc[1]))
                possible[k] |= {a, b}
        chain = []
        for ln in cands:
            if chain and chain[-1][1] != ln[0]:
                out += _successive(chain)
                chain = []
            chain.append(ln)
        return out + _successive(chain)

    found, unsure, why = {}, set(), {}
    for k, (ev, caps) in problems.items():
        lim = Counter()
        links = _match_type(ev, caps, rank, lim, stop_at_limit=True)
        if links is None:
            unsure.add(k)
            why[k] = "nesting" if lim["nesting"] else "beam"
            links = certain(k, frozenset())
        found[k] = links
    forbidden = defaultdict(set)
    # Pieces the old exciser left side by side: two pieces of one kind with no row between
    # them, sharing a cut, with a real TSD (NA proves nothing), whose gap is what deleting a
    # cutter of that cut left in PrinTE before 1.0.4 (1.0.3 and the 1.0.4 development code;
    # _old_deletion_gap). The gap matters: a TE inserted right after the TSD copy of a
    # same-family copy repeats that TSD, with a gap of the TSD length. Links that would give
    # one of them a second partner on that side go.
    beside = defaultdict(list)
    for r in range(len(order) - 1):
        a, b = order[r], order[r + 1]
        k = kind_of.get(a)
        if k is None or kind_of.get(b) != k or feats[a].tsd == "NA":
            continue
        shared = set(names[a].cap) & set(names[b].cap)
        if shared:
            sc = _shared_cut(names[a], names[b])
            values = [sc[0]] if sc else sorted(shared)
            if _old_deletion_gap(values, feats[b].start - feats[a].end):
                beside[k].append((a, b, values[0], None))

    def drop_clashes():
        for k, adj in beside.items():
            if k in found:
                ends = {(ln[0], "r") for ln in adj} | {(ln[1], "l") for ln in adj}
                clash = [ln for ln in found[k] if (ln[0], "r") in ends or (ln[1], "l") in ends]
                forbidden[k] |= {ln[:2] for ln in clash}
                found[k] = [ln for ln in found[k] if ln not in clash]
    drop_clashes()

    def candidates(k, ln):
        """Cutters that can have made the gap of link ln of type k: value ln[2], between its
        pieces, not inside another link of the type between them (row order)."""
        a, b, v, _c = ln
        ranks, idxs = cut_ranks[(k[0], v)], cut_idx[(k[0], v)]
        lo, hi = bisect.bisect_right(ranks, rank[a]), bisect.bisect_left(ranks, rank[b])
        inner = [(rank[x], rank[y]) for x, y, _w, _d in found[k] if rank[a] < rank[x] and rank[y] < rank[b]]
        return [c for r, c in zip(ranks[lo:hi], idxs[lo:hi]) if not any(x < r < y for x, y in inner)]

    def match():
        """One cutter element makes one gap: give every link its own cutter element (the one
        of the cutter the parse found when free, else another candidate, moving other links
        along); the rows of one cutter element are linked rows. Returns the cutter row by
        link and the links left without one as (links between the two cutter rows, holder,
        link), fewest links first: the conflicts that rest least on other links."""
        parent, nbr = {}, defaultdict(list)

        def root(x):
            while parent.get(x, x) != x:
                x = parent[x]
            return x
        for lns in list(found.values()) + list(beside.values()):
            for a, b, _v, _c in lns:
                nbr[a].append(b)
                nbr[b].append(a)
                ra, rb = root(a), root(b)
                if ra != rb:
                    parent[max(ra, rb)] = min(ra, rb)

        def hops(x, y):
            seen, todo, d = {x}, [x], 0
            while todo:
                if y in todo:
                    return d
                todo = [z for t in todo for z in nbr[t] if z not in seen and not seen.add(z)]
                d += 1
            return d
        owner, cutter, failed, cands = {}, {}, [], {}

        def augment(lk, seen, depth):
            if depth > _AUGMENT_DEPTH:
                return False
            if lk not in cands:
                cands[lk] = candidates(*lk)
            for c in cands[lk]:
                e = root(c)
                if e in seen:
                    continue
                seen.add(e)
                other = owner.get(e)
                if other is None or augment(other, seen, depth + 1):
                    owner[e], cutter[lk] = lk, c
                    return True
            return False
        contested = []
        for k in problems:
            for ln in found[k]:
                e = root(ln[3])
                if e in owner:
                    contested.append((k, ln))
                else:
                    owner[e], cutter[(k, ln)] = (k, ln), ln[3]
        for lk in contested:
            if not augment(lk, set(), 0):
                holder = owner[root(lk[1][3])]
                failed.append((hops(cutter[holder], lk[1][3]), holder, lk))
        failed.sort(key=lambda t: t[0])
        return cutter, [(holder, lk) for _d, holder, lk in failed]

    # Settle conflicts (two links needing one cutter element): the longer link goes (a gap
    # holds only what was inserted into it, so false links span more), starting with the
    # conflict that rests on the fewest other links; re-parse its kind without it, repeat.
    # Links still in a conflict after the last round all go: one of each pair is false.
    rounds = 0
    while True:
        cutter, conflicts = match()
        if not conflicts or rounds == _RESOLVE_ROUNDS:
            break
        rounds += 1
        k, ln = max(conflicts[0], key=lambda t: (rank[t[1][1]] - rank[t[1][0]], rank[t[1][0]]))
        forbidden[k].add(ln[:2])
        if k not in unsure:
            ev, caps = problems[k]
            lim = Counter()
            redo = _match_type(ev, caps, rank, lim, frozenset(forbidden[k]), stop_at_limit=True)
            if redo is not None:
                found[k] = redo
                continue
            unsure.add(k)
            why[k] = "nesting" if lim["nesting"] else "beam"
        found[k] = certain(k, forbidden[k])
    drop_clashes()
    # rows the names show to be pieces but that may be left without their partner: in a kind
    # whose links were not certain, the rows that had a possible partner (a nested row
    # without one may be whole: its trailing CUT_BY tokens can be its host's cuts)
    uncertain = {i for k in unsure for i in possible[k]}
    for pair in conflicts:
        for k, ln in pair:
            if ln in found[k]:
                found[k].remove(ln)
            uncertain |= {ln[0], ln[1]}
    report = {"conflicts": len(conflicts), "pieces": {i for k in unsure for i in types[k]}}
    if unsure:
        limit = {"nesting": f"nesting limit of {_MAX_OPEN}", "beam": f"beam limit of {_BEAM}"}
        kinds = sorted(unsure, key=lambda k: rank[types[k][0]])
        report.update(hit=sorted({limit[why[k]] for k in unsure}), kinds=kinds,
                      linked={i for k in unsure for ln in found[k] + beside.get(k, []) for i in ln[:2]})
    links = sorted(((a, b, v, cutter.get((k, (a, b, v, c)), c)) for k in found for a, b, v, c in found[k]),
                   key=lambda ln: (rank[ln[0]], rank[ln[1]]))
    links = sorted(links + [ln for adj in beside.values() for ln in adj], key=lambda ln: (rank[ln[0]], rank[ln[1]]))
    return links, report, uncertain


def _limits_warning(report, marked):
    """The warning text of a legacy parse (None when no limit was reached): the kinds whose
    search reached a limit, their linked pieces and how many rows became _FRAG."""
    msgs = []
    if report.get("kinds"):
        kinds = report["kinds"]
        named = "; ".join(_kind_label(k) for k in kinds[:3]) + (f"; and {len(kinds) - 3} more"
                                                                 if len(kinds) > 3 else "")
        msgs.append(f"search limits reached ({', '.join(report['hit'])}) for {len(kinds)} kind(s) "
                    f"of TE pieces: {named}; their links were kept only where the local nesting "
                    f"structure determines the partner ({len(report['linked'])} of "
                    f"{len(report['pieces'])} pieces linked; {marked} marked _FRAG)")
    if report["conflicts"]:
        msgs.append(f"{report['conflicts']} link conflict(s) left after {_RESOLVE_ROUNDS} rounds; "
                    f"their links were dropped")
    return "; ".join(msgs) or None


class ChromParse:
    """Pieces, siblings and categories of the features of one chromosome.

    Features with eids are read from them. Features without (a legacy BED) are converted as
    the module doc says: eids, names (with _FRAG where the conversion adds it) and legacy
    (True) hold the result; the features themselves are not changed. links holds (left,
    right, cut value, cutter) for every two consecutive pieces of one element; value and
    cutter are known only for TE pieces linked through names (else None). Indices refer to
    the list given to the constructor (any order)."""

    def __init__(self, feats):
        self.feats = feats
        n = len(feats)
        self.order = sorted(range(n), key=lambda i: (feats[i].start, feats[i].end, i))
        self.rank = [0] * n
        for r, i in enumerate(self.order):
            self.rank[i] = r
        with_eid = sum(f.eid is not None for f in feats)
        if with_eid not in (0, n):
            f = next(f for f in feats if f.eid is None)
            raise BedFormatError(f"{f.chrom}: {n - with_eid} of {n} features have no element ID, "
                                 f"e.g. {f.chrom}:{f.start}-{f.end} {f.name}"
                                 + (f" (line {f.lineno})" if f.lineno else ""))
        self.legacy = n > 0 and with_eid == 0
        self.names = [f.name for f in feats]
        if self.legacy:
            self._convert()
        else:
            self.eids = [f.eid for f in feats]
        first = {}
        for i in self.order:
            first.setdefault(self.eids[i], i)
        self.comp = [first[e] for e in self.eids]
        self.members = defaultdict(list)       # first piece -> pieces in row order
        for i in self.order:
            self.members[self.comp[i]].append(i)
        if not self.legacy:
            self.links = sorted(((a, b, None, None) for ms in self.members.values()
                                 for a, b in zip(ms, ms[1:])), key=lambda ln: self.rank[ln[0]])
        self.categories = [self._category(i) for i in range(n)]

    def _convert(self):
        feats, order, rank = self.feats, self.order, self.rank
        names = [f.parsed for f in feats]
        te_links, report, uncertain = _name_links(feats, order, rank, names)
        last_gene, gene_links = {}, []
        for i in order:
            if names[i].is_gene:                # one gene: one name, one strand
                key = (names[i].base, feats[i].strand)
                if key in last_gene:
                    gene_links.append((last_gene[key], i, None, None))
                last_gene[key] = i
        self.links = sorted(te_links + gene_links, key=lambda ln: (rank[ln[0]], rank[ln[1]]))
        parent = list(range(len(feats)))

        def find(x):
            while parent[x] != x:
                parent[x] = parent[parent[x]]
                x = parent[x]
            return x
        for a, b, _v, _c in self.links:
            ra, rb = find(a), find(b)
            if ra != rb:
                parent[max(ra, rb, key=lambda r: rank[r])] = min(ra, rb, key=lambda r: rank[r])
        size, eid_of = Counter(find(i) for i in order), {}
        for i in order:
            eid_of.setdefault(find(i), f"e0.{len(eid_of)}")
        self.eids = [eid_of[find(i)] for i in range(len(feats))]
        # a piece whose other pieces cannot be found never becomes whole again: a TE row that
        # is not nested and records a cut, or a row left without a possible partner in a kind
        # whose links were not certain
        marked = 0
        for i, nm in enumerate(names):
            if (not nm.is_gene and not nm.is_frag and size[find(i)] == 1
                    and (i in uncertain or (not nm.nested and nm.cut_by))):
                self.names[i] = mark_frag(self.names[i])
                marked += i in report["pieces"]
        warning = _limits_warning(report, marked)
        if warning:
            print(f"warning: te_classify: {feats[0].chrom}: {warning}", file=sys.stderr)

    def _category(self, i):
        f = self.feats[i]
        nm = f.parsed if self.names[i] == f.name else parse_name(self.names[i])
        pieces = len(self.members[self.comp[i]])
        if nm.is_gene:
            return Category.GENE_DISRUPTED if pieces > 1 else Category.GENE
        if nm.is_frag or pieces > 1:
            return Category.FRAGMENT
        return Category.SOLO if nm.is_solo else Category.INTACT

    def siblings(self, i):
        """The other pieces of the element that feature i belongs to."""
        return [j for j in self.members[self.comp[i]] if j != i]

    def nest_groups(self):
        """(left piece, middle feature, right piece) for every two consecutive pieces of one
        element with exactly one feature between them."""
        return [(a, self.order[self.rank[a] + 1], b) for a, b, _v, _c in
                sorted(self.links, key=lambda ln: self.rank[ln[0]]) if self.rank[b] - self.rank[a] == 2]


def _by_chrom(features):
    groups = defaultdict(list)
    for i, f in enumerate(features):
        groups[f.chrom].append(i)
    return groups


def _apply(cp, features, idx):
    for k, i in enumerate(idx):
        f = features[i]
        f.category = cp.categories[k]
        if cp.legacy:
            f.eid, f.name = cp.eids[k], cp.names[k]


def _one_kind(features):
    """Refuse a feature list that mixes features with and without eids (as read_bed does)."""
    n = sum(f.eid is not None for f in features)
    if 0 < n < len(features):
        f = next(f for f in features if f.eid is None)
        raise ValueError(f"{n} of {len(features)} features have an element ID and the others "
                         f"none (e.g. {f.chrom}:{f.start}-{f.end} {f.name}); every feature "
                         f"needs one or none does")


def classify(features):
    """Set .category on every feature (any mix of chromosomes); on a legacy BED also .eid
    and, where the conversion marks _FRAG, .name (module doc). Returns the same list.
    Features with and without eids together raise ValueError."""
    _one_kind(features)
    for idx in _by_chrom(features).values():
        _apply(ChromParse([features[i] for i in idx]), features, idx)
    return features


def nest_groups(chrom_feats):
    """Nest groups of one chromosome's features: (left piece, nested, right piece) indices."""
    return ChromParse(chrom_feats).nest_groups()


def siblings(chrom_feats, i):
    """Indices of the other pieces of the element that chrom_feats[i] belongs to."""
    return ChromParse(chrom_feats).siblings(i)


@dataclass
class Survey:
    n_intact: int
    intact_by_family: dict
    n_solo: int
    n_fragment: int
    n_gene: int
    n_gene_disrupted: int
    n_te: int    # TEs, the pieces of one element counted once


def survey(features):
    """Counts by category, intact TEs by family, and n_te: TEs with the pieces of one
    element counted once. Classifies the features as classify() does."""
    _one_kind(features)
    by_fam = Counter()
    counts = Counter()
    n_te = 0
    for idx in _by_chrom(features).values():
        cp = ChromParse([features[i] for i in idx])
        _apply(cp, features, idx)
        comps = set()
        for k, i in enumerate(idx):
            cat = cp.categories[k]
            counts[cat] += 1
            if cat is Category.INTACT:
                by_fam[features[i].parsed.family or ("unknown", "unknown")] += 1
            if cat not in (Category.GENE, Category.GENE_DISRUPTED):
                comps.add(cp.comp[k])
        n_te += len(comps)
    return Survey(counts[Category.INTACT], dict(sorted(by_fam.items())), counts[Category.SOLO],
                  counts[Category.FRAGMENT], counts[Category.GENE],
                  counts[Category.GENE_DISRUPTED], n_te)


# --------------------------------------------------------------------------------------
# Names after a deletion
# --------------------------------------------------------------------------------------

def _split_tail(name):
    """(base, head tokens, tail tokens): the tail is everything after the last NESTED_IN."""
    base, *tokens = name.split(";")
    last = max((i for i, t in enumerate(tokens) if t.startswith(NEST)), default=-1)
    return base, tokens[:last + 1], tokens[last + 1:]


def _cut_positions(tail, v):
    return [i for i, t in enumerate(tail) if t.startswith(CUT) and stem(t[len(CUT):]) == v]


def merge_name(left, right, removed, keep=()):
    """Name of the feature made by joining host pieces `left` and `right` (in coordinate
    order) after the nested TE `removed` (a name or a base) between them is deleted.

    Keeps the left piece's base (with _FRAG if either piece has it) and NESTED_IN chain,
    removes the cut of `removed`, and keeps the cuts the two pieces share once followed by
    the cuts only one of them has. keep: cut values (cutter bases) of the gaps the joined
    feature still borders; when one element cut the host more than once, the reading of
    which cut is shared keeps enough cuts of each of these values."""
    v = stem(removed.split(";")[0])
    lb, lhead, ltail = _split_tail(left)
    _rb, _rhead, rtail = _split_tail(right)
    lpos = _cut_positions(ltail, v) or [len(ltail)]
    rpos = _cut_positions(rtail, v) or [len(rtail)]
    need = Counter(stem(k.split(";")[0]) for k in keep)
    options = []
    for a in lpos:
        for b in rpos:
            s = 0
            while s < min(a, b) and ltail[s] == rtail[s]:
                s += 1
            tail = ltail[:a] + rtail[s:b] + ltail[a + 1:] + rtail[b + 1:]
            have = Counter(stem(t[len(CUT):]) for t in tail if t.startswith(CUT))
            enough = all(have[w] >= n for w, n in need.items())
            options.append(((enough, s, a == b, a, b), tail))
    tail = max(options, key=lambda o: o[0])[1]
    name = ";".join([lb] + lhead + tail)
    if parse_name(right).is_frag and not parse_name(left).is_frag:
        name = mark_frag(name)
    return name


def healed_cut(left, right):
    """The cut that once split two pieces of one element now joined, as their names tell it
    (left, right in coordinate order): the last CUT_BY value of the token run their names
    share from the start, else the first CUT_BY value both carry, else ''."""
    lc, rc = parse_name(left).cut_by, parse_name(right).cut_by
    k = 0
    while k < min(len(lc), len(rc)) and lc[k] == rc[k]:
        k += 1
    if k:
        return lc[k - 1]
    return next((v for v in lc if v in rc), "")


def join_names(left, right):
    """Name of the row made by joining two consecutive pieces of one element (left, right in
    coordinate order): merge_name without the healed cut. For readability only."""
    return merge_name(left, right, healed_cut(left, right))


def remove_cut(name, v):
    """The name with its last own-cut token of value v (a cutter base) removed."""
    base, head, tail = _split_tail(name)
    pos = _cut_positions(tail, stem(v.split(";")[0]))
    if not pos:
        return name
    del tail[pos[-1]]
    return ";".join([base] + head + tail)


def strip_own_cuts(name):
    """The name of a host whose last gap has healed: a gene or a TE that was not inserted
    into anything keeps no CUT_BY token (all were its own); other names are unchanged."""
    nm = parse_name(name)
    if nm.nested:
        return name
    return ";".join([nm.base] + [t for t in nm.tokens if not t.startswith(CUT)])


def generation_zero(features):
    """Renumber the eids of features (every feature has one) as a generation-0 BED does:
    on each chromosome, e0.<K> with K the coordinate order of each element's first piece;
    the rows of one element stay together. Returns the same list."""
    for idx in _by_chrom(features).values():
        new = {}
        for i in sorted(idx, key=lambda i: (features[i].start, features[i].end, i)):
            new.setdefault(features[i].eid, f"e0.{len(new)}")
        for i in idx:
            features[i].eid = new[features[i].eid]
    return features


def assign_ids(src, dst):
    """Write BED src to dst as a generation-0 BED: rows in their order, exactly 7 columns,
    every element renumbered e0.<K> (coordinate order of its first piece on its chromosome).
    The pieces of an element are the rows that share an eid when the BED has eids, else they
    come from the names (module doc). dst may be src; a dst ending in .gz is written with
    gzip. Returns (rows, legacy)."""
    feats = read_bed(src)
    legacy = bool(feats) and feats[0].eid is None
    if legacy:
        classify(feats)
    else:
        generation_zero(feats)
    if os.path.isdir(dst):
        raise OSError(f"--out {dst}: is a directory")
    d = os.path.dirname(os.path.abspath(dst))
    if not os.path.isdir(d):
        raise OSError(f"--out {dst}: no such directory {d}")
    try:
        fd, tmp = tempfile.mkstemp(dir=d, prefix=".assign-ids.")
    except OSError as e:
        raise OSError(f"--out {dst}: cannot write in {d} ({e.strerror})") from None
    try:
        with os.fdopen(fd, "wb") as raw:
            out = (gzip.GzipFile(filename="", mode="wb", fileobj=raw, mtime=0)
                   if str(dst).endswith(".gz") else raw)
            try:
                for f in feats:
                    out.write((f.bed7() + "\n").encode())
            finally:
                if out is not raw:
                    out.close()
        umask = os.umask(0)
        os.umask(umask)
        os.chmod(tmp, 0o666 & ~umask)
        os.replace(tmp, dst)
    except BaseException:
        if os.path.exists(tmp):
            os.unlink(tmp)
        raise
    return len(feats), legacy


# --------------------------------------------------------------------------------------
# A starting genome: its BED against its FASTA
# --------------------------------------------------------------------------------------

def _text_lines(path):
    """(line number, line) of a text file, plain or gzipped; a file that cannot be opened,
    read or decompressed raises InputError naming it."""
    try:
        fh = open_text(path)
    except OSError as e:
        raise InputError(f"{path}: cannot read it ({e.strerror or e})") from None
    gz = isinstance(getattr(fh, "buffer", None), gzip.GzipFile)
    with fh:
        try:
            yield from enumerate(fh, 1)
        except (OSError, EOFError, zlib.error) as e:
            raise InputError(f"{path}: cannot {'decompress' if gz else 'read'} it ({e})") from None
        except UnicodeDecodeError as e:
            raise InputError(f"{path}: cannot read it as text ({e.reason})") from None


def fasta_lengths(path):
    """{name: length} of the sequences of a FASTA (plain or gzipped), in file order: name = the
    header up to the first whitespace, length = its bases without line ends or whitespace at
    either end of a line, as every PrinTE module reads them. A header without a name, a name
    that appears twice and a file without sequences raise InputError naming the file (and
    line)."""
    lengths, first, name = {}, {}, None
    for lineno, line in _text_lines(path):
        if line.startswith(">"):
            words = line[1:].split()
            if not words:
                raise InputError(f"{path}:{lineno}: a header without a sequence name")
            name = words[0]
            if name in first:
                raise InputError(f"{path}:{lineno}: sequence name {name!r} appears twice "
                                 f"(also on line {first[name]})")
            first[name] = lineno
            lengths[name] = 0
        elif name is not None:
            lengths[name] += len(line.strip())
    if not lengths:
        raise InputError(f"{path}: no sequences")
    return lengths


def _overlap_upto(srt, limit):
    """Do two of the rows of srt (sorted by chromosome, start, end) on lines <= limit
    overlap?"""
    last = {}                          # chromosome -> its row with the largest end so far
    for f in srt:
        if f.lineno > limit:
            continue
        p = last.get(f.chrom)
        if p is not None and f.start < p.end:
            return True
        if p is None or f.end > p.end:
            last[f.chrom] = f
    return False


def _first_overlap(feats):
    """(row, earlier row) of the overlap complete first in the file: of all pairs of rows that
    overlap, the one whose later line comes first, with the first row it overlaps; None when
    no two rows overlap."""
    srt = sorted(feats, key=lambda f: (f.chrom, f.start, f.end, f.lineno))
    lines = sorted(f.lineno for f in feats)
    if not lines or not _overlap_upto(srt, lines[-1]):
        return None
    lo, hi = 0, len(lines) - 1         # the first line by which two rows overlap
    while lo < hi:
        mid = (lo + hi) // 2
        if _overlap_upto(srt, lines[mid]):
            hi = mid
        else:
            lo = mid + 1
    row = next(f for f in feats if f.lineno == lines[lo])
    earlier = min((f for f in feats if f.lineno < row.lineno and f.chrom == row.chrom
                   and f.start < row.end and row.start < f.end), key=lambda f: f.lineno)
    return row, earlier


def _row(f):
    return f"{f.chrom}:{f.start}-{f.end} {f.name.partition(';')[0]}"


def check_start(bed, fasta, ratios=None):
    """Check BED `bed` as the annotation of FASTA `fasta` at the start of a run: the BED read
    strictly (read_bed), every row on a sequence of the FASTA and inside it, and no two rows
    overlapping (PrinTE never writes overlapping features: a feature inside another is
    written as the outer one's pieces around it). The first problem raises BedFormatError
    or InputError naming the file and line as given: a row read_bed refuses, a FASTA it
    cannot read, else the problem on the earliest line, an overlap counted at the later of
    its two rows. A BED that passes is then searched for rows PrinTE would leave out
    (start_warnings, against the ratios file `ratios` when given), each kind printed as one
    'Warning:' line on stderr. Returns (rows, sequences)."""
    listed = None
    if ratios is not None:
        # imported here, as it imports this module
        from . import cutpaste_common as _cc
        try:
            listed = {r.family for r in _cc.read_ratios(ratios)}
        except OSError as e:
            raise InputError(f"{ratios}: cannot read the ratios file ({e.strerror or e})") from None
        except _cc.RatiosError as e:
            raise InputError(str(e)) from None
    try:
        feats = read_bed(bed)
    except (EOFError, zlib.error, gzip.BadGzipFile) as e:
        raise InputError(f"{bed}: cannot decompress it ({e})") from None
    except OSError as e:
        raise InputError(f"{bed}: cannot read it ({e.strerror or e})") from None
    except UnicodeDecodeError as e:
        raise InputError(f"{bed}: cannot read it as text ({e.reason})") from None
    lengths = fasta_lengths(fasta)
    problem = None                     # (line, what) of the first row off its sequence
    for f in feats:
        n = lengths.get(f.chrom)
        if n is None:
            names = list(lengths)
            shown = ", ".join(names[:3]) + (", ..." if len(names) > 3 else "")
            problem = (f.lineno, f"chromosome {f.chrom!r} is not in {fasta} ({shown})")
        elif f.end > n:
            problem = (f.lineno, f"{f.chrom}:{f.start}-{f.end} runs past the end of {f.chrom} "
                                 f"({n} bp in {fasta})")
        if problem:
            break
    overlap = _first_overlap(feats)
    if overlap and (problem is None or overlap[0].lineno < problem[0]):
        row, other = overlap
        inside = (other.start <= row.start and row.end <= other.end
                  or row.start <= other.start and other.end <= row.end)
        how = (": write a feature that lies inside another as the outer one's pieces on either "
               "side of it, e.g. a TE inside a gene as a gene row before the TE and one after it "
               "(the pieces of one element share its name and strand, and its element ID in a "
               "7-column BED)" if inside else
               " (BED coordinates are 0-based and half-open: a feature may start where the one "
               "before it ends)")
        raise BedFormatError(f"{bed}:{row.lineno}: {_row(row)} overlaps {_row(other)} (line "
                             f"{other.lineno}); PrinTE features must not overlap{how}.")
    if problem:
        raise BedFormatError(f"{bed}:{problem[0]}: {problem[1]}")
    for line in start_warnings(feats, bed, listed, ratios):
        print(line, file=sys.stderr)
    return len(feats), len(lengths)


def _family_label(name):
    """'class/superfamily' of a parsed TE name, else the text after its '#'."""
    if name.family:
        return "/".join(name.family)
    return name.base.partition("#")[2].split("~")[0] or "(nothing after '#')"


def start_warnings(feats, bed, listed=None, ratios=None):
    """'Warning:' lines, one per kind, for the rows of a starting BED that PrinTE reads but
    would leave out: TE rows whose superfamily has no row in the ratios file (listed: the
    (class, superfamily) pairs it has rows for; None skips this), and LTR-RT rows (neither
    fragments nor solo LTRs) without ~LTRlen, when they are at least half of the LTR-RT rows.
    Each line gives the count, the first such row and the fix."""
    out = []

    def rows(n, what):
        return f"{n} {what} {'row' if n == 1 else 'rows'}"

    if listed is not None:
        odd = [f for f in feats if not f.parsed.is_gene and f.parsed.family not in listed]
        if odd:
            fams = Counter(_family_label(f.parsed) for f in odd)
            shown = ", ".join(f"{k} ({v})" for k, v in sorted(fams.items())[:6])
            more = f" and {len(fams) - 6} more" if len(fams) > 6 else ""
            f = odd[0]
            out.append(
                f"Warning: {bed}: {rows(len(odd), 'TE')} "
                f"{'has a superfamily' if len(odd) == 1 else 'have superfamilies'} with no row in "
                f"the ratios file {ratios}: {shown}{more}; e.g. line {f.lineno}: "
                f"{f.parsed.base}. Births and fixed-rate insertions draw superfamilies from that "
                f"file, so they never gain copies that way. Give -r a ratios file with rows for "
                f"them, or rename them in the BED to superfamilies it lists.")
    # Only when most lack it, as when the tags were forgotten: PrinTE's own genomes keep the
    # few LTR-RTs whose LTR its library processing could not find without one (--ex_LTR).
    ltr = [f for f in feats if f.parsed.family and f.parsed.family[0] == "LTR"
           and not f.parsed.is_frag and not f.parsed.is_solo]
    no_len = [f for f in ltr if f.parsed.ltr_len is None]
    if no_len and 2 * len(no_len) >= len(ltr):
        f = no_len[0]
        out.append(
            f"Warning: {bed}: {len(no_len)} of its {rows(len(ltr), 'LTR-RT')} "
            f"{'lacks' if len(no_len) == 1 else 'lack'} ~LTRlen:<N> (the LTR length in bp); "
            f"e.g. line {f.lineno}: {f.parsed.base}. Without it an LTR-RT never enters the TE "
            f"library, so it never transposes, and a deletion never leaves its solo LTR. Add it "
            f"to the name, e.g. myCopia_1#LTR/Copia~LTRlen:430.")
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(prog="python -m printe.te_classify",
                                 description="Classify the features of a PrinTE BED.")
    sub = ap.add_subparsers(dest="cmd", required=True)
    sp = sub.add_parser("survey", help="print the number of intact TEs and of TEs")
    sp.add_argument("--bed", required=True, help="PrinTE BED (0-based, half-open)")
    what = ("write a generation-0 BED: rows in their order, 7 columns, every element renumbered "
            "e0.<K> with K the coordinate order of its first piece on its chromosome; pieces "
            "are grouped by their element IDs when the BED has them, else from their names")
    sa = sub.add_parser("assign-ids", help=what, description=what[0].upper() + what[1:] + ".")
    sa.add_argument("--bed", required=True, help="PrinTE BED (0-based, half-open; plain or gzipped)")
    sa.add_argument("--out", required=True,
                    help="output BED (may be --bed itself); gzip when it ends in .gz")
    what = ("check a BED as the annotation of a starting genome: read strictly, every row on a "
            "sequence of the FASTA and inside it, no two rows overlapping; the first problem is "
            "reported with its file and line. A BED that passes gets one 'Warning:' line on "
            "stderr for TE rows of superfamilies the ratios file lacks (with --ratios) and one "
            "for LTR-RT rows without ~LTRlen")
    sc = sub.add_parser("check", help=what, description=what[0].upper() + what[1:] + ".")
    sc.add_argument("--bed", required=True, help="PrinTE BED (0-based, half-open; plain or gzipped)")
    sc.add_argument("--fasta", required=True, help="the genome FASTA it annotates (plain or gzipped)")
    sc.add_argument("--ratios", default=None,
                    help="the run's ratios file (-r); TE rows of superfamilies it has no row for "
                         "draw a warning")
    args = ap.parse_args(argv)
    try:
        if args.cmd == "check":
            n, m = check_start(args.bed, args.fasta, args.ratios)
            print(f"{args.bed}: {n} row{'s' * (n != 1)}, on {m} sequence{'s' * (m != 1)} of "
                  f"{args.fasta}, none overlapping")
            return 0
        if args.cmd == "assign-ids":
            n, legacy = assign_ids(args.bed, args.out)
            print(f"{args.out}: {n} rows, generation-0 element IDs "
                  f"{'assigned from names' if legacy else 'renumbered from the input IDs'}")
            return 0
        feats = read_bed(args.bed)
    except (OSError, BedFormatError, InputError) as e:
        sys.exit(f"Error: {e}")
    s = survey(feats)
    print(f"intact\t{s.n_intact}")
    print(f"te\t{s.n_te}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
