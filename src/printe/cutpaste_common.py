#!/usr/bin/env python3
"""Shared helpers for the TE inserters (nest_inserter, shared_ltr_inserter) and TE_exciser:
the ratios table, TE families, cut-and-paste debt, target site duplication (TSD) lengths and
reverse complements. Standard library only.

ratios.tsv holds one row per (class, superfamily): class, superfamily, intact weight, then
optionally the fragmented weight and the transposition mode. 'cutpaste' (any case) in the
5th column marks a conserved cut-and-paste family; anything else, or no 5th column, is
copy-and-paste. Blank lines and lines whose first non-blank character is '#' are comments.
"""
import math
import os
import re
import sys
from dataclasses import dataclass

from . import te_classify as _tc


class RatiosError(ValueError):
    """A ratios row PrinTE cannot read; the message names file and line."""


@dataclass(frozen=True)
class RatioRow:
    family: tuple          # (class, superfamily)
    intact: float          # weight of intact insertions
    frag: float            # weight of fragmented insertions, or None without a 4th column
    cutpaste: bool         # 5th column says 'cutpaste'
    lineno: int


def _weight(path, lineno, text):
    try:
        w = float(text)
    except ValueError:
        w = math.nan
    if not math.isfinite(w):
        raise RatiosError(f"{path}:{lineno}: weight {text!r} is not a number")
    if w < 0:
        raise RatiosError(f"{path}:{lineno}: weight {text!r} is negative")
    return w


def read_ratios(path):
    """The data rows of a ratios table, in file order (RatioRow).

    Fields are separated by tabs or spaces. A row with fewer than three fields, or a
    weight that is not a non-negative number, raises RatiosError naming file and line."""
    rows = []
    with open(path) as fh:
        for lineno, line in enumerate(fh, 1):
            text = line.strip()
            if not text or text.startswith("#"):
                continue
            parts = text.split()
            if len(parts) < 3:
                raise RatiosError(f"{path}:{lineno}: expected class, superfamily and weight: {text}")
            frag = _weight(path, lineno, parts[3]) if len(parts) > 3 else None
            rows.append(RatioRow((parts[0], parts[1]), _weight(path, lineno, parts[2]), frag,
                                 len(parts) > 4 and parts[4].lower() == "cutpaste", lineno))
    return rows


def load_cutpaste_set(ratio_path):
    """Return {(class, superfamily), ...} flagged 'cutpaste' in the file, read by
    read_ratios (a malformed row raises RatiosError with file and line). A None or missing
    path yields an empty set (=> all copy-and-paste)."""
    if not ratio_path or not os.path.exists(ratio_path):
        return set()
    return {r.family for r in read_ratios(ratio_path) if r.cutpaste}


# Dfam's (and newer RepeatMasker libraries') names for superfamilies the bundled ratios.tsv
# names otherwise: the suggested renames when a library uses one and the ratios the other.
DFAM_RENAMES = {"Ty3": "Gypsy", "Ty1": "Copia"}


def library_ratio_check(counts, rows, lib, ratios, need=("intact",)):
    """Check a TE library against the ratios table its TEs will be drawn by.

    counts: {(class, superfamily): records of the library}; rows: read_ratios rows (a later
    row replaces an earlier one of its family); lib, ratios: the two files, for the message;
    need: the weight columns ('intact', 'frag') insertions will be drawn by.
    Returns None when nothing is amiss, else (fatal, one-line message):
      fatal: no library record is of a family with a row, or none of a family with a
        positive weight in a needed column, so no TE of that kind could be drawn by the
        ratios;
      a warning: some library families have no row while some rows with a positive weight
        have no library record (often the same superfamilies under two names, as Dfam's
        Ty3/Ty1 for Gypsy/Copia). A family left out of the ratios while every positive row
        has a record is a choice (the bundled library and ratios), not a warning.
    """
    weights = {}
    for r in rows:
        weights[r.family] = {"intact": r.intact or 0, "frag": r.frag or 0}
    total = sum(counts.values())
    if not total:
        return None
    unlisted = {f: n for f, n in counts.items() if f not in weights}

    def label(f):
        return f"{f[0]}/{f[1]}"

    # rows of the classes the unlisted superfamilies belong to first: the likely renames
    classes = {f[0] for f in unlisted}
    empty = sorted((f for f, w in weights.items() if f not in counts and max(w.values()) > 0),
                   key=lambda f: (f[0] not in classes, label(f)))

    def listing(keys, n=None, show=6):
        """keys in the order given (n: their counts), the first `show` of them."""
        text = ", ".join(label(f) + (f" ({n[f]:,})" if n else "") for f in keys[:show])
        return text + (f" and {len(keys) - show} more" if len(keys) > show else "")

    by_label = sorted(unlisted, key=label)

    renames = [f"{old} to {new}" for old, new in DFAM_RENAMES.items()
               if any(f[1] == old and (f[0], new) in empty for f in unlisted)]
    rows_for = f"give -r a ratios file with rows for {listing(by_label)}"
    rename = (f"rename {' and '.join(renames)} in the library headers" if renames else
              "rename them in the library headers to superfamilies it lists")
    n_unlisted = sum(unlisted.values())
    if n_unlisted == total:
        return True, (f"Error: none of the {total:,} sequences of the TE library {lib} is of a "
                      f"superfamily with a row in the ratios file {ratios} (the library has "
                      f"{listing(by_label, unlisted)}), so PrinTE cannot choose any to insert: "
                      f"{rename}, or {rows_for}.")
    for col in need:
        if not any(w[col] > 0 for f, w in weights.items() if f in counts):
            what = "intact" if col == "intact" else "fragmented"
            have = sorted((f for f in weights if f in counts), key=label)
            return True, (f"Error: every superfamily of the TE library {lib} that has a row in "
                          f"the ratios file {ratios} ({listing(have)}) has {what} weight 0 "
                          f"there, so no {what} TE can be inserted: give some of them a positive "
                          f"{what} weight, or give -r a ratios file that does.")
    if unlisted and empty:
        if not renames:
            rename = ("if they are the same superfamilies under other names, rename them in "
                      "the library headers")
        many = n_unlisted != 1
        return False, (f"Warning: {n_unlisted:,} of the {total:,} sequences of the TE library "
                       f"{lib} {'are of superfamilies' if many else 'is of a superfamily'} with "
                       f"no row in the ratios file {ratios}, so {'they are' if many else 'it is'} "
                       f"never inserted: {listing(by_label, unlisted)}. The ratios rows "
                       f"{listing(empty)} have no sequence in the library: {rename}, or "
                       f"{rows_for}.")
    return None


def parse_family(feature_id):
    """(class, superfamily) of a feature ID or library header, as te_classify reads it:
    'name#CLASS/SUPER' with any third level ('DNA/DTC/CACTA' -> ('DNA', 'DTC')) and the
    ~LTRlen, _FRAG, _SOLO and ';' tags ignored. ('unknown', 'unknown') when there is none
    (genes)."""
    return _tc.parse_name(feature_id).family or ("unknown", "unknown")


def write_debt(path, tally):
    """Write {(class,superfamily): count} as 'class\\tsuperfamily\\tcount'.

    Always (re)creates the file, truncating. Only counts > 0 are written;
    an all-zero/empty tally yields a valid empty file. Raises OSError if
    *path* is not writable (fail-fast; callers handle).
    """
    with open(path, "w") as fh:
        for (cls, sf), cnt in sorted(tally.items()):
            if cnt > 0:
                fh.write(f"{cls}\t{sf}\t{int(cnt)}\n")


def read_debt(path):
    """Parse a debt file into {(class,superfamily): count}.

    Missing file => {}. Malformed lines (wrong arity / non-int count) are
    skipped silently.
    """
    result = {}
    if not path or not os.path.exists(path):
        return result
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split("\t")
            if len(parts) != 3:
                continue
            try:
                cnt = int(parts[2])
            except ValueError:
                continue
            if cnt > 0:
                result[(parts[0], parts[1])] = cnt
    return result


# --------------------------------------------------------------------------------------
# TSD lengths
# --------------------------------------------------------------------------------------

# (low, high): the TSD length is drawn uniformly from low..high (inclusive)
_FIXED5, _HELITRON = (5, 5), (0, 0)
_L1, _CACTA, _HAT, _MULE, _TOURIST = (5, 20), (2, 4), (5, 8), (8, 9), (2, 10)
_UNKNOWN_TIR = (2, 10)

TSD_RULES = {
    ("ltr", "copia"): _FIXED5, ("ltr", "gypsy"): _FIXED5, ("ltr", "solo"): _FIXED5,
    ("ltr", "ty3"): _FIXED5, ("ltr", "unknown"): _FIXED5, ("ltr", "crm"): _FIXED5,
    ("ltr", "trim"): _FIXED5,
    ("dna", "harbinger"): (3, 3), ("dna", "mariner"): (2, 2),
    ("dnaauto", "helitron"): _HELITRON, ("dna", "helitron"): _HELITRON,
    ("dnanona", "helitron"): _HELITRON,
    ("mite", "stow"): _TOURIST, ("mite", "tourist"): _TOURIST,
    ("sine", "trna"): _L1, ("sine", "unknown"): _L1,
    ("line", "l1"): _L1, ("line", "unknown"): _L1, ("line", "rte"): _L1,
    ("dnaauto", "cacta"): _CACTA, ("dna", "cacta"): _CACTA, ("dnanona", "cacta"): _CACTA,
    ("dna", "hat"): _HAT, ("dnanona", "hat"): _HAT, ("dnaauto", "hat"): _HAT,
    ("dnaauto", "mudr"): _MULE, ("dnanona", "mule"): _MULE, ("dna", "mudr"): _MULE,
    ("dnaauto", "mule"): _MULE, ("dna", "mutator"): _MULE,
    ("dna", "dta"): _HAT, ("mite", "dta"): _HAT,
    ("dna", "dtc"): _CACTA, ("mite", "dtc"): _CACTA,
    ("dna", "dth"): _TOURIST, ("mite", "dth"): _TOURIST,
    ("dna", "dtm"): _MULE, ("mite", "dtm"): _MULE,
    ("dna", "dtt"): _TOURIST, ("mite", "dtt"): _TOURIST,
    ("dnaauto", "cactg"): _CACTA, ("dnanona", "cactg"): _CACTA,
    ("dnaauto", "mle"): _TOURIST, ("dnanona", "mle"): _TOURIST,
    ("dnanona", "muletir"): _MULE,
    ("dnanona", "tourist"): _TOURIST, ("dna", "tc1_mariner"): _TOURIST,
    ("dnaauto", "pile"): _UNKNOWN_TIR, ("dnaauto", "pole"): _UNKNOWN_TIR,
    ("dnanona", "pile"): _UNKNOWN_TIR, ("dnanona", "pole"): _UNKNOWN_TIR,
    ("dnanona", "unknown"): _UNKNOWN_TIR, ("dna", "unknown"): _UNKNOWN_TIR,
}
DEFAULT_TSD = 5


def _rule(family):
    cls, sf = family
    return TSD_RULES.get(((cls or "").strip().lower(), (sf or "").strip().lower()))


def has_tsd_rule(family):
    """Whether the TSD table knows this (class, superfamily) (any case)."""
    return _rule(family) is not None


def tsd_length(family, rand):
    """TSD length for a (class, superfamily): fixed, or drawn with rand.randint over the
    family's range; DEFAULT_TSD for a family the table does not know."""
    rule = _rule(family)
    if rule is None:
        return DEFAULT_TSD
    lo, hi = rule
    return lo if lo == hi else rand.randint(lo, hi)


# --------------------------------------------------------------------------------------
# Sequences
# --------------------------------------------------------------------------------------

_COMPLEMENT = str.maketrans("ACGTRYKMSWBDHVNacgtrykmswbdhvn", "TGCAYRMKSWVHDBNtgcayrmkswvhdbn")


_NOT_DNA = re.compile(r"[^ACGTRYKMSWBDHVN]")


def dna_only(seq):
    """(seq, n): an uppercase sequence with each of its n letters that are not DNA (ACGT, N or
    an IUPAC ambiguity code), such as a masking X, replaced by N. Libraries carry a few, and
    a genome holding them stops tools such as genometools (LTR_peel) on those regions."""
    return _NOT_DNA.subn("N", seq)


def not_dna_warning(path, n):
    """The stderr line for n letters of `path` read as N (none when n is 0)."""
    if n:
        print(f"warning: {path}: {n} letter(s) that are not DNA (e.g. X) read as N",
              file=sys.stderr)


def reverse_complement(seq):
    """Reverse complement, IUPAC ambiguity codes included (R<->Y, K<->M, B<->V, D<->H;
    S, W and N are their own complements). Other characters are kept."""
    return seq.translate(_COMPLEMENT)[::-1]
