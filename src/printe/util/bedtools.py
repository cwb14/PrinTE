#!/usr/bin/env python3
"""
printe-benchmark: overlap stats between SCN/PASS calls and a BED of truth features.

PASS (chr:start..end) and SCN coordinates are 1-based closed; BED is 0-based
half-open. Calls are converted to BED coordinates before comparison. Either file may be
gzipped, whatever its name.

Usage:
    printe-benchmark -pass_scn infile.[pass.list|scn] -bed infile.bed -r 0.9 [-print overlapping]
"""
import argparse
import bisect
import gzip
import signal
import sys
import zlib
from collections import defaultdict

from .. import te_classify as tc


def _parse_pass_line(raw, s):
    """One PASS line, "chrom:start..end" (or "chrom:start-end"), 1-based closed.

    Returns (chrom, start, end, raw) with 0-based half-open coordinates, or
    None if the line is not a PASS record.
    """
    loc = s.split()[0]
    if ':' not in loc:
        return None
    chrom, coords = loc.split(':', 1)
    # Strip annotation suffix (e.g. #LTR/Gypsy/Selgy)
    if '#' in coords:
        coords = coords[:coords.index('#')]
    if '..' in coords:
        start_str, end_str = coords.split('..', 1)
    elif '-' in coords:
        start_str, end_str = coords.split('-', 1)
    else:
        return None
    try:
        start = int(start_str)
        end = int(end_str)
    except ValueError:
        return None
    if start > end:
        start, end = end, start
    return (chrom, start - 1, end, raw)


def _parse_scn_line(raw, s):
    """One SCN line (12+ columns, start end ... seqid), 1-based closed.

    Returns (chrom, start, end, raw) with 0-based half-open coordinates, or
    None if the line is not an SCN record.
    """
    parts = s.split()
    if len(parts) < 12:
        return None
    try:
        start = int(parts[0])
        end = int(parts[1])
    except ValueError:
        return None
    if start > end:
        start, end = end, start
    return (parts[-1], start - 1, end, raw)


def parse_pass_scn(path):
    """Read a PASS list or SCN file into 0-based half-open (chrom, start, end, raw).

    PASS ("chrom:start..end") and SCN coordinates are 1-based closed, so the
    start is shifted by one to match the 0-based BED. The format is taken from
    the first record. Comment lines and a BED's track and browser lines are skipped.
    Exits with a message if the file cannot be read, is an SCN with fewer than 12
    columns, or holds no record.
    """
    entries = []
    skipped = 0
    parser = None
    for n, line in enumerate(_lines(path), 1):
        raw = line.rstrip("\n")
        s = line.strip()
        if not s or s.startswith("#") or s.split()[0] in ("track", "browser"):
            continue
        if parser is None:
            tok = s.split()[0]
            is_pass = (':' in tok) and ('..' in tok or '-' in tok)
            if not is_pass and len(s.split()) < 12:
                sys.exit(f"Error: {path} line {n} is neither a PASS call, whose first column "
                         f"is chrom:start..end, nor an SCN record (12 or more columns: "
                         f"start end ... seqid). It reads: {s[:100]}")
            parser = _parse_pass_line if is_pass else _parse_scn_line
        parsed = parser(raw, s)
        if parsed:
            entries.append(parsed)
        else:
            skipped += 1
    if skipped:
        print(f"Warning: skipped {skipped} unparseable line(s) in {path}", file=sys.stderr)
    if not entries:
        sys.exit(f"Error: no PASS/SCN records found in {path}")
    return entries


def _unreadable(path, e):
    """Exit naming a file that is not plain text or gzip, or cannot be read or decompressed."""
    if isinstance(e, UnicodeDecodeError):
        sys.exit(f"Error: {path} is neither plain text nor gzip ({e.reason}); give the file "
                 f"itself, as text or gzipped text.")
    if isinstance(e, (EOFError, zlib.error, gzip.BadGzipFile)):
        sys.exit(f"Error: {path}: cannot decompress it ({e}).")
    sys.exit(f"Error: cannot read {path}: {e.strerror or e}")


def _lines(path):
    """The lines of a plain or gzipped text file (told apart by its first bytes); exits with a
    message naming the file when it cannot be opened, read or decompressed."""
    try:
        f = tc.open_text(path)
    except OSError as e:
        _unreadable(path, e)
    with f:
        try:
            yield from f
        except (OSError, EOFError, zlib.error, UnicodeDecodeError) as e:
            _unreadable(path, e)


def parse_bed(path):
    """Read a BED file (0-based half-open, plain or gzipped) into (chrom, start, end, raw)
    tuples."""
    entries = []
    for line in _lines(path):
        raw = line.rstrip("\n")
        line = line.strip()
        if not line or line.startswith('#'):
            continue
        parts = line.split('\t')
        if len(parts) < 3:
            continue
        chrom = parts[0]
        try:
            start = int(parts[1])
            end = int(parts[2])
        except ValueError:
            continue
        # normalize coordinates
        if start > end:
            start, end = end, start
        entries.append((chrom, start, end, raw))
    return entries


# --printe-intact: the intact LTR-RTs as printe.te_classify defines them.
def parse_bed_intact(path):
    """Parse a PrinTE BED, returning only its intact LTR-RTs.

    Same (chrom, start, end, raw) tuples as parse_bed(): the features
    printe.te_classify calls INTACT whose TE class is "LTR".
    """
    intact = []
    for f in tc.classify(tc.read_bed(path)):
        if f.category is tc.Category.INTACT and f.parsed.family and f.parsed.family[0] == "LTR":
            raw = "\t".join((f.bed6(), *f.extra))
            intact.append((f.chrom, f.start, f.end, raw))
    return intact


def compute_metrics(overlapped_scn, overlapped_bed, total_scn, total_bed):
    """Precision/recall/F1/FDR from overlap counts.

    Overlaps are not strictly 1:1, so true positives have two values:
    predicted-side (overlapped_scn) and truth-side (overlapped_bed). Precision
    is computed from the predicted side, recall from the truth side. Ratios
    that are undefined (zero denominator) are returned as None.
    """
    fp = total_scn - overlapped_scn
    fn = total_bed - overlapped_bed
    precision = overlapped_scn / total_scn if total_scn > 0 else None
    recall = overlapped_bed / total_bed if total_bed > 0 else None
    if precision is None or recall is None or (precision + recall) == 0:
        f1 = None
    else:
        f1 = 2 * precision * recall / (precision + recall)
    fdr = (1 - precision) if precision is not None else None
    return {
        "tp_pred": overlapped_scn,
        "tp_truth": overlapped_bed,
        "fp": fp,
        "fn": fn,
        "precision": precision,
        "recall": recall,
        "f1": f1,
        "fdr": fdr,
    }


def reciprocal_overlap(a_start, a_end, b_start, b_end):
    """Fractions of interval a and of interval b covered by their overlap (half-open)."""
    overlap_start = max(a_start, b_start)
    overlap_end = min(a_end, b_end)
    overlap_len = max(0, overlap_end - overlap_start)
    if overlap_len <= 0:
        return 0.0, 0.0
    len_a = a_end - a_start
    len_b = b_end - b_start
    return overlap_len / len_a, overlap_len / len_b


def best_matches(calls, truths, r):
    """Credit each call to the truth feature with the best reciprocal overlap.

    calls, truths: (chrom, start, end, raw) tuples, 0-based half-open. A call matches a
    truth on its chromosome when they overlap by at least 1 bp and by at least r of each
    one's length; it goes to the truth with the highest min(fraction of call, fraction of
    truth), the first in start order among equals. Calls are taken per chromosome (in order
    of first appearance), by start.

    Truths are indexed per chromosome by start, with the running maximum of their ends. A
    call is compared only with the truths from the first whose running maximum passes the
    call's start to the last that starts before the call's end: every truth skipped ends at
    or before the call's start, or starts at or after its end, so cannot overlap it.

    Returns (matched call indices, matched truth indices, {truth index: [call indices]}).
    """
    by_chrom = defaultdict(list)
    for idx, (chrom, start, end, _) in enumerate(truths):
        by_chrom[chrom].append((start, end, idx))
    index = {}
    for chrom, rows in by_chrom.items():
        rows.sort(key=lambda x: x[0])
        reach, far = [], None
        for _, end, _ in rows:
            far = end if far is None or end > far else far
            reach.append(far)
        index[chrom] = (rows, [x[0] for x in rows], reach)

    calls_by_chrom = defaultdict(list)
    for idx, (chrom, start, end, _) in enumerate(calls):
        calls_by_chrom[chrom].append((start, end, idx))

    matched_calls, matched_truths = set(), set()
    truth_to_calls = defaultdict(list)
    for chrom, rows in calls_by_chrom.items():
        if chrom not in index:
            continue
        truth_rows, starts, reach = index[chrom]
        for start_s, end_s, idx_call in sorted(rows, key=lambda x: x[0]):
            best_idx, best_score = None, 0.0
            lo = bisect.bisect_right(reach, start_s)     # truths before lo end at or before start_s
            hi = bisect.bisect_left(starts, end_s)       # truths from hi on start at or after end_s
            for k in range(lo, hi):
                start_b, end_b, idx_truth = truth_rows[k]
                ro_call, ro_truth = reciprocal_overlap(start_s, end_s, start_b, end_b)
                if ro_call <= 0 or ro_call < r or ro_truth < r:
                    continue
                score = min(ro_call, ro_truth)
                if score > best_score:
                    best_idx, best_score = idx_truth, score
            if best_idx is not None:
                matched_calls.add(idx_call)
                matched_truths.add(best_idx)
                truth_to_calls[best_idx].append(idx_call)
    return matched_calls, matched_truths, truth_to_calls


def warn_unknown_sequences(calls, truths, calls_path, bed_path):
    """Warn when no call lies on a sequence the answer key names: every call would score as
    false, usually because the tool renamed the sequences (Chr1 for chr1)."""
    known = {t[0] for t in truths}
    if not calls or any(c[0] in known for c in calls):
        return
    def some(names):
        names = sorted(names)
        return ", ".join(names[:3]) + (", ..." if len(names) > 3 else "")
    print(f"Warning: none of the sequence names in {calls_path} ({some({c[0] for c in calls})}) "
          f"appear in {bed_path} ({some(known)}), so every call counts as false. Did your tool "
          "rename the sequences? Rename them back in the calls, then score again.",
          file=sys.stderr)


def main():
    signal.signal(signal.SIGPIPE, signal.SIG_DFL)
    parser = argparse.ArgumentParser(description="Compute overlap stats between SCN/PASS and BED files.")
    parser.add_argument('-pass_scn', required=True,
                        help='Input SCN- or PASS-formatted file. PASS (chr:start..end) and SCN '
                             'coordinates are 1-based closed and are converted to 0-based '
                             'half-open before comparison. An SCN needs at least 12 columns. '
                             'Plain or gzipped.')
    parser.add_argument('-bed', required=True,
                        help='Input BED-formatted file (0-based half-open; plain or gzipped)')
    parser.add_argument('-r', type=float, default=0.0,
                        help='Minimum reciprocal overlap (0-1) of a call and a truth feature; '
                             'at least 1 bp must overlap even at 0 (default: %(default)s). '
                             'A call is credited to the truth feature with the best reciprocal overlap.')
    parser.add_argument('-print', dest='print_mode', choices=['overlapping', 'unique-input', 'unique-bed'],
                        help='Also list matched pairs (overlapping), the false calls as given '
                             '(unique-input) or the missed truth lines as BED (unique-bed). The two '
                             'unique lists go to stdout on their own, ready to save as a file, and '
                             'the summary to stderr.')
    parser.add_argument('--printe-intact', dest='printe_intact', action='store_true',
                        help='Keep only the intact LTR-RTs of the BED (as printe.te_classify defines '
                             'them) before computing overlap. Use when the BED annotates the whole '
                             'genome but the SCN/PASS file holds only intact LTR-RTs, so false '
                             'negatives stay meaningful.')
    args = parser.parse_args()
    if not 0 <= args.r <= 1:
        sys.exit(f"Error: -r is the minimum reciprocal overlap as a fraction from 0 to 1, got "
                 f"{args.r:g}; for 90% write -r 0.9.")
    out = sys.stderr if args.print_mode in ('unique-input', 'unique-bed') else sys.stdout

    def say(text=""):
        print(text, file=out)

    in_entries = parse_pass_scn(args.pass_scn)
    if args.printe_intact:
        try:
            bed_entries = parse_bed_intact(args.bed)
        except tc.BedFormatError as e:
            sys.exit(f"Error: {e}")
        except (OSError, EOFError, zlib.error, UnicodeDecodeError) as e:
            _unreadable(args.bed, e)
        say(f"Subset BED via --printe-intact: {len(bed_entries)} intact LTR-RT entries")
    else:
        bed_entries = parse_bed(args.bed)
    if not bed_entries:
        sys.exit(f"Error: no usable records found in {args.bed}")
    scn_entries = in_entries
    warn_unknown_sequences(scn_entries, bed_entries, args.pass_scn, args.bed)

    matched_scn, matched_bed, bed_to_scn = best_matches(scn_entries, bed_entries, args.r)

    total_scn = len(scn_entries)
    total_bed = len(bed_entries)
    overlapped_scn = len(matched_scn)
    overlapped_bed = len(matched_bed)
    unique_scn = total_scn - overlapped_scn
    unique_bed = total_bed - overlapped_bed

    # Summary stats. The two overlap counts differ because matches are not
    # strictly 1:1; they serve as predicted-side and truth-side TP respectively.
    m = compute_metrics(overlapped_scn, overlapped_bed, total_scn, total_bed)

    def fmt(x):
        return f"{x:.4f}" if x is not None else "NA"

    say(f"Overlapping entries: {overlapped_scn} ({overlapped_bed} unique)        [TP: {overlapped_scn} predicted-side / {overlapped_bed} truth-side]")
    say(f"Entries unique to SCN/PASS file: {unique_scn}        [FP]")
    say(f"Entries unique to BED file: {unique_bed}        [FN]")
    say()
    say(f"Precision = {fmt(m['precision'])}   (TP_pred {overlapped_scn} / predictions {total_scn})")
    say(f"Recall    = {fmt(m['recall'])}   (TP_truth {overlapped_bed} / truths {total_bed})   [= sensitivity]")
    say(f"F1        = {fmt(m['f1'])}")
    say(f"FDR       = {fmt(m['fdr'])}   (1 - precision)")

    # Optional detailed printing
    if args.print_mode == 'overlapping':
        for idx_bed in sorted(bed_to_scn):
            print('--')
            print(f"bed: {bed_entries[idx_bed][3]}")
            for idx_scn in bed_to_scn[idx_bed]:
                print(f"in: {scn_entries[idx_scn][3]}")
    elif args.print_mode == 'unique-input':
        for idx in sorted(set(range(total_scn)) - matched_scn):
            print(scn_entries[idx][3])
    elif args.print_mode == 'unique-bed':
        for idx in sorted(set(range(total_bed)) - matched_bed):
            print(bed_entries[idx][3])

if __name__ == '__main__':
    main()
