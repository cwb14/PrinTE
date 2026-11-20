#!/usr/bin/env python3
"""
Merge LTR retrotransposon parts in a RepeatMasker-style FASTA library.

- Headers look like: >[name]#[class]/[superfamily]
- For class == "LTR", sequences may be split into:
    * LTR parts: name ends in _LTR or -LTR (e.g. ATCOPIA67_LTR)
    * Internal parts: name ends in _I, -I, _INT or -INT (e.g. ATCOPIA67_I)
  The name before the marker is identical between a pair. A capital I anywhere
  else in a name (ATCOPIA67) is part of the name, not a marker.
- Non-LTR classes pass through unchanged.
- LTRs without a matching internal are assumed intact and pass through unchanged.
- Internals without a matching LTR are, by default, passed through unchanged
  (use --drop-unmatched-internal to drop them).
- When an internal pairs with multiple LTRs, produce one intact element per LTR,
  appending _1, _2, ... to the base name.
- No name (the header's first word) is written twice: a whole record (one that is
  not an LTR part) wins over parts that would merge into its name, and the merged
  copy is not written; otherwise the first record of a name wins. Each record left
  out is named in a warning.

Messages about merges and pass-throughs are printed to stderr.
FASTA output is written to stdout (or to --out).

Usage:
    merge_ltr_parts.py --in mylib.fasta > merged.fasta
    merge_ltr_parts.py -i mylib.fasta -o merged.fasta --drop-unmatched-internal
"""
import argparse
import re
import sys
from collections import OrderedDict


def parse_fasta(handle):
    header = None
    seq_lines = []
    for raw in handle:
        line = raw.rstrip('\n')
        if not line:
            continue
        if line.startswith('>'):
            if header is not None:
                yield header[1:], ''.join(seq_lines)
            header = line
            seq_lines = []
        else:
            seq_lines.append(line.strip())
    if header is not None:
        yield header[1:], ''.join(seq_lines)

def parse_header_id(id_str):
    tok = id_str.strip().split()[0]
    if '#' in tok:
        name, rest = tok.split('#',1)
        if '/' in rest:
            cl, superfam = rest.split('/',1)
        else:
            cl, superfam = rest, None
    else:
        name, cl, superfam = tok, None, None
    return tok, name, cl, superfam

# A part marker is a suffix set off from the family name by "_" or "-":
# _LTR / -LTR for the long terminal repeat, _I / -I / _INT / -INT for the
# internal region. LTR and INT are accepted in either case (Repbase and Dfam
# write both); a bare I inside a name (ATCOPIA67, Gypsy-I3) is never a marker.
PART_MARKER = re.compile(r'^(?P<base>.+?)[_-](?:(?P<ltr>(?i:ltr))|(?P<internal>(?i:int)|I))$')


def classify_name(name):
    """Return (kind, base) where kind is 'ltr', 'internal' or 'unknown'."""
    m = PART_MARKER.match(name)
    if m:
        return ('ltr' if m.group('ltr') else 'internal'), m.group('base')
    return 'unknown', name

def wrap_seq(seq, width=60):
    return '\n'.join(seq[i:i+width] for i in range(0, len(seq), width))

def merge_ltr_parts(in_handle, out_handle, drop_unmatched_internal=False):
    # First pass: collect entries and group candidates by (base_name, class, superfamily)
    entries = []  # list of dicts
    grouping = OrderedDict()  # key -> {'ltr':[idx], 'internal':[idx]}
    key_order = []
    for header, seq in parse_fasta(in_handle):
        tok, name, cl, superfam = parse_header_id(header)
        seg_type = None
        base = None
        if cl == 'LTR':
            seg_type, base = classify_name(name)
        entry = {
            'orig_header': header,
            'tok': tok,
            'name': name,
            'class': cl,
            'superfam': superfam,
            'segment_type': seg_type,
            'base_name': base,
            'seq': seq
        }
        entries.append(entry)
        if cl == 'LTR' and seg_type in ('ltr','internal'):
            key = (base, cl, superfam)
            if key not in grouping:
                grouping[key] = {'ltr': [], 'internal': []}
                key_order.append(key)
            grouping[key][seg_type].append(len(entries)-1)

    consumed = set()
    for key in key_order:
        if grouping[key]['ltr'] and grouping[key]['internal']:
            consumed.update(grouping[key]['ltr'] + grouping[key]['internal'])
    # Names of the whole records: they win over a merged copy of the same name
    whole = {e['tok'] for i, e in enumerate(entries)
             if i not in consumed and e['segment_type'] not in ('ltr', 'internal')}
    written = set()

    def write(tok, header, seq):
        written.add(tok)
        out_handle.write(f">{header}\n{wrap_seq(seq)}\n")

    # Merge pairs
    for key in key_order:
        base, cl, superfam = key
        ltr_idxs = grouping[key]['ltr']
        int_idxs = grouping[key]['internal']
        if not ltr_idxs or not int_idxs:
            continue
        total_pairs = len(ltr_idxs) * len(int_idxs)
        pair_count = 0
        for i_idx in int_idxs:
            for l_idx in ltr_idxs:
                pair_count += 1
                newname = base if total_pairs == 1 else f"{base}_{pair_count}"
                new_header = f"{newname}#{cl}/{superfam}"
                ltr = entries[l_idx]
                inte = entries[i_idx]
                if new_header in whole or new_header in written:
                    what = ("is a whole record in the input; kept the whole record and"
                            if new_header in whole else "is a name already written;")
                    print(f"Warning: >{inte['tok']} and >{ltr['tok']} would merge into "
                          f">{new_header}, which {what} wrote no merged copy.", file=sys.stderr)
                    continue
                print(f">{inte['tok']} and >{ltr['tok']} appear paired. Merging to >{new_header}.",
                      file=sys.stderr)
                write(new_header, new_header, ltr['seq'] + inte['seq'] + ltr['seq'])

    # Pass-through for everything else
    for idx, e in enumerate(entries):
        if idx in consumed:
            continue
        if e['tok'] in written and not (e['segment_type'] == 'internal' and drop_unmatched_internal):
            print(f"Warning: >{e['tok']}: a name already written; skipped this record.",
                  file=sys.stderr)
            continue
        if e['class'] != 'LTR':
            # Non-LTR classes pass through unchanged (silent)
            write(e['tok'], e['orig_header'], e['seq'])
            continue
        # LTR class
        if e['segment_type'] == 'ltr':
            print(f">{e['tok']} has no matching internal. Passing through unmodified.", file=sys.stderr)
            write(e['tok'], e['orig_header'], e['seq'])
        elif e['segment_type'] == 'unknown':
            print(f">{e['tok']} appears intact or not partitioned. Passing through unmodified.", file=sys.stderr)
            write(e['tok'], e['orig_header'], e['seq'])
        elif e['segment_type'] == 'internal':
            if drop_unmatched_internal:
                print(f">{e['tok']} is an internal with no matching LTR. Dropping (omit --drop-unmatched-internal to keep it).",
                      file=sys.stderr)
            else:
                print(f">{e['tok']} is an internal with no matching LTR. Passing through unmodified.",
                      file=sys.stderr)
                write(e['tok'], e['orig_header'], e['seq'])
        else:
            write(e['tok'], e['orig_header'], e['seq'])

def main():
    ap = argparse.ArgumentParser(description="Merge LTR internal/LTR parts into intact elements in a RepeatMasker-style FASTA. "
                                             "No name is written twice: a whole record wins over parts that would merge "
                                             "into its name, and otherwise the first record of a name wins (warnings on stderr).")
    ap.add_argument('-i','--in', dest='inp', required=True, help="Input FASTA (use '-' for stdin)")
    ap.add_argument('-o','--out', dest='out', default='-', help="Output FASTA (default: stdout)")
    ap.add_argument('--drop-unmatched-internal', action='store_true',
                    help="Drop internal-only sequences that have no matching LTR (default: keep them).")
    args = ap.parse_args()

    in_handle = sys.stdin if args.inp == '-' else open(args.inp)
    out_handle = sys.stdout if args.out == '-' else open(args.out, 'w')

    try:
        merge_ltr_parts(in_handle, out_handle, drop_unmatched_internal=args.drop_unmatched_internal)
    finally:
        if in_handle is not sys.stdin:
            in_handle.close()
        if out_handle is not sys.stdout:
            out_handle.close()

if __name__ == '__main__':
    main()
