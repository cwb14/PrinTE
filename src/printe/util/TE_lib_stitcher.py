#!/usr/bin/env python3
import argparse
import re
import sys

from printe.util.merge_ltr_parts import classify_name

### LTR-RTs are fragmented into "LTR" and "Internal" in many DB downloads. This script is to stitch LTR pieces into intact LTR-RTs.
###
### Parts are recognized by a suffix set off by "_" or "-": _LTR/-LTR for the LTR,
### _I/-I/_INT/-INT for the internal region. A part pairs with the part of the other
### kind that has the same name before the marker and the same text after '#'. Unpaired
### parts are reported on stderr and passed through. merge_ltr_parts.py uses the same
### markers and also lets one internal pair with several LTRs.
### The output never holds two records of one name (the header's first word): a whole
### record wins over parts that would stitch into its name, and otherwise the first record
### of a name wins. Each record left out is named in a warning. A marker glued to the name
### (ATCOPIA67LTR and ATCOPIA67I, from headers squeezed by an older recipe) is not read as
### one: such records pass through unstitched, with one warning that counts them.

### Download Repeat library.
### Merge repeats from all species
# cat RepBase*fasta/*ref > all.fa

### There are a few duplicates (same header & same sequence). Remove duplicates and call it 'all.remove_dups.fa'.
### Keep the "_" or "-" in front of the LTR / I / INT marker: it is what identifies a part.
# cp all.remove_dups.fa all.remove_dups.squeezed_headers.fa

### This script produces 'all.remove_dups.squeezed_headers.stitched.ltr.fa', where LTR-RT fragments (internal and LTR) are stitched to intact LTR-RTs.
### Non-LTRs and unpaired LTR fragments pass through the script unmodified.
### Extract LTR-RTs and remaining fragments.
# awk '/^>/ {p = tolower($0) ~ /copia|gypsy|ltr|ty3|ty1/} p' all.remove_dups.squeezed_headers.stitched.fa > all.remove_dups.squeezed_headers.stitched.ltr.fa

### Make multi-line fasta single-line | add "_LTR" suffix to header.
# cat all.remove_dups.squeezed_headers.stitched.ltr.fa | awk '/^>/ {printf("\n%s\n",$0);next; } { printf("%s",$0);}  END {printf("\n");}' | awk '/^>/ {$0=$0"_LTR"} {print}' > all.remove_dups.squeezed_headers.stitched.ltr.clean.fa

### There are still many LTR-RT fragments in the db that were not paired using the regex below.
### Use 'seq_divergence.py' to find them.
# python -m printe.seq_divergence -i all.remove_dups.squeezed_headers.stitched.ltr.clean.fa -o all.remove_dups.squeezed_headers.stitched.ltr.fa.clean.tsv -t 100 --min_align 50 --max_off 20 --miu 3e-8 --blast_outfmt '6 qseqid sseqid sstart send slen qstart qend qlen length nident btop'
### The output TSV contains IDs for the varifiably intact ones. I can use these IDs to purge fragments (IDs absent from TSV).


def parse_fasta(stream):
    """Yield (header, sequence) pairs (header without the leading '>')."""
    header = None
    seq_parts = []
    for line in stream:
        line = line.rstrip("\n")
        if line.startswith(">"):
            if header is not None:
                yield header, "".join(seq_parts)
            header = line[1:]
            seq_parts = []
        else:
            seq_parts.append(line)
    if header is not None:
        yield header, "".join(seq_parts)

def ident(hdr):
    """A record's name: the header's first word."""
    return hdr.split()[0] if hdr.split() else hdr


# A part marker glued to the name, with no "_" or "-" before it (ATCOPIA67LTR, ATCOPIA67I)
GLUED_MARKER = re.compile(r'^(?P<base>.*[^_-])(?:(?P<ltr>(?i:ltr))|(?P<internal>(?i:int)|I))$')


def glued_parts(records):
    """Records that are not parts but whose name ends in a glued LTR marker and a glued
    internal marker of one name (with the same text after '#'): parts whose marker is not
    set off by "_" or "-", which are passed through unstitched."""
    kinds = {}
    for hdr, _ in records:
        tok = ident(hdr)
        name, sep, rest = tok.partition("#")
        m = GLUED_MARKER.match(name)
        if m and classify_name(name)[0] == "unknown":
            kind = "ltr" if m.group("ltr") else "internal"
            kinds.setdefault((m.group("base"), sep + rest), {"ltr": [], "internal": []})[kind].append(tok)
    return [tok for k in kinds.values() if k["ltr"] and k["internal"]
            for tok in k["ltr"] + k["internal"]]


def main():
    parser = argparse.ArgumentParser(
        description="Merge LTR + internal parts into intact LTR-RTs. A part is a name "
                    "ending in _LTR/-LTR (LTR) or _I/-I/_INT/-INT (internal); the name "
                    "before the marker and the text after '#' must match. No name is written "
                    "twice: a whole record wins over parts that would stitch into its name, "
                    "and otherwise the first record of a name wins (warnings on stderr)."
    )
    parser.add_argument("infile", help="Input multi-FASTA")
    parser.add_argument("-o", "--output", help="Write merged FASTA here (default: stdout)")
    args = parser.parse_args()

    outfh = open(args.output, "w") if args.output else sys.stdout

    # Bucket every record by (name without marker, text after '#'), keeping first-seen
    # order. A record that is not a part (kind "unknown") is its own name, so it shares the
    # bucket of the element its name would be stitched into.
    records = list(parse_fasta(open(args.infile)))
    buckets = {}
    for hdr, seq in records:
        name, sep, rest = ident(hdr).partition("#")
        kind, base = classify_name(name)
        parts = buckets.setdefault((base, sep + rest), {"ltr": [], "internal": [], "unknown": []})
        parts[kind].append((hdr, seq))

    written = set()

    def write(hdr, seq):
        written.add(ident(hdr))
        print(f">{hdr}", file=outfh)
        print(seq, file=outfh)

    def skip_if_written(hdr):
        if ident(hdr) in written:
            print(f"Warning: {hdr}: a name already written; skipped this record", file=sys.stderr)
            return True
        return False

    for (base, rest), parts in buckets.items():
        for hdr, seq in parts["unknown"]:
            if not skip_if_written(hdr):
                write(hdr, seq)
        n_pairs = min(len(parts["ltr"]), len(parts["internal"]))
        for i in range(n_pairs):
            ltr_hdr, ltr_seq = parts["ltr"][i]
            int_hdr, int_seq = parts["internal"][i]
            intact_hdr = base + rest
            if intact_hdr in written:
                what = ("which is already a whole record; kept the whole record and"
                        if parts["unknown"] else "a name already written;")
                print(f"Warning: LTR {ltr_hdr} and internal {int_hdr} would stitch into "
                      f"{intact_hdr}, {what} wrote no stitched copy", file=sys.stderr)
                continue
            write(intact_hdr, ltr_seq + int_seq + ltr_seq)
            print(f"LTR {ltr_hdr} merge with internal {int_hdr} to form {intact_hdr}",
                  file=sys.stderr)
        for kind, label in (("ltr", "LTR part"), ("internal", "internal part")):
            for hdr, seq in parts[kind][n_pairs:]:
                if not skip_if_written(hdr):
                    print(f"Warning: unpaired {label} {hdr}; passed through unmodified",
                          file=sys.stderr)
                    write(hdr, seq)

    glued = glued_parts(records)
    if glued:
        print(f"Warning: {len(glued)} records (e.g. {glued[0]}) end in an LTR or internal marker "
              "that is not set off by '_' or '-', as in headers squeezed by an older recipe; "
              "they were passed through unstitched. Put '_' or '-' before the marker to stitch "
              "them.", file=sys.stderr)

    if args.output:
        outfh.close()

if __name__ == "__main__":
    main()
