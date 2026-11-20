#!/usr/bin/env python3
import argparse
import re
import sys

from printe.util.merge_ltr_parts import classify_name

HELP_DETAIL = """
Columns in the output BED:
  1. Chromosome            from GFF column 1
  2. Start                 GFF column 4 minus 1 (GFF is 1-based closed, BED 0-based half-open)
  3. End                   from GFF column 5 (unchanged)
  4. Feature ID            the GFF 'Name' attribute up to the first '_', then:
                             '_FRAG' before the '#' when Integrity != 1.0, or when the
                               record is an LTR-RT part (below)
                             '#<Classification>' from the GFF
                             '~LTRlen:<N>' on whole LTR-RTs whose family is in --lib
                             ';CUT_BY:<base>#<class>'   when Cut_by= is present
                             ';NESTED_IN:<base>#<class>' when Nest_in= is present
  5. TSD                   TSD_5 if set and not 'None', else TSD_3, else NA
  6. Strand                from GFF column 7
  7. eid                   element ID e0.<K>, shared by the pieces of one TE (TE<n>_1, TE<n>_2 ...);
                           K = order of each element's first piece on its chromosome. Written only
                           when the GFF Names identify elements (TE<n>, no repeated name);
                           otherwise the BED has 6 columns and PrinTE assigns IDs when it reads it.

A record whose strand is not + or -, or whose start is not 1 <= start <= end, stops the
conversion with an error naming the file and line; nothing is written.

LTR retrotransposons only transpose and form solo LTRs when their feature ID
carries ~LTRlen:<N>. Give --lib the library PrinTE processed (lib_clean.fa) and
each whole LTR-RT takes the ~LTRlen of the library entry for its family (the ID's
text before '#'; for an ID without '#', the Name up to the first '_').

An LTR-RT record whose family name ends in a part marker set off by '_' or '-'
(_LTR/-LTR, _I/-I, _INT/-INT, as merge_ltr_parts and TE_lib_stitcher read them; for an
ID without '#', the whole Name is read) holds an LTR only or an internal region only.
It is not a whole LTR-RT: it is marked _FRAG and gets no ~LTRlen, so PrinTE never reads
it as intact, turns it into a solo LTR or copies it into the library. One warning
counts these records.

example:
  python -m printe.util.gff_to_bed TEgenomeSimulator.gff TEgenomeSimulator.bed --lib lib_clean.fa
"""


def extract_id_parts(id_val):
    """ Extracts base ID before '_TE0' and the TE number. """
    if '_TE' in id_val:
        parts = id_val.split('_TE')
        base_id = parts[0]
        match = re.search(r'^(0\d+)', parts[1])
        if match:
            te_id = "TE" + match.group(1)
        else:
            te_id = "TE" + parts[1].split('_')[0]
        return base_id, te_id
    else:
        return id_val, None

def read_ltr_lengths(lib_path):
    """Map family name (header text before '#') to its first ~LTRlen value."""
    lengths = {}
    try:
        fh = open(lib_path)
    except OSError as e:
        sys.exit(f"Error: cannot read --lib {lib_path}: {e.strerror}")
    with fh:
        for line in fh:
            if not line.startswith('>'):
                continue
            header = line[1:].strip().split()[0] if line[1:].strip() else ""
            family = header.split('#', 1)[0]
            m = re.search(r'~LTRlen:(\d+)', header)
            if family and m and family not in lengths:
                lengths[family] = m.group(1)
    return lengths


# TEgenomeSimulator names a TE TE<number> (nested insertions TEn<number>); the pieces of
# a TE split by a nested insertion are TE<number>_1, TE<number>_2, ...
ELEMENT_NAME = re.compile(r'(TEn?\d+)(?:_(\d+))?')


def assign_eids(rows):
    """Element IDs e0.<K> for rows (chrom, start0, fields, (base, piece) or None).

    Pieces of one element (same chromosome and base name) share an ID; K is the
    coordinate order of each element's first piece on its chromosome. Returns a
    list of "" (legacy 6-column BED) unless every row has an element name and no
    name is ambiguous: an unsuffixed name used twice, or used together with
    suffixed pieces, could be separate elements.
    """
    if not rows or any(r[3] is None for r in rows):
        return [""] * len(rows)
    seen = {}
    for _, _, _, (base, piece) in rows:
        pieces = seen.setdefault(base, [])
        if piece is None and pieces or None in pieces or piece in pieces:
            return [""] * len(rows)
        pieces.append(piece)
    first = {}
    for i, (chrom, start, _, (base, _)) in enumerate(rows):
        key = (chrom, base)
        if key not in first or (start, i) < first[key]:
            first[key] = (start, i)
    k_of = {}
    per_chrom = {}
    for (chrom, base), _pos in sorted(first.items(), key=lambda kv: (kv[0][0], kv[1])):
        k_of[(chrom, base)] = per_chrom.get(chrom, 0)
        per_chrom[chrom] = per_chrom.get(chrom, 0) + 1
    return [f"e0.{k_of[(r[0], r[3][0])]}" for r in rows]


def parse_attributes(attr_str):
    """ Parses GFF attribute column into a dictionary. """
    attrs = {}
    for attr in attr_str.strip().split(';'):
        if '=' in attr:
            key, value = attr.split('=', 1)
            attrs[key] = value
        elif ':' in attr:
            key, value = attr.split(':', 1)
            attrs[key] = value
    return attrs

def main():
    parser = argparse.ArgumentParser(
        description="Convert a TEgenomeSimulator GFF3 into PrinTE BED.",
        epilog=HELP_DETAIL,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument("gff", help="Input GFF3 from TEgenomeSimulator")
    parser.add_argument("bed", help="Output PrinTE-format BED")
    parser.add_argument("--lib", help="PrinTE-processed library (lib_clean.fa); copies each "
                                      "family's ~LTRlen onto imported LTR-RT feature IDs")
    args = parser.parse_args()
    gff_file = args.gff
    bed_file = args.bed
    
    ltr_lengths = read_ltr_lengths(args.lib) if args.lib else None
    ltr_features = 0               # whole LTR-RTs
    part_records = []              # LTR-RT records of an LTR-only or internal-only part
    missing_families = {}

    # First pass: build a mapping of TE IDs to Name-based classification
    te_mapping = {}
    with open(gff_file) as f:
        for line in f:
            if line.startswith('#') or line.strip() == "":
                continue
            parts = line.strip().split('\t')
            if len(parts) < 9:
                continue
            attr_dict = parse_attributes(parts[8])
            if "ID" in attr_dict:
                id_full = attr_dict["ID"]
                _, te_id = extract_id_parts(id_full)
                if te_id:
                    # Use the GFF 'Name' attribute for mapping
                    name_val = attr_dict.get("Name")
                    if name_val:
                        name_base = name_val.split('_')[0]
                    else:
                        name_base = id_full.split('#')[0]
                    classification = attr_dict.get("Classification", "")
                    # Map TE ID to Name-based base and classification
                    te_mapping[te_id] = f"{name_base}#{classification}"

    # Second pass: process GFF lines and write to BED
    rows = []  # (chrom, start0, fields, element key or None)
    with open(gff_file) as fin:
        for lineno, line in enumerate(fin, 1):
            if line.startswith('#') or line.strip() == "":
                continue
            parts = line.strip().split('\t')
            if len(parts) < 9:
                continue
            
            chrom = parts[0]
            try:
                gff_start, gff_end = int(parts[3]), int(parts[4])
            except ValueError:
                print(f"Warning: skipping line with non-integer coordinates: {line.strip()[:80]}",
                      file=sys.stderr)
                continue
            # The BED reader that PrinTE's classifier uses needs 0 <= start < end, strand + or -.
            if gff_start < 1:
                sys.exit(f"Error: {gff_file}:{lineno}: start {gff_start} is before the first "
                         "base (GFF is 1-based closed)")
            if gff_start > gff_end:
                sys.exit(f"Error: {gff_file}:{lineno}: start {gff_start} is after end "
                         f"{gff_end} (GFF is 1-based closed)")
            strand = parts[6]
            if strand not in ("+", "-"):
                sys.exit(f"Error: {gff_file}:{lineno}: strand must be + or -, not '{strand}'")
            start = str(gff_start - 1)  # GFF 1-based closed -> BED 0-based half-open
            end = str(gff_end)
            attr_dict = parse_attributes(parts[8])
            
            # Extract NAME attribute for bed ID
            name_val = attr_dict.get("Name")
            if name_val:
                base_name = name_val.split('_')[0]
            else:
                # Fallback to ID parsing if Name missing
                id_full = attr_dict.get("ID")
                if not id_full:
                    continue
                base_name, _ = extract_id_parts(id_full)
                base_name = base_name.split('#')[0]

            # Classification string for this TE
            classification = attr_dict.get("Classification", "")

            # The library family the record was drawn from: TEgenomeSimulator writes it in
            # the ID before '#'. Without one, the Name is the record's only label.
            id_full = attr_dict.get("ID", "")
            family = id_full.split('#')[0] if '#' in id_full else base_name
            label = id_full.split('#')[0] if '#' in id_full else (name_val or base_name)
            is_ltr = classification.split('/')[0] == "LTR"
            is_part = is_ltr and classify_name(label)[0] != 'unknown'

            # A partial element (Integrity != 1.0) or an LTR-RT part is a fragment
            integrity = attr_dict.get("Integrity")
            frag_tag = "_FRAG" if integrity != "1.0" or is_part else ""

            # Construct the initial bed ID with fragmentation and classification
            bed_id = f"{base_name}{frag_tag}#{classification}"

            # Whole LTR-RTs carry the library's LTR length so they can transpose and form solos
            if is_part:
                part_records.append(label)
            elif is_ltr:
                ltr_features += 1
                if ltr_lengths is not None:
                    ltr_len = ltr_lengths.get(family)
                    if ltr_len is None:
                        missing_families[family] = missing_families.get(family, 0) + 1
                    else:
                        bed_id += f"~LTRlen:{ltr_len}"

            # Append Cut_by information
            if "Cut_by" in attr_dict:
                cut_by_full = attr_dict["Cut_by"]
                cut_base, _ = extract_id_parts(cut_by_full)
                bed_id += ";CUT_BY:" + cut_base

            # Append Nest_in information
            if "Nest_in" in attr_dict:
                nest_te = attr_dict["Nest_in"]
                if nest_te in te_mapping:
                    nest_base = te_mapping[nest_te]
                    bed_id += ";NESTED_IN:" + nest_base
                else:
                    pass

            # Extract TSD (Target Site Duplication)
            tsd = "NA"
            if "TSD_5" in attr_dict and attr_dict["TSD_5"] != "None":
                tsd = attr_dict["TSD_5"]
            elif "TSD_3" in attr_dict and attr_dict["TSD_3"] != "None":
                tsd = attr_dict["TSD_3"]

            name_m = ELEMENT_NAME.fullmatch(name_val or "")
            rows.append((chrom, int(start), [chrom, start, end, bed_id, tsd, strand],
                         name_m.groups() if name_m else None))

    eids = assign_eids(rows)
    with open(bed_file, 'w') as fout:
        for (_, _, fields, _), eid in zip(rows, eids):
            fout.write("\t".join(fields + ([eid] if eid else [])) + "\n")
    if not any(eids):
        print("Note: the GFF Names do not identify elements uniquely, so the BED has 6 columns "
              "(no element IDs); PrinTE assigns them from the feature names when it reads it.",
              file=sys.stderr)

    if part_records:
        print(f"Warning: {len(part_records)} LTR-RT records of an LTR-only or internal-only "
              f"library part (e.g. {part_records[0]}) were written as fragments (_FRAG) without "
              "~LTRlen: they are not whole LTR-RTs, so PrinTE never reads them as intact, turns "
              "them into solo LTRs or copies them into its library.", file=sys.stderr)
    if ltr_lengths is None and ltr_features:
        print(f"Warning: {ltr_features} LTR-RT features were written without ~LTRlen. PrinTE will "
              "not transpose them or turn them into solo LTRs; pass --lib lib_clean.fa "
              "(the library PrinTE processed) to copy the LTR lengths.", file=sys.stderr)
    elif missing_families:
        print(f"Warning: {len(missing_families)} LTR-RT families covering "
              f"{sum(missing_families.values())} features are not in the library and were "
              "written without ~LTRlen: "
              + ", ".join(sorted(missing_families)[:5])
              + (" ..." if len(missing_families) > 5 else ""), file=sys.stderr)

    print("Conversion complete. Output written to", bed_file)

if __name__ == '__main__':
    main()
