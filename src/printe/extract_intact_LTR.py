#!/usr/bin/env python3
"""Intact LTR-RTs of PrinTE BEDs (printe.te_classify) as a FASTA with numeric headers
and a key, the input of the LTR dating step."""
import argparse
import sys

from Bio import SeqIO

from . import te_classify as tc


def intact_ltr_features(bed_file):
    """Intact LTR-RTs of a PrinTE BED, as printe.te_classify classifies them."""
    feats = tc.classify(tc.read_bed(bed_file))
    return [f for f in feats if f.category is tc.Category.INTACT
            and f.parsed.family is not None and f.parsed.family[0] == "LTR"]

def load_genome(genome_fasta):
    """
    Load genome FASTA into a dictionary mapping chromosome names to sequences.
    """
    genome = {}
    for record in SeqIO.parse(genome_fasta, "fasta"):
        genome[record.id] = record.seq
    return genome

def extract_intact_LTRs(features, genome):
    """[(BED name, sequence)] of the given features (genome[chrom][start:end])."""
    out = []
    for f in features:
        if f.chrom in genome:
            out.append((f.name, str(genome[f.chrom][f.start:f.end])))
    return out

def wrap_and_write_sequence(handle, header, seq, width=60):
    handle.write(f">{header}\n")
    for i in range(0, len(seq), width):
        handle.write(seq[i:i+width] + "\n")

def write_fasta_numeric(entries, out_fasta, out_key, start_index=1):
    """
    Write sequences to FASTA with numeric headers and produce a key TSV.
    entries: list of (original_header, sequence_string)
    out_fasta: path to FASTA with numeric headers
    out_key: path to TSV mapping numeric_id -> original_header
    """
    count = 0
    with open(out_fasta, "w") as f_fa, open(out_key, "w") as f_key:
        for idx, (orig_header, seq) in enumerate(entries, start=start_index):
            wrap_and_write_sequence(f_fa, str(idx), seq, width=60)
            f_key.write(f"{idx}\t{orig_header}\n")
            count += 1
    return count

def main():
    parser = argparse.ArgumentParser(
        description="Extract intact LTRs from BED files using a genome FASTA. "
                    "Outputs a multi-sequence FASTA with numeric headers (>1, >2, ...) "
                    "and a key mapping numeric IDs to the original BED NAME."
    )
    parser.add_argument("--bed", nargs="+", required=True, help="Input BED file(s)")
    parser.add_argument("--genome", required=True, help="Genome FASTA file")
    parser.add_argument("--out_fasta", required=True, help="Output multi-sequence FASTA file (numeric headers)")
    parser.add_argument("--out_key", default=None,
                        help="Output TSV mapping numeric_id to original header (default: <out_fasta>.key.tsv)")
    parser.add_argument("--start_index", type=int, default=1,
                        help="Starting numeric index for FASTA headers (default: 1)")
    args = parser.parse_args()

    out_key = args.out_key if args.out_key else f"{args.out_fasta}.key.tsv"

    # Load genome FASTA
    genome = load_genome(args.genome)

    # Process each BED file and extract intact LTRs
    all_entries = []
    for bed_file in args.bed:
        try:
            feats = intact_ltr_features(bed_file)
        except (OSError, tc.BedFormatError) as e:
            sys.exit(f"Error: {e}")
        all_entries.extend(extract_intact_LTRs(feats, genome))

    if not all_entries:
        print("No intact LTR entries found.", flush=True)
        return

    # Write numeric FASTA and key
    n = write_fasta_numeric(all_entries, args.out_fasta, out_key, start_index=args.start_index)
    print(f"Extracted {n} intact LTR entries to {args.out_fasta}", flush=True)
    print(f"Key (numeric_id -> original header) written to {out_key}", flush=True)

if __name__ == "__main__":
    main()
