#!/usr/bin/env python3
import argparse
import csv
import os
import re
import sys


def format_scientific(x):
    """Format x in minimal scientific notation, e.g. 4.5e-2, 1.3e-42."""
    try:
        x = float(x)
    except (TypeError, ValueError):
        return ""
    if x == 0:
        return "0"
    s = f"{x:.1e}"  # one decimal in mantissa
    s = s.replace("E", "e").replace("+", "")
    # strip leading zeros in exponent: e-02 -> e-2, e+02 -> e2
    s = re.sub(r"e([+-])0*([0-9]+)", r"e\1\2", s)
    return s

def count_bp(fasta_path):
    """Sum lengths of all sequence lines in a FASTA."""
    total = 0
    with open(fasta_path) as f:
        for line in f:
            if line.startswith(">"):
                continue
            total += len(line.strip())
    return total

def parse_generation_value(row, gen_field="Generation"):
    """
    Parse the generation value from the 'Generation' column.
    Expected to be an integer like 10000, 20000, ...
    """
    if gen_field not in row:
        return None
    s = str(row[gen_field]).strip()
    if s == "":
        return None
    try:
        return int(s)
    except ValueError:
        return None

def start_genome_size(prev_gen, is_first):
    """Genome size at the start of a step: the previous snapshot's FASTA.

    The first step starts from the burn-in genome (burnin.fasta) when there is
    no gen<prev>_final.fasta. Returns None when no start genome is on disk.
    """
    candidates = [f"gen{prev_gen}_final.fasta"]
    if is_first:
        candidates.append("burnin.fasta")
    for path in candidates:
        if os.path.isfile(path):
            return count_bp(path)
    return None


# pipeline.log lines that delimit a step's excisions (as log_to_report reads the log) and
# give the bases each one removed
_STEP_START = re.compile(r"Total TE insertions performed:")
_REMOVED = re.compile(r"^(?:Full|Partial) excision\b[^:]*: .*\(removed (\d+) bases\)")
_STEP_END = re.compile(r"Updated FASTA written to gen(\d+)_final\.fasta")


def removed_bases(log_path):
    """{generation: bases its excisions removed} from a pipeline.log, or None if unreadable.

    TE_exciser reads gen<N>_newte.fa, the genome after the step's insertions, and writes
    gen<N>_final.fasta without the bases it removed, so the genome the deletions were drawn
    from is the final genome plus these bases. A step that appears twice in the log (redone
    after --continue) counts from its later run, which wrote the final genome.
    """
    try:
        fh = open(log_path)
    except OSError:
        return None
    removed, run = {}, None
    with fh:
        for line in fh:
            if _STEP_START.search(line):
                run = 0
            elif run is not None:
                m = _REMOVED.search(line)
                if m:
                    run += int(m.group(1))
                    continue
                m = _STEP_END.search(line)
                if m:
                    removed[int(m.group(1))] = run
                    run = None
    return removed


def main(report_path, log_path="pipeline.log"):
    removed = removed_bases(log_path)
    if removed is None:
        sys.stderr.write(f"Warning: cannot read {log_path}, which gives the genome size after each "
                         "step's insertions; leaving the deletion rates blank\n")
    with open(report_path) as inf:
        reader = csv.DictReader(inf, delimiter="\t")
        if not reader.fieldnames:
            sys.exit("Error: input report appears to have no header.")

        out_fields = reader.fieldnames + [
            "genome_size",
            "insertion_rate", "deletion_rate",                 # per-iteration (counts / bp)
            "generations_in_iteration",                        # derived from Generation deltas
            "TE_inserts_per_generation", "TE_deletions_per_generation",  # per-generation counts
            "insertion_rate_per_generation", "deletion_rate_per_generation"  # per-generation (counts/bp/gen)
        ]

        writer = csv.DictWriter(sys.stdout, fieldnames=out_fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()

        prev_gen = 0  # the first row's step starts at generation 0
        first = True

        for row in reader:
            start_gen = prev_gen
            is_first, first = first, False
            gen = parse_generation_value(row, "Generation")
            if gen is None:
                sys.stderr.write("Warning: could not parse Generation for a row; leaving per-generation fields blank.\n")
                gen_span = ""
            else:
                gen_span = gen - prev_gen
                if gen_span <= 0:
                    sys.stderr.write(
                        f"Warning: non-increasing Generation encountered (prev={prev_gen}, current={gen}); "
                        f"setting generations_in_iteration to blank for this row.\n"
                    )
                    gen_span = ""
                prev_gen = gen

            row["generations_in_iteration"] = gen_span

            # FASTA assumed to be tied to the Generation value
            fasta = f"gen{row.get('Generation','')}_final.fasta"

            if not os.path.isfile(fasta):
                sys.stderr.write(f"Warning: {fasta} not found; skipping genome_size/rates for generation {row.get('Generation','')}\n")
                row["genome_size"] = ""
                row["insertion_rate"] = ""
                row["deletion_rate"] = ""
                row["TE_inserts_per_generation"] = ""
                row["TE_deletions_per_generation"] = ""
                row["insertion_rate_per_generation"] = ""
                row["deletion_rate_per_generation"] = ""
                writer.writerow(row)
                continue

            end_size = count_bp(fasta)
            row["genome_size"] = end_size

            # Rates are per bp of the genome each count was drawn from: insertions per bp of
            # the genome the step started from (nest_inserter's input), deletions per bp of
            # the genome after the step's insertions (TE_exciser's input, gen<N>_newte.fa)
            size = start_genome_size(start_gen, is_first)
            if not size:
                sys.stderr.write(
                    f"Warning: no start genome (gen{start_gen}_final.fasta"
                    f"{' or burnin.fasta' if is_first else ''}) for generation "
                    f"{row.get('Generation','')}; leaving its rates blank\n")
                for k in ("insertion_rate", "deletion_rate", "TE_inserts_per_generation",
                          "TE_deletions_per_generation", "insertion_rate_per_generation",
                          "deletion_rate_per_generation"):
                    row[k] = ""
                writer.writerow(row)
                continue

            # TE_inserts is the number before the "("
            te_insert = ""
            try:
                te_insert = int(str(row["TE_inserts(nest/nonnest)"]).split("(")[0].strip())
            except Exception:
                te_insert = ""

            del_actual = ""
            try:
                del_actual = int(str(row["Actual_TE_deletions"]).strip())
            except Exception:
                del_actual = ""

            del_size = None
            if removed is not None:
                if gen in removed:
                    del_size = end_size + removed[gen]
                else:
                    sys.stderr.write(f"Warning: generation {row.get('Generation','')} has no excision "
                                     f"record in {log_path}; leaving its deletion rates blank\n")

            # Per-iteration rates
            row["insertion_rate"] = format_scientific(te_insert / size) if te_insert != "" else ""
            row["deletion_rate"] = (format_scientific(del_actual / del_size)
                                    if del_actual != "" and del_size else "")

            # Per-generation counts and rates (divide by gen_span)
            if gen_span == "" or gen_span == 0:
                row["TE_inserts_per_generation"] = ""
                row["TE_deletions_per_generation"] = ""
                row["insertion_rate_per_generation"] = ""
                row["deletion_rate_per_generation"] = ""
            else:
                if te_insert != "":
                    ins_pg = te_insert / gen_span
                    row["TE_inserts_per_generation"] = ins_pg
                    row["insertion_rate_per_generation"] = format_scientific(ins_pg / size)
                else:
                    row["TE_inserts_per_generation"] = ""
                    row["insertion_rate_per_generation"] = ""

                if del_actual != "":
                    del_pg = del_actual / gen_span
                    row["TE_deletions_per_generation"] = del_pg
                    row["deletion_rate_per_generation"] = (format_scientific(del_pg / del_size)
                                                           if del_size else "")
                else:
                    row["TE_deletions_per_generation"] = ""
                    row["deletion_rate_per_generation"] = ""

            writer.writerow(row)

if __name__ == "__main__":
    parser = argparse.ArgumentParser(
        description="Derive per-base insertion and deletion rates from a pipeline.report. Run "
                    "it in the run folder: insertions are divided by the size of the genome "
                    "each step started from (gen<N>_final.fasta, or burnin.fasta), deletions "
                    "by the size after the step's insertions (the final genome plus the bases "
                    "the step's excisions removed, from pipeline.log)."
    )
    parser.add_argument("report", help="pipeline.report written by log_to_report")
    main(parser.parse_args().report)
