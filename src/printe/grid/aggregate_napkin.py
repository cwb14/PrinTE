#!/usr/bin/env python3
"""Aggregate per-simulation napkin_check.tsv (or napkin_estimate.tsv) files
from a grid-search run directory into one calibration table for offline
refinement of the back-of-napkin model. Read-only over the sim dirs. Tables
whose columns differ (older runs wrote sizes in bytes, newer ones in bp) are
refused rather than stacked under one header."""
import argparse
import sys
from pathlib import Path


def aggregate(run_dir: Path, fname: str, out_path: Path) -> int:
    run_dir = Path(run_dir)
    tables = []  # (run folder, header, data lines)
    for sub in sorted(run_dir.iterdir()):
        f = sub / fname
        if not (sub.is_dir() and f.exists()):
            continue
        lines = f.read_text().splitlines()
        if not lines:
            continue
        tables.append((sub.name, lines[0], [line for line in lines[1:] if line.strip()]))

    runs_by_header = {}
    for name, header, _ in tables:
        runs_by_header.setdefault(header, []).append(name)
    if len(runs_by_header) > 1:
        kinds = "\n".join(
            f"  {len(names)} run(s) with columns {header.replace(chr(9), ',')}, e.g. "
            f"{', '.join(names[:3])}" for header, names in runs_by_header.items())
        hint = ("\nOlder runs wrote sizes in bytes. Rebuild such a run's table in bp with: "
                "python -m printe.estimate_genome_size --check --estimate-in "
                "<run>/napkin_estimate.tsv --trajectory <run>/genome_size_trajectory.tsv "
                "--check-out <run>/napkin_check.tsv") if fname == "napkin_check.tsv" else ""
        raise ValueError(f"the {fname} tables have different columns, so they cannot be "
                         f"stacked into one table:\n{kinds}{hint}")

    with open(out_path, "w") as out:
        if tables:
            out.write("dir\t" + tables[0][1] + "\n")
        for name, _, rows in tables:
            for line in rows:
                out.write(name + "\t" + line + "\n")
    return sum(len(rows) for _, _, rows in tables)


def main():
    p = argparse.ArgumentParser(description="Aggregate napkin calibration files across a grid run")
    p.add_argument("--run-dir", default=".")
    p.add_argument("--file", default="napkin_check.tsv",
                   help="per-sim file to collect (napkin_check.tsv or napkin_estimate.tsv)")
    p.add_argument("--out", default="napkin_calibration.tsv")
    args = p.parse_args()
    try:
        n = aggregate(Path(args.run_dir), args.file, Path(args.out))
    except ValueError as e:
        sys.exit(f"aggregate_napkin: error: {e}")
    print(f"Aggregated {n} row(s) from {args.file} into {args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
