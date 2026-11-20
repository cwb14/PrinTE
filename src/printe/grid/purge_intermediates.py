#!/usr/bin/env python3
"""
Purge intermediate files from finished PrinTE guided-search simulations.

Deletes, in each run folder, only the files that match _PURGE_GLOBS: the genomes, BEDs and
libraries of every generation (gen<N>_final.fasta/.bed/.lib) except the final generation of
a run that completed, each step's intermediates (gen<N>_mut.fa, gen<N>_nest.fasta/.bed,
gen<N>_newte.fa/.txt, gen0_start.bed), a decompressed TAIR10.cds.fa and
weighted_candidate_selection.pdf.

Everything else is kept, notably what `printe-grid harvest` needs to rebuild
training_data.tsv, and what `--continue` needs to extend a completed run as an
uninterrupted run would:
  - The parameter directory itself (its name encodes ins/del/sr/k; the
    `[SKIP] {dname} already exists` check in run_one_combo prevents re-runs)
  - pipeline.log (always — the regression projection is parsed from here for
    runs that stopped early), and genome_size_trajectory.tsv
  - pipeline.report, pipeline.error (small; retained for debugging)
  - gen<N>_final.fasta and gen<N>_final.bed/.lib of a run that COMPLETED, where
    N is its final generation (its highest gen<N>_final.fasta): the terminal
    genome's size is the genome_size measurement; bed/lib are the data. Whether
    a completed run is a hit (inside the size band) is for harvest to decide,
    not purge.
  - every gen<N>_mut.txt (the next step's report adds up the earlier ones),
    every gen<N>_cutpaste_debt.tsv and printe_state.tsv, so a purged run can
    still be extended with --continue

Whether a run completed, stopped early or is still running comes from its
pipeline.log (the text after its last '=== Resumed' banner): a stop line means
it stopped early, else "Pipeline completed at" means it completed. Runs still
running, or killed mid-flight, are skipped.

Default mode is dry-run; pass --execute to actually delete.

Usage
-----
    # See what would be freed (safe):
    python -m printe.grid.purge_intermediates --run-dir .

    # Actually delete:
    python -m printe.grid.purge_intermediates --run-dir . --execute

    # After every harvest in your loop:
    printe-grid harvest --run-dir .
    python -m printe.grid.purge_intermediates --run-dir . --execute
    printe-grid next --samples 100 --explore-frac 0.1
"""

import argparse
import json
import re
import sys
from pathlib import Path

from .grid_utils import final_generation, run_status

# Same regex used by guided_search.parse_dir_name
_DIR_RE = re.compile(
    r"^insertion_rates_(?P<ins>[^_]+(?:e[+-]?\d+)?)"
    r"_deletion_rates_(?P<del>[^_]+(?:e[+-]?\d+)?)"
    r"_solo_ratio_(?P<sr>\d+)"
    r"_length_bias_(?P<k>\d+)$"
)

# Files always kept, whatever the run's outcome
_KEEP_ALWAYS = {"pipeline.log", "pipeline.report", "pipeline.error"}

# fnmatch-style globs for files safe to delete (snapshots, and everything of runs that stopped early)
_PURGE_GLOBS = (
    "gen*_final.fasta",
    "gen*_final.bed",
    "gen*_final.lib",
    "gen*_newte.txt",
    "gen*_newte.fa",
    "gen*_mut.fa",
    "gen*_nest.fasta",
    "gen*_nest.bed",
    "gen0_start.bed",
    "TAIR10.cds.fa",
    "weighted_candidate_selection.pdf",
)

def purge_dir(d: Path, status: str, dry_run: bool, verbose: bool):
    """Delete intermediate files in a finished sim dir.

    status is the run's run_status: "completed" or "stopped_early". Only files
    matching _PURGE_GLOBS are deleted, so pipeline.{log,report,error}, the
    gen*_mut.txt reports, the gen*_cutpaste_debt.tsv files and printe_state.tsv
    always stay. A completed run also keeps every gen<N>_final.* file of its
    final generation N; a run that stopped early keeps none of its genomes.

    Returns (bytes_freed, files_deleted, status) where status is "finished" or
    "stopped" (stopped early, before the last generation).
    """
    final = final_generation(d) if status == "completed" else None
    keep_prefix = f"gen{final}_final." if final is not None else None

    bytes_freed = 0
    files_deleted = 0

    for f in d.iterdir():
        if not f.is_file():
            continue
        name = f.name
        if name in _KEEP_ALWAYS:
            continue
        # Finished runs: preserve every terminal-generation file (.fasta, .bed, .lib, etc.)
        if keep_prefix and name.startswith(keep_prefix):
            continue
        if not any(f.match(g) for g in _PURGE_GLOBS):
            continue

        sz = f.stat().st_size
        if not dry_run:
            try:
                f.unlink()
            except OSError as e:
                print(f"  ERROR: could not delete {f}: {e}", file=sys.stderr)
                continue
        bytes_freed += sz
        files_deleted += 1
        if verbose:
            verb = "would delete" if dry_run else "deleted"
            print(f"  {verb}: {name} ({sz / 1e6:.1f} MB)")

    return bytes_freed, files_deleted, ("finished" if status == "completed" else "stopped")


def main():
    ap = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    ap.add_argument("--run-dir", default=".",
                    help="Parent dir containing parameter subdirs (default: cwd)")
    ap.add_argument("--ge", type=int, default=None,
                    help="Terminal generation. Auto-detected from search_state.json if omitted.")
    ap.add_argument("--execute", action="store_true",
                    help="Actually delete files. Default is dry-run.")
    ap.add_argument("--verbose", "-v", action="store_true",
                    help="List every file action.")
    args = ap.parse_args()

    run_dir = Path(args.run_dir).resolve()
    if not run_dir.is_dir():
        ap.error(f"--run-dir does not exist: {run_dir}")

    ge = args.ge
    if ge is None:
        state_path = run_dir / "search_state.json"
        if not state_path.exists():
            ap.error("Cannot determine --ge. Pass it explicitly or run from a "
                     "directory containing search_state.json.")
        ge = json.loads(state_path.read_text())["ge"]

    print(f"Run dir:        {run_dir}")
    print(f"Terminal gen:   {ge} (a completed run keeps its final generation's files)")
    print(f"Mode:           {'EXECUTE (deletions live)' if args.execute else 'DRY-RUN (no changes)'}")
    print()

    total_bytes = 0
    total_files = 0
    n_finished = 0
    n_stopped = 0
    n_skip_running = 0
    n_skip_unparseable = 0

    for entry in sorted(run_dir.iterdir()):
        if not entry.is_dir():
            continue
        if not _DIR_RE.match(entry.name):
            continue

        status = run_status(entry / "pipeline.log")
        if status == "running_or_failed":
            n_skip_running += 1
            if args.verbose:
                print(f"  SKIP (in-progress / no completion marker): {entry.name}")
            continue
        final = final_generation(entry) if status == "completed" else None
        if final is not None and final != ge:
            print(f"  NOTE: {entry.name} finished at generation {final}, not {ge}; "
                  "its final files are kept")

        try:
            bytes_freed, files_deleted, status = purge_dir(
                entry, status,
                dry_run=not args.execute,
                verbose=args.verbose,
            )
        except OSError as e:
            print(f"  ERROR scanning {entry.name}: {e}", file=sys.stderr)
            n_skip_unparseable += 1
            continue

        total_bytes += bytes_freed
        total_files += files_deleted
        if status == "finished":
            n_finished += 1
        else:
            n_stopped += 1

    print()
    print(f"Scanned:   {n_finished} finished, {n_stopped} stopped early, "
          f"{n_skip_running} in-progress (skipped)"
          + (f", {n_skip_unparseable} errors" if n_skip_unparseable else ""))
    verb = "Freed" if args.execute else "Would free"
    print(f"{verb}:     {total_bytes / 1e9:.2f} GB across {total_files} files")
    if not args.execute and total_files:
        print()
        print("Re-run with --execute to actually delete.")


if __name__ == "__main__":
    main()
