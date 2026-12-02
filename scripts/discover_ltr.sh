#!/usr/bin/env bash
# Annotate the LTR-RTs in every simulation directory of a grid search, so the results
# can be scored. Run this from the directory holding the per-parameter simulation
# directories (insertion_rates_*), between the sweep and the scoring step. Only a run
# whose pipeline.log shows it completed is annotated; a run that stopped early or has
# not finished (still running, or failed) is skipped, with the reason printed. GENERATION
# selects one snapshot; the run must also have that generation's FASTA.
#
# The annotator is LTR_peel, which is not part of PrinTE. Use it from its container
# image (default) or from an installed copy:
#
#   apptainer pull ltr_peel.sif docker://ghcr.io/cwb14/ltr_peel:sha-d6516d4
#   LTR_PEEL_SIF=./ltr_peel.sif ./scripts/discover_ltr.sh              # image form
#   LTR_PEEL=ltr_peel ./scripts/discover_ltr.sh                        # installed form
#   LTR_PEEL_SIF=./ltr_peel.sif GENERATION=5100000 THREADS=64 ./scripts/discover_ltr.sh
#
# The image only sees the current directory and $HOME; add other folders with
# BIND=/path (passed to apptainer as -B). PROTEINS defaults to the bundled
# data/TAIR10.pep.fa.gz.
#
# Each directory gets <prefix>_depth0_clean_ltr.tsv and .fa (prefix = the genome name
# without _final.fasta). See docs/ltr-annotation.md for what LTR_peel produces and
# docs/nextflow.md for where this fits in a sweep.

set -euo pipefail

LTR_PEEL_SIF="${LTR_PEEL_SIF:-}"
LTR_PEEL="${LTR_PEEL:-}"
GENERATION="${GENERATION:-}"
THREADS="${THREADS:-16}"
BIND="${BIND:-}"
PROTEINS="${PROTEINS:-$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)/data/TAIR10.pep.fa.gz}"

if [[ -n "$LTR_PEEL_SIF" ]]; then
  [[ -f "$LTR_PEEL_SIF" ]] || { echo "Not found: $LTR_PEEL_SIF" >&2; exit 1; }
  LTR_PEEL_SIF="$(cd "$(dirname "$LTR_PEEL_SIF")" && pwd)/$(basename "$LTR_PEEL_SIF")"
elif [[ -n "$LTR_PEEL" ]]; then
  command -v "$LTR_PEEL" >/dev/null || { echo "Not found on PATH: $LTR_PEEL" >&2; exit 1; }
  runner=("$LTR_PEEL")
else
  echo "Set LTR_PEEL_SIF=<ltr_peel.sif> (image) or LTR_PEEL=ltr_peel (installed)." >&2
  exit 1
fi
[[ -f "$PROTEINS" ]] || { echo "Not found: $PROTEINS" >&2; exit 1; }
# Each annotation runs inside its run directory, so a relative path would break there.
PROTEINS="$(cd "$(dirname "$PROTEINS")" && pwd)/$(basename "$PROTEINS")"
if [[ -n "$LTR_PEEL_SIF" ]]; then
  # The proteins file lives outside the run directories, so bind its folder too.
  binds="$(dirname "$PROTEINS")${BIND:+,$BIND}"
  runner=(apptainer exec -B "$binds" "$LTR_PEEL_SIF" ltr_peel)
fi

# run_status DIR: completed, stopped_early or running_or_failed, from the text of
# DIR/pipeline.log after its last "=== Resumed" line (the whole log if there is none).
# "Stopping at generation" or "Stopping at iteration" (a hard-breach stop) marks an
# early stop, even though the log then still ends with "Pipeline completed at". A missing
# log prints nothing, which the caller treats as running_or_failed.
run_status() {
  awk '/^=== Resumed/ { stop = 0; done = 0; next }
       /Stopping at (generation|iteration)/ { stop = 1 }
       /Pipeline completed at/ { done = 1 }
       END { print stop ? "stopped_early" : (done ? "completed" : "running_or_failed") }' \
    "$1pipeline.log" 2>/dev/null
}

runs=()
for d in insertion_rates_*/; do [[ -d "$d" ]] && runs+=("$d"); done
if (( ${#runs[@]} == 0 )); then
  echo "No insertion_rates_* directories in $(pwd); run this from the folder holding the sweep's run directories." >&2
  exit 1
fi

for d in "${runs[@]}"; do
  # The run's status first: once a search is purged, a run that stopped early has no
  # genome left, and the reason to skip it is that it stopped early.
  case "$(run_status "$d")" in
    completed) ;;
    stopped_early) echo "  $d: stopped early, skipping."; continue ;;
    *) echo "  $d: not finished (running or failed), skipping."; continue ;;
  esac
  # Default to the last generation this directory actually produced, so the same
  # command works across runs with different --generation_end.
  if [[ -n "$GENERATION" ]]; then
    fasta="gen${GENERATION}_final.fasta"
  else
    fasta=$(ls "$d"gen*_final.fasta 2>/dev/null | sort -V | tail -1 | xargs -r basename) || true
  fi
  if [[ -z "$fasta" || ! -f "$d$fasta" ]]; then
    echo "  $d: completed, but has no ${fasta:-gen*_final.fasta}, skipping."
    continue
  fi

  prefix="${fasta%_final.fasta}"
  if [[ -s "$d${prefix}_depth0_clean_ltr.tsv" ]]; then
    echo "  $d: already annotated, skipping."
    continue
  fi

  echo ">>> $d ($fasta)"
  (
    cd "$d"
    "${runner[@]}" \
      --genome "$fasta" \
      --proteins "$PROTEINS" \
      --max-rounds 1 --no-plots \
      --threads "$THREADS" \
      --out_prefix "$prefix"
  )
done
