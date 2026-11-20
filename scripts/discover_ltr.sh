#!/usr/bin/env bash
# Annotate the LTR-RTs in every simulation directory of a grid search, so the results
# can be scored. Run this from the directory holding the per-parameter simulation
# directories (insertion_rates_*), between the sweep and the scoring step. Only a run
# whose pipeline.log shows it completed is annotated; a run that stopped early or has
# not finished (still running, or failed) is skipped, with the reason printed. GENERATION
# selects one snapshot; the run must also have that generation's FASTA.
#
# The annotator is LTRquest, which is not part of PrinTE. Use it from its container
# image (default) or from an installed copy:
#
#   apptainer pull ltrquest.sif docker://ghcr.io/cwb14/ltrquest:sha-88f960c
#   LTRQUEST_SIF=./ltrquest.sif ./scripts/discover_ltr.sh              # image form
#   LTRQUEST=ltrquest ./scripts/discover_ltr.sh                        # installed form
#   LTRQUEST_SIF=./ltrquest.sif GENERATION=5100000 THREADS=64 ./scripts/discover_ltr.sh
#
# The image only sees the current directory and $HOME; add other folders with
# BIND=/path (passed to apptainer as -B). PROTEINS defaults to the bundled
# data/TAIR10.pep.fa.gz.
#
# Each directory gets <prefix>_depth0_clean_ltr.tsv and .fa (prefix = the genome name
# without _final.fasta). See docs/ltr-annotation.md for what LTRquest produces and
# docs/nextflow.md for where this fits in a sweep.

set -euo pipefail

LTRQUEST_SIF="${LTRQUEST_SIF:-}"
LTRQUEST="${LTRQUEST:-}"
GENERATION="${GENERATION:-}"
THREADS="${THREADS:-16}"
BIND="${BIND:-}"
PROTEINS="${PROTEINS:-$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)/data/TAIR10.pep.fa.gz}"

if [[ -n "$LTRQUEST_SIF" ]]; then
  [[ -f "$LTRQUEST_SIF" ]] || { echo "Not found: $LTRQUEST_SIF" >&2; exit 1; }
  LTRQUEST_SIF="$(cd "$(dirname "$LTRQUEST_SIF")" && pwd)/$(basename "$LTRQUEST_SIF")"
elif [[ -n "$LTRQUEST" ]]; then
  command -v "$LTRQUEST" >/dev/null || { echo "Not found on PATH: $LTRQUEST" >&2; exit 1; }
  runner=("$LTRQUEST")
else
  echo "Set LTRQUEST_SIF=<ltrquest.sif> (image) or LTRQUEST=ltrquest (installed)." >&2
  exit 1
fi
[[ -f "$PROTEINS" ]] || { echo "Not found: $PROTEINS" >&2; exit 1; }
# Each annotation runs inside its run directory, so a relative path would break there.
PROTEINS="$(cd "$(dirname "$PROTEINS")" && pwd)/$(basename "$PROTEINS")"
if [[ -n "$LTRQUEST_SIF" ]]; then
  # The proteins file lives outside the run directories, so bind its folder too.
  binds="$(dirname "$PROTEINS")${BIND:+,$BIND}"
  runner=(apptainer exec -B "$binds" "$LTRQUEST_SIF" ltrquest)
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
  # Default to the last generation this directory actually produced, so the same
  # command works across runs with different --generation_end.
  if [[ -n "$GENERATION" ]]; then
    fasta="gen${GENERATION}_final.fasta"
  else
    fasta=$(ls "$d"gen*_final.fasta 2>/dev/null | sort -V | tail -1 | xargs -r basename) || true
  fi
  if [[ -z "$fasta" || ! -f "$d$fasta" ]]; then
    echo "  $d: no ${fasta:-gen*_final.fasta}, skipping."
    continue
  fi
  case "$(run_status "$d")" in
    completed) ;;
    stopped_early) echo "  $d: stopped early, skipping."; continue ;;
    *) echo "  $d: not finished (running or failed), skipping."; continue ;;
  esac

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
