#!/usr/bin/env bash
# Step 8: evolve the ancestor toward TARGET under many candidate TE insertion and
# deletion rates, then sort the runs into too large, too small and on target.
set -euo pipefail
source "$(dirname "$0")/../config.sh"
start_step 08 "evolve the ancestor toward $TARGET" search/harvest.txt
mkdir -p search && cd search

# Generations to simulate = branch length (millions of years) / years per generation,
# rounded to a whole number of snapshots of about ST generations (fit_snapshots, in config.sh)
MY=$($PRINTE printe-track1 branch --newick ../genomes/tree.nwk --ancestor "${ANCESTOR[@]}" --target "$TARGET")
BRANCH=$(awk -v my=$MY -v g=$GEN_TIME 'BEGIN {printf "%.0f", my * 1e6 / g}')
read -r N_SNAP ST_FIT GE <<< "$(fit_snapshots $BRANCH $ST)"
echo "Branch: $MY million years = $BRANCH generations; simulated as $N_SNAP snapshots x $ST_FIT = $GE generations"
[[ $ST_FIT == "$ST" ]] || echo "(ST changed from $ST to $ST_FIT so that the branch is a whole number of snapshots)"
ST=$ST_FIT
# The size band: TARGET's genome size (bp) plus or minus SIZE_TOL
BP=$(awk '{bp += $2} END {printf "%.0f", bp}' ../genomes/$TARGET.fa.fai)
MNGS=$(awk -v bp=$BP -v tol=$SIZE_TOL 'BEGIN {printf "%.0f", bp * (1 - tol)}')
MXGS=$(awk -v bp=$BP -v tol=$SIZE_TOL 'BEGIN {printf "%.0f", bp * (1 + tol)}')
echo "On target = finished with a genome of $MNGS to $MXGS bp"

# shellcheck disable=SC2206  # the range settings are space-separated words, split on purpose
if [[ $FULL == 1 ]]; then INS=($FULL_INS) DEL=($FULL_DEL) SR=($FULL_SR) K=($FULL_K)
else INS=($DEMO_INS) DEL=($DEMO_DEL) SR=($DEMO_SR) K=($DEMO_K); fi
# Runs in round 0: N_RUNS, but with FULL=1 at least 30, the fewest the search learns from
N_INIT=$N_RUNS
if [[ $FULL == 1 ]] && (( N_RUNS < 30 )); then N_INIT=30; fi

# A search already in work/search is resumed only with the settings it started with
SETTINGS="FULL=$FULL; ranges ${INS[*]} / ${DEL[*]} / ${SR[*]} / ${K[*]}; $N_SNAP x $ST generations;"
SETTINGS+=" band $MNGS-$MXGS bp; MUT_RATE=$MUT_RATE TSTV=$TSTV SEED=$SEED THREADS=$THREADS; round 0: $N_INIT runs"
if [[ -s search_state.json && $(cat settings.txt 2>/dev/null) != "$SETTINGS" ]]; then
  echo "ERROR: work/search holds a search started with other settings" >&2
  echo "  then: $(cat settings.txt 2>/dev/null || echo 'not recorded')" >&2
  echo "  now:  $SETTINGS" >&2
  echo "Set them back to resume that search, or delete work/search (and work/score) to start over." >&2
  exit 1
fi

# Round 0: N_INIT settings spread evenly over the ranges (Latin hypercube sample)
if [[ ! -s search_state.json ]]; then
  if (( N_INIT > N_RUNS )); then echo "Round 0 runs $N_INIT settings, not N_RUNS=$N_RUNS: the full search learns from at least 30 runs"; fi
  $PRINTE printe-grid init --samples $N_INIT --seed $SEED \
    --ins-start ${INS[0]} --ins-end ${INS[1]} --del-start ${DEL[0]} --del-end ${DEL[1]} \
    --sr-start ${SR[0]} --sr-end ${SR[1]} --sr-step ${SR[2]} --k-start ${K[0]} --k-end ${K[1]} --k-step ${K[2]} \
    --printe-script /opt/printe/PrinTE.sh --ge $GE --st $ST --mut $MUT_RATE --tstv $TSTV --mxgs $MXGS --mngs $MNGS \
    --bed ../burnin/burnin.bed --fasta ../burnin/burnin.fasta --clean-lib ../lib/lib_clean.fa --ratios ../lib/ratios.tsv --threads $THREADS
  echo "$SETTINGS" > settings.txt
fi
[[ -s round0_combos.tsv ]] || cp slurm_grid/combos.tsv round0_combos.tsv    # a record of round 0: later rounds overwrite combos.tsv

# A run cut short starts again from scratch. A run's status comes from its pipeline.log after
# the last "=== Resumed" line (the whole log if there is none), as printe-grid reads it:
# "Stopping at generation" or "Stopping at iteration" = stopped early (it still prints
# "Pipeline completed" after), else "Pipeline completed at" = completed, else cut short.
run_status() {
  awk '/^=== Resumed/ { stop = 0; done = 0; next }
       /Stopping at (generation|iteration)/ { stop = 1 }
       /Pipeline completed at/ { done = 1 }
       END { print stop ? "stopped_early" : (done ? "completed" : "running_or_failed") }' "$1"
}
for run in insertion_rates_*; do
  [[ -d $run ]] || continue
  status=$(run_status "$run/pipeline.log" 2>/dev/null) || status=running_or_failed   # no log yet
  if [[ $status == running_or_failed ]]; then rm -rf "$run"; fi
done
# Run the settings, THREADS shared between them and at most THREADS at a time (runs that
# already finished are skipped)
$PRINTE bash slurm_grid/submit_array.sh

if [[ $FULL == 1 ]]; then
  # The full search: learn from the runs so far, propose N_RUNS new settings, run them,
  # and repeat until 200 runs are on target
  $PRINTE python -m printe.grid.run_loop --target-hits 200 --max-rounds 500 --samples $N_RUNS --explore-frac 0.05
fi

# Sort every run: too_large, too_small, or hit (finished inside the size band)
$PRINTE printe-grid harvest > harvest.txt.tmp
# Delete the genomes saved along the way; keep each finished run's final genome and the logs
$PRINTE python -m printe.grid.purge_intermediates --run-dir . --execute
mv harvest.txt.tmp harvest.txt

echo "Runs by outcome (hit = finished inside the size band):"
awk -F'\t' 'NR == 1 {for (i = 1; i <= NF; i++) c[$i] = i; next} {n[$c["direction"]]++}
  END {printf "  too_large %d\n  too_small %d\n  hit %d\n", n["too_large"], n["too_small"], n["hit"]
       for (d in n) if (d != "too_large" && d != "too_small" && d != "hit") printf "  %s %d\n", d, n[d]}' training_data.tsv
[[ $FULL == 1 ]] || cut -f 2-8 training_data.tsv
end_step
