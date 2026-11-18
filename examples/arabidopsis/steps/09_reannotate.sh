#!/usr/bin/env bash
# Step 9: find the LTR-RTs in the evolved genomes with exactly the LTRquest settings
# of step 3, so simulated and real genomes are measured the same way.
set -euo pipefail
source "$(dirname "$0")/../config.sh"
start_step 09 "find LTR-RTs in the evolved genomes"
if [[ ! -s search/harvest.txt ]]; then
  echo "ERROR: step 8 has not finished (no work/search/harvest.txt); run it first" >&2
  exit 1
fi
cd search

GE=$($PRINTE python -c 'import json; print(json.load(open("search_state.json"))["ge"])')   # generations, set in step 8
BP=$(awk '{bp += $2} END {printf "%.0f", bp}' ../genomes/$TARGET.fa.fai)

# Finished runs, closest to TARGET's size first: the first N_REANNOTATE of them
# (with FULL=1: every run that finished inside the size band)
mapfile -t RUNS < <(awk -F'\t' -v bp=$BP -v full=$FULL 'NR == 1 {for (i = 1; i <= NF; i++) c[$i] = i; next}
    $c["source"] == "completed" && (full != 1 || $c["direction"] == "hit") {
      d = $c["genome_size"] - bp; if (d < 0) d = -d
      printf "%.0f\tinsertion_rates_%s_deletion_rates_%s_solo_ratio_%s_length_bias_%s\n", d, $c["ins"], $c["del"], $c["sr"], $c["k"]}' training_data.tsv \
  | sort -n | awk -F'\t' -v max=$N_REANNOTATE -v full=$FULL 'full == 1 || NR <= max {print $2}')
n=${#RUNS[@]}
if (( n == 1 )); then echo "1 finished run to re-annotate"; else echo "$n finished runs to re-annotate"; fi
if [[ $FULL != 1 ]] && (( n < N_REANNOTATE )); then
  echo "That is fewer than N_REANNOTATE=$N_REANNOTATE: the other runs did not reach the last generation (most stop early once they are clearly outside the size band). Step 10 still scores our full results, where this species has them."
fi

for run in ${RUNS[@]+"${RUNS[@]}"}; do    # (this form also works when RUNS is empty on bash < 4.4)
  if [[ -s $run/gen${GE}_LTR_depth0_clean_ltr.tsv ]]; then echo "$run: already done"; continue; fi
  echo "LTRquest on $run/gen${GE}_final.fasta"
  rm -rf $run/ltrquest && mkdir $run/ltrquest
  (cd $run/ltrquest && $LTRQUEST ltrquest --genome ../gen${GE}_final.fasta --proteins "$PROTEINS" --max-rounds 1 --run-sdust --reboundary --no-plots --threads $THREADS --out_prefix gen${GE}_LTR)
  $PRINTE samtools faidx $run/gen${GE}_final.fasta
  mv $run/ltrquest/gen${GE}_LTR_depth0_clean_ltr.tsv $run/
  rm -rf $run/ltrquest    # LTRquest's other files (about 30 MB per genome) are not needed
done
end_step
