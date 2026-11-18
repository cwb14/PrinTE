#!/usr/bin/env bash
# Step 10: score how closely each run matches TARGET (LTR-RT ages and genome size), and
# plot the fit. With our full results for this species and branch (FULL=0), your runs
# from steps 8 and 9 are scored next to them; with FULL=1, or without full results,
# your own search is scored on its own.
set -euo pipefail
source "$(dirname "$0")/../config.sh"
start_step 10 "score the fit to $TARGET" score/composite_full.tsv score/fit.png
if [[ ! -s search/search_state.json ]]; then
  echo "ERROR: step 8 has not run (no work/search/search_state.json); run it first" >&2
  exit 1
fi
GE=$($PRINTE python -c 'import json; print(json.load(open("search/search_state.json"))["ge"])')   # generations, set in step 8
# Our full search, as shipped: for every run on target, its final genome's index (.fai) and
# LTR-RT table, plus manifest.tsv naming the target, ancestor and generations it was made for
# (about 19 MB, so it is a release file: downloaded once and checked against full_results/full_results.sha256)
BUNDLE=$EXAMPLE_DIR/full_results/full_results.tar.gz
BUNDLE_URL=${BUNDLE_URL:-https://github.com/cwb14/PrinTE/releases/download/v1.0.4/full_results.tar.gz}
BUNDLE_SHA=$EXAMPLE_DIR/full_results/full_results.sha256
# Without the file in full_results/, fetch it once into work/. Either copy must match its checksum.
# (Without a checksum file there is nothing to fetch or check, and your own search is scored.)
if [[ $FULL != 1 && -s $BUNDLE_SHA ]]; then
  if [[ ! -s $BUNDLE ]]; then
    BUNDLE=$WORK/full_results.tar.gz
    if [[ ! -s $BUNDLE ]]; then
      echo "Downloading our full results from $BUNDLE_URL"
      if ! curl -fsSL --connect-timeout 30 --retry 3 -o "$BUNDLE.part" "$BUNDLE_URL"; then
        rm -f "$BUNDLE.part"
        echo "ERROR: could not download our full results ($BUNDLE_URL); check your connection and rerun this step, or set FULL=1 to score only your own search" >&2
        exit 1
      fi
      mv "$BUNDLE.part" "$BUNDLE"
    fi
  fi
  if [[ $(sha256sum "$BUNDLE" | cut -d' ' -f1) != $(cut -d' ' -f1 "$BUNDLE_SHA") ]]; then
    [[ $BUNDLE == "$WORK"/* ]] && rm -f "$BUNDLE"   # a bad download is dropped so a rerun fetches it again
    echo "ERROR: $BUNDLE failed its checksum (a cut-off or changed download); rerun this step to download it again, or set FULL=1 to score only your own search" >&2
    exit 1
  fi
fi

# Work in a temporary folder; it becomes score/ only when every command succeeded.
rm -rf score.tmp && mkdir score.tmp && cd score.tmp
if [[ $FULL != 1 && -s $BUNDLE ]]; then
  RUNS=full LABEL="our full search"
  mkdir full && tar -xzf "$BUNDLE" -C full
  if [[ ! -s full/manifest.tsv ]]; then
    echo "ERROR: $BUNDLE has no manifest.tsv, so it cannot be matched to this species; set FULL=1 to score your own search" >&2
    exit 1
  fi
  # Our results fit only the species and branch they were made for
  read -r m_target m_ancestor m_ge < <(awk -F'\t' 'NR == 1 {for (i = 1; i <= NF; i++) c[$i] = i; next}
    NR == 2 {print $c["target"], $c["ancestor"], $c["ge"]}' full/manifest.tsv)
  m_ancestor=$(tr ',' '\n' <<< "$m_ancestor" | LC_ALL=C sort | paste -sd, -)
  ancestor=$(printf '%s\n' "${ANCESTOR[@]}" | LC_ALL=C sort | paste -sd, -)
  if [[ $m_target != "$TARGET" || $m_ancestor != "$ancestor" || $m_ge != "$GE" ]]; then
    echo "ERROR: our full results were made for TARGET=$m_target, ANCESTOR=$m_ancestor, $m_ge generations;" \
         "this run has TARGET=$TARGET, ANCESTOR=$ancestor, $GE generations. Set FULL=1 to score your own search." >&2
    exit 1
  fi
else
  RUNS=../search LABEL="your search"
  if [[ $FULL == 1 ]]; then echo "FULL=1: scoring your own search"; else echo "No full results here ($BUNDLE): scoring your own search"; fi
fi

# Distance from TARGET: LTR-RT age distribution (weight 10) plus genome size (weight 1);
# LTR-RT count and bp are reported but carry weight 0 (ALPHAS in config.sh). A run without a re-annotated
# genome (step 9) gets the worst score.
if ! ls $RUNS/insertion_rates_*/gen${GE}_LTR_depth0_clean_ltr.tsv &> /dev/null; then
  echo "ERROR: no run in $RUNS can be scored: none has a re-annotated genome; run step 9 first" >&2
  exit 1
fi
$PRINTE printe-score --pattern "$RUNS/insertion_rates_*" --ref-tsv ../ltr/${TARGET}_depth0_clean_ltr.tsv --ref-fasta ../genomes/${TARGET}.fa.fai \
  --gen-prefix gen${GE}_final.fasta.fai --exp-tsv-name gen${GE}_LTR_depth0_clean_ltr.tsv --dist-metric rms --alphas $ALPHAS --pdist-col p_dist \
  --output composite_full.tsv --threads $THREADS
SCORED=$(awk -F'\t' 'NR > 1 && $10 > 0' composite_full.tsv | wc -l)    # runs with a score of their own
if [[ $RUNS == full ]]; then
  # The same for your runs from steps 8 and 9
  if ls ../search/insertion_rates_*/gen${GE}_LTR_depth0_clean_ltr.tsv &> /dev/null; then
    $PRINTE printe-score --pattern '../search/insertion_rates_*' --ref-tsv ../ltr/${TARGET}_depth0_clean_ltr.tsv --ref-fasta ../genomes/${TARGET}.fa.fai \
      --gen-prefix gen${GE}_final.fasta.fai --exp-tsv-name gen${GE}_LTR_depth0_clean_ltr.tsv --dist-metric rms --alphas $ALPHAS --pdist-col p_dist \
      --output composite_yours.tsv --threads $THREADS
  else
    echo "None of your own runs was re-annotated in step 9, so only our full results are scored."
    head -1 composite_full.tsv > composite_yours.tsv
  fi
else
  head -1 composite_full.tsv > composite_yours.tsv    # your runs are the search itself
fi

echo "Best 5 fits of $LABEL (lowest Composite = closest to $TARGET):"
{ head -1 composite_full.tsv; awk -F'\t' 'NR > 1 && $10 > 0' composite_full.tsv | sort -t$'\t' -k20,20g | awk 'NR <= 5'; } | cut -f 1-6,9,10,15,20
if [[ $RUNS == full ]]; then
  echo "Your runs:"
  awk -F'\t' 'NR == 1 || $10 > 0' composite_yours.tsv | cut -f 1-6,9,10,15,20
fi

# Fit maps: the score over every pair of parameters, plus a sensitivity report (needs 3 scored runs)
if (( SCORED >= 3 )); then
  $PRINTE python -m printe.grid.contour_plot --input composite_full.tsv --output contour_full.pdf --log_params --highlight_top_pct 5
else
  echo "Only $SCORED scored run(s): too few for fit maps, so contour_full.pdf is skipped."
fi
# The fit map with your runs, and the best fit's LTR-RT ages next to TARGET's
BEST=$(awk -F'\t' 'NR > 1 && $10 > 0' composite_full.tsv | sort -t$'\t' -k20,20g \
  | awk -F'\t' 'NR == 1 {printf "insertion_rates_%s_deletion_rates_%s_solo_ratio_%s_length_bias_%s", $1, $2, $3, $4}')
$PRINTE python "$EXAMPLE_DIR/plots.py" fit --composite composite_full.tsv --composite-label "$LABEL" --yours composite_yours.tsv \
  --ref-tsv ../ltr/${TARGET}_depth0_clean_ltr.tsv --best-tsv $RUNS/$BEST/gen${GE}_LTR_depth0_clean_ltr.tsv \
  --mut-rate $MUT_RATE --gen-time $GEN_TIME -o fit.png

cd .. && rm -rf score && mv score.tmp score
end_step
