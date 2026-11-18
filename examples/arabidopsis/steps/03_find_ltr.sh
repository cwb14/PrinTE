#!/usr/bin/env bash
# Step 3: find the intact LTR retrotransposons (LTR-RTs) in each genome with
# LTRquest, count them, and plot their ages.
set -euo pipefail
source "$(dirname "$0")/../config.sh"
outputs=(ltr/ages.png)
for tip in "${SPECIES[@]}"; do outputs+=(ltr/${tip}_depth0_clean_ltr.tsv ltr/${tip}_depth0_clean_ltr.fa); done
start_step 03 "find LTR-RTs in each genome" "${outputs[@]}"
mkdir -p ltr && cd ltr

# A. thaliana proteins, bundled in the PrinTE image (the default PROTEINS in config.sh)
if [[ ! -s TAIR10.pep.fa.gz ]]; then
  $PRINTE cat "$($PRINTE python -m printe.paths TAIR10.pep.fa.gz)" > TAIR10.pep.fa.gz.tmp
  mv TAIR10.pep.fa.gz.tmp TAIR10.pep.fa.gz
fi

for tip in "${SPECIES[@]}"; do
  [[ -s ${tip}_depth0_clean_ltr.tsv && -s ${tip}_depth0_clean_ltr.fa ]] && continue
  echo "LTRquest on $tip"
  # LTRquest writes many files, so it runs in a folder of its own (restarted from scratch if a run was cut short)
  rm -rf "$tip" && mkdir "$tip"
  (cd "$tip" && $LTRQUEST ltrquest --genome ../../genomes/$tip.fa --proteins "$PROTEINS" --max-rounds 1 --run-sdust --reboundary --no-plots --threads $THREADS --out_prefix $tip)
  mv $tip/${tip}_depth0_clean_ltr.fa .
  mv $tip/${tip}_depth0_clean_ltr.tsv .
done

# Count and total length (bp, from the seq_len column) of the intact LTR-RTs in each genome
printf 'species\tLTR_RTs\tLTR_RT_bp\tgenome_bp\tpercent_of_genome\n' > ltr_summary.tsv
for tip in "${SPECIES[@]}"; do
  genome_bp=$(awk '{bp += $2} END {printf "%.0f", bp}' ../genomes/$tip.fa.fai)
  awk -F'\t' -v sp=$tip -v g=$genome_bp 'NR == 1 {for (i = 1; i <= NF; i++) if ($i == "seq_len") c = i; next}
    !/^#/ {n++; bp += $c}
    END {if (!c) {print FILENAME ": no seq_len column" > "/dev/stderr"; exit 1}
         printf "%s\t%d\t%.0f\t%.0f\t%.2f\n", sp, n, bp, g, 100 * bp / g}' ${tip}_depth0_clean_ltr.tsv
done >> ltr_summary.tsv
cat ltr_summary.tsv

tables=(); for tip in "${SPECIES[@]}"; do tables+=(${tip}_depth0_clean_ltr.tsv); done
$PRINTE python "$EXAMPLE_DIR/plots.py" ages --ltr-tables "${tables[@]}" --mut-rate $MUT_RATE --gen-time $GEN_TIME -o ages.png
end_step
