#!/usr/bin/env bash
# Step 7: run LTRquest on the simulated ancestor, where every LTR-RT's position is
# known, and score how many it finds (recall) and how many of its calls are real
# (precision).
set -euo pipefail
source "$(dirname "$0")/../config.sh"
start_step 07 "check LTRquest on the simulated ancestor" burnin/benchmark.txt
cd burnin

# Same LTRquest settings as step 3, in a folder of its own
if [[ ! -s burnin_depth0_clean_ltr.tsv ]]; then
  rm -rf ltrquest && mkdir ltrquest
  (cd ltrquest && $LTRQUEST ltrquest --genome ../burnin.fasta --proteins "$PROTEINS" --max-rounds 1 --no-plots --threads $THREADS --out_prefix burnin)
  mv ltrquest/burnin_depth0_clean_ltr.tsv .
fi

# A call is a hit when it and a true intact LTR-RT overlap by 90% of each one's length.
# Coordinates: LTRquest names each element chrom:start-end, 1-based with both ends included;
# PrinTE's BED is 0-based with the end excluded. printe-benchmark converts each call's start
# to 0-based before comparing, so a call of exactly a true element's span overlaps it fully.
$PRINTE printe-benchmark -pass_scn burnin_depth0_clean_ltr.tsv -bed burnin.bed -r 0.9 --printe-intact > benchmark.txt.tmp
mv benchmark.txt.tmp benchmark.txt
cat benchmark.txt
end_step
