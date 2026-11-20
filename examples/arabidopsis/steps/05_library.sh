#!/usr/bin/env bash
# Step 5: build the TE library that new insertions are drawn from, and the
# ratios file that says how often each TE superfamily is drawn.
set -euo pipefail
source "$(dirname "$0")/../config.sh"
start_step 05 "build the TE library and its ratios" lib/lib_clean.fa lib/ratios.tsv

# Work in a temporary folder; it becomes lib/ only when every command succeeded.
rm -rf lib.tmp && mkdir lib.tmp && cd lib.tmp

# "Perfect" LTR-RTs: copies whose two LTRs are identical, as if freshly inserted (age zero)
for tip in "${SPECIES[@]}"; do
  $KMER2LTR ../ltr/${tip}_depth0_clean_ltr.fa -o ${tip}_k2l.tsv --perfect-ltr-rt 5p -t $THREADS
done

# One MITE family supplies the TE fragments of the burn-in. It is not an LTR-RT, but nearby
# fragments can look like the two LTRs of one copy; LTRquest's false-positive check masks
# them (step 7). Take the first $FILLER record of PrinTE's bundled library.
$PRINTE cat "$($PRINTE python -m printe.paths maize_rice_arab_curated_TE.lib.gz)" | gzip -dc \
  | awk -v f="$FILLER" '/^>/ {n = split($1, a, "#"); keep = !found && n > 1 && a[n] == f; found = found || keep} keep' > filler.fa
if [[ ! -s filler.fa ]]; then
  echo "ERROR: no #$FILLER record in PrinTE's bundled library; set FILLER in config.sh" >&2
  exit 1
fi
echo "Filler: $(head -1 filler.fa)"

for tip in "${SPECIES[@]}"; do cat ${tip}_k2l.perfect_5p.fa; done > lib.fa
cat filler.fa >> lib.fa
# PrinTE wants only A, C, G and T: other letters (N, IUPAC codes) become T
$PRINTE python -m printe.util.fix_non_ATGC lib.fa > lib_clean.fa

# Weight of each LTR superfamily = its share of the intact LTR-RTs that step 3 found in
# the same species, counted as elements; the filler only supplies fragments
TABLES=()
for tip in "${SPECIES[@]}"; do TABLES+=("../ltr/${tip}_depth0_clean_ltr.tsv"); done
$PRINTE printe-track1 ratios --ltr-tables "${TABLES[@]}" --filler $FILLER -o ratios.tsv

cd .. && rm -rf lib && mv lib.tmp lib
echo "Library: $(grep -c '^>' lib/lib_clean.fa) sequences; ratios.tsv:"
cat lib/ratios.tsv
end_step
