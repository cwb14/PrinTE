#!/usr/bin/env bash
# Step 6: build the ancestor as a simulated genome (the burn-in): genes, intact
# LTR-RTs with the reconstructed age profile, and TE fragments.
set -euo pipefail
source "$(dirname "$0")/../config.sh"
start_step 06 "build the ancestor genome (burn-in)" burnin/burnin.fasta burnin/burnin.bed burnin/burnin.stat

# Work in a temporary folder; it becomes burnin/ only when PrinTE succeeded.
rm -rf burnin.tmp && mkdir burnin.tmp && cd burnin.tmp
source ../anc/ancestor.env    # SIZE: genome size; ITP: % of the genome in intact LTR-RTs
$PRINTE printe --burnin_only --cds_percent $CDS_PERCENT -sz $SIZE -itp $ITP -ftp $FRAG_PERCENT -mb ../anc/ancestor.LTR.bins.freq \
  -m $MUT_RATE -TsTv $TSTV --ex_LTR -r ../lib/ratios.tsv -cl ../lib/lib_clean.fa -t $THREADS --seed $SEED

cd .. && rm -rf burnin && mv burnin.tmp burnin
cat burnin/burnin.stat
end_step
