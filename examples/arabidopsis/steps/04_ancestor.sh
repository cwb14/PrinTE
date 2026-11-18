#!/usr/bin/env bash
# Step 4: reconstruct the common ancestor of ANCESTOR on the dated tree: its
# genome size, its intact LTR-RT content, and the age profile of its LTR-RTs.
set -euo pipefail
source "$(dirname "$0")/../config.sh"
start_step 04 "rebuild the ancestor of ${ANCESTOR[*]}" anc/ancestor.env anc/ancestor.LTR.bins.freq

# Work in a temporary folder; it becomes anc/ only when every command succeeded.
rm -rf anc.tmp && mkdir anc.tmp && cd anc.tmp
# The R scripts look for <tip><suffix> next to the tree, so link the inputs in here.
ln -s ../genomes/tree.nwk .
for tip in "${SPECIES[@]}"; do
  ln -s ../genomes/$tip.fa ../genomes/$tip.fa.fai ../ltr/${tip}_depth0_clean_ltr.fa ../ltr/${tip}_depth0_clean_ltr.tsv .
done

# Genome size, then intact LTR-RT bp, at every ancestral node (log scale, with a 95% interval)
$PRINTE Rscript /opt/printe/R/ancestral_reconstruction_gs.R --newick tree.nwk --suffix .fa --out ancestral_genome_size --highlight "${ANCESTOR[0]},${ANCESTOR[1]}"
$PRINTE Rscript /opt/printe/R/ancestral_reconstruction_gs.R --newick tree.nwk --suffix _depth0_clean_ltr.fa --out ancestral_ltrrt_size --highlight "${ANCESTOR[0]},${ANCESTOR[1]}" --legend_title "Intact LTR-RT Size (Mb)"
# LTR-RT age (p-distance) profile at every ancestral node; also writes node_map.tsv
$PRINTE Rscript /opt/printe/R/ancestral_reconstruction_ltr_age.R --newick tree.nwk --suffix _depth0_clean_ltr.tsv

# The node where ANCESTOR's two lineages meet, and the burn-in settings for it
NODE=$($PRINTE printe-track1 node --node-map node_map.tsv --tips "${ANCESTOR[@]}")
$PRINTE printe-track1 burnin-args --sizes ancestral_genome_size.ancestral_genome_sizes.tsv --ltr-sizes ancestral_ltrrt_size.ancestral_genome_sizes.tsv \
  --bins ancestral_summary_bins.tsv --node $NODE --out-bins ancestor.LTR.bins.freq > ancestor.env
echo "NODE=$NODE" >> ancestor.env

cd .. && rm -rf anc && mv anc.tmp anc
echo "Ancestor: SIZE = genome size, ITP = % of it in intact LTR-RTs, SIZE_CI_BP = 95% interval of the size (bp), NODE = tree node"
cat anc/ancestor.env
end_step
