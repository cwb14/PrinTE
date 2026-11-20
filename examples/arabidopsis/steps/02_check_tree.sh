#!/usr/bin/env bash
# Step 2: check that the dated tree's tip labels match the genome files, and
# measure the branch the simulation will follow.
set -euo pipefail
source "$(dirname "$0")/../config.sh"
start_step 02 "check the dated tree" genomes/tree.nwk

cp "$TREE" genomes/tree.nwk.tmp
$PRINTE printe-track1 check --newick genomes/tree.nwk.tmp --fasta-dir genomes
# Measure the branch before saving the tree: a mistyped ANCESTOR or TARGET stops here, and
# the step is not marked done.
MY=$($PRINTE printe-track1 branch --newick genomes/tree.nwk.tmp --ancestor "${ANCESTOR[@]}" --target "$TARGET")
mv genomes/tree.nwk.tmp genomes/tree.nwk

echo "Tree (tip labels, branch lengths in millions of years):"
cat genomes/tree.nwk
echo "From the common ancestor of ${ANCESTOR[*]} to $TARGET: $MY million years"
end_step
