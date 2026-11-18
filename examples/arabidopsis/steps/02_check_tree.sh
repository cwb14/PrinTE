#!/usr/bin/env bash
# Step 2: check that the dated tree's tip labels match the genome files, and
# measure the branch the simulation will follow.
set -euo pipefail
source "$(dirname "$0")/../config.sh"
start_step 02 "check the dated tree" genomes/tree.nwk

cp "$TREE" genomes/tree.nwk.tmp
$PRINTE printe-track1 check --newick genomes/tree.nwk.tmp --fasta-dir genomes
mv genomes/tree.nwk.tmp genomes/tree.nwk

echo "Tree (tip labels, branch lengths in millions of years):"
cat genomes/tree.nwk
MY=$($PRINTE printe-track1 branch --newick genomes/tree.nwk --ancestor "${ANCESTOR[@]}" --target "$TARGET")
echo "From the common ancestor of ${ANCESTOR[*]} to $TARGET: $MY million years"
end_step
