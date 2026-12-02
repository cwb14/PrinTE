# Ancestor → present, by hand

The commands of the [Ancestor → present](track1-past-to-present.md) guide, without the
tutorial's scripts: for when you run each step yourself, on your own cluster, or with LTR-RT
tables you already have. The [Arabidopsis tutorial](../examples/arabidopsis/) runs these same
steps for you and shows what each one prints.

**Runs on** a Linux server or cluster with [Apptainer](https://apptainer.org), like the guide.

[Back to the guide](track1-past-to-present.md) · [Back to the README](../README.md)

---

**Goal:** reconstruct the genome and TE state of a clade's common ancestor, build it as a
burn-in, and evolve it forward until the simulation resembles the **real** present-day genome.
Because the real genome is ground truth, you can score the fit and ask whether TE activity
**increased or decreased** along the branch.

You should already have a **time-scaled Newick tree** (`tree.nwk`) and **each tip's genome
FASTA** (`<tip>.fa`, where `<tip>` is the exact tip name in the tree). First check that the
tree and the genomes agree: `printe-track1 check --newick tree.nwk --fasta-dir .` stops and
names every tree tip without a `<tip>.fa` and every `.fa` without a tip. It counts every `.fa`
in the folder, so run it while the folder holds only the genomes. Then run
[LTR_peel](ltr-annotation.md) on each tip's genome with `--out_prefix <tip>` to produce, per
tip, an LTR-RT table `<tip>_depth0_clean_ltr.tsv` (age = the `p_dist` column, read by name) and
an LTR-RT FASTA `<tip>_depth0_clean_ltr.fa`. So each tip has three files (genome, table, LTR-RT
FASTA) which drive the three reconstructions below. (Distance trees can be time-scaled with a
tool such as [PATHd8](https://www2.math.su.se/PATHd8/).)

### Step 1 - reconstruct the ancestor

Two R scripts run `phytools::fastAnc` over the tree; the `PrinTE` environment has R and every
package they need. From the container, run them as
`apptainer exec printe.sif Rscript /opt/printe/R/<script>.R ...`. **File-naming/placement matters:**

- `ancestral_reconstruction_gs.R` looks for each tip's file as `<tip_label><suffix>` **in the
  same directory as the Newick** (`<tip>` is the exact tip string in the tree).
- `ancestral_reconstruction_ltr_age.R` looks for `<tip_label><suffix>` **in the current working
  directory** - so run it from where those files live.

The commands below write `R/...`, the scripts' place in your PrinTE clone; from another folder,
give their full path (`/path/to/PrinTE/R/...`).

```bash
# (a) Ancestral GENOME size  -> needs one genome FASTA per tip, named <tip>.fa, next to tree.nwk.
Rscript R/ancestral_reconstruction_gs.R \
    --newick tree.nwk --suffix .fa --out ancestral_genome_size --label_nodes

# (b) Ancestral LTR-RT size  -> needs each tip's LTR-RT FASTA (LTR_peel's <tip>_depth0_clean_ltr.fa)
#     next to tree.nwk; the script sums their bp.
Rscript R/ancestral_reconstruction_gs.R \
    --newick tree.nwk --suffix _depth0_clean_ltr.fa --out ancestral_ltrrt_size --label_nodes \
    --legend_title "Intact LTR-RT Size (Mb)"

# (c) Ancestral LTR-RT AGE distribution  -> run from the dir holding each tip's LTR table
#     (LTR_peel's <tip>_depth0_clean_ltr.tsv; the age, 0-1, is in the column named p_dist,
#     which the script finds by name; change it with --pdist_col).
Rscript R/ancestral_reconstruction_ltr_age.R \
    --newick tree.nwk --suffix _depth0_clean_ltr.tsv
```

(`gs.R` needs `samtools` on PATH and builds `<file>.fai` automatically. `ltr_age.R` runs
`python -m printe.grid.summary_stats`, so run it in the `PrinTE` environment (or pass
`--summary_path` to another copy), and bins ages with defaults `--bins 50 --bin_max 0.15`.)

**Find your node.** `gs.R` writes `ancestral_genome_size.contMap.pdf` (node numbers show only
with `--label_nodes`) and `ancestral_genome_size.ancestral_genome_sizes.tsv`. `ltr_age.R` writes
`tree_with_node_ids.pdf` and `node_map.tsv` (each internal node → its full set of descendant
tips). Open a PDF to look at the tree, or let the helper find the smallest clade that holds your
tips, and **use that node number consistently below**:

```bash
NODE=$(printe-track1 node --node-map node_map.tsv --tips Chis Atha)
```

### Step 2 - turn the reconstruction into PrinTE inputs

`printe-track1 burnin-args` reads the two `gs.R` tables and the age bins for your node. It writes
the `-mb` file (age bins as `bin_start`, `bin_end`, `frequency`) and prints the burn-in size and
intact-LTR-RT percent as shell lines:

```bash
printe-track1 burnin-args \
    --sizes ancestral_genome_size.ancestral_genome_sizes.tsv \
    --ltr-sizes ancestral_ltrrt_size.ancestral_genome_sizes.tsv \
    --bins ancestral_summary_bins.tsv --node "$NODE" \
    --out-bins ancestral.LTR.bins.freq
# SIZE=180.27Mb            -> -sz   (genome size, with the Mb suffix -sz needs)
# ITP=16.629               -> -itp  (intact-LTR-RT percent of the genome)
# SIZE_CI_BP=170000000-190000000   (confidence interval of the ancestral size, in bp)
```

Put the `SIZE=` and `ITP=` lines into shell variables (`eval "$(printe-track1 burnin-args ...)"`
does it). Given a living genome instead (`--genome` and its `--ltr-table`), the same command gives
the burn-in of its digital replica ([Present → future](track2-present-to-future.md#with-printe)). Optionally, replace the bundled ratios file (Step 3) with one built from your tips' own LTR
superfamilies: `printe-track1 ratios --ltr-tables <tip>_depth0_clean_ltr.tsv ... --filler
MITE/DTA -o ratios.tsv` pools the tables (they must have LTR_peel's header; the
command refuses a table without one), weights each superfamily (the `class/superfamily` after `#`
in `seq_id`) by its share of elements (table rows) and adds a row for a fragmented-only filler
superfamily. The weights are per-insertion draw probabilities (PrinTE draws one superfamily per new
insertion, then a random library member of that superfamily), so element-count shares make the
simulated mix match the real one; `--weights bp` gives bp shares instead, which over-weight
long superfamilies. Use these ratios only with a library that holds every superfamily they
name, the filler included: PrinTE gives a superfamily with no member in the library no
insertions, with a warning, and its weight goes to the others. So build the library from the
same LTR_peel runs (their `<tip>_depth0_clean_ltr.fa`, see
[Annotating LTR-RTs](ltr-annotation.md)) and add the
filler's sequences, as the [tutorial](../examples/arabidopsis/) does in its Step 5; the bundled
library, for one, has no `mixture` superfamily, which LTR_peel tables can name.

The time the simulation must cover is the sum of branch lengths from the ancestor down to the
tip you want to match: `printe-track1 branch --newick tree.nwk --ancestor Chis Atha --target
Chis` prints it in Myr.

### Step 3 - build the ancestor as a burn-in

```bash
# the bundled ratios file, wherever PrinTE was installed
RATIOS=$(python -m printe.paths ratios_ltr_only.tsv)

printe --burnin_only \
    -sz "$SIZE" -P 20 -itp "$ITP" -ftp 50 \
    -mb ancestral.LTR.bins.freq \
    -m 2e-9 -TsTv 2.0 --ex_LTR \
    -cl lib_clean.fa -r "$RATIOS" -t 16
```

`-sz`, `-itp`, and `-mb` come from Step 2 (`$SIZE`, `$ITP`, `ancestral.LTR.bins.freq`). `-P` is
the percent of the genome made of genes (coding sequence); use your target species' value. Leave
it out and PrinTE places every bundled gene, which swamps a small genome. `-ftp` is the **fragmented**-TE percent - it is *not*
reconstructed above (the gs.R/ltr_age.R steps cover intact LTR-RTs only), so estimate it from
your clade's present-day fragment + solo load, or use it as filler/deletion substrate. `-cl
lib_clean.fa` is the cleaned TE library. Make it from your tips' own LTR-RTs, as the
tutorial's [Step 5](../examples/arabidopsis/README.md#step-5-build-the-te-library) does (see
also [Annotating LTR-RTs](ltr-annotation.md)), so the ancestor carries your clade's elements;
or process any RepeatMasker-style library once with a throwaway burn-in, as
[Grid search](grid-search.md) shows.

### Step 4 - benchmark, evolve, and fit

Optionally [benchmark](benchmarking.md) the burn-in (run your LTR pipeline on
`burnin.fasta`; a high recall on a genome with a known TE landscape means later mismatches reflect
**biology**, not annotation error). Then use the [grid search](grid-search.md)
to find the insertion/deletion rates (and `sr`, `k`) whose terminal genome best matches the real
one. Give the search the real genome's size in bp (a `.fai` index of the FASTA works for the
scorer); only runs whose final genome falls inside your size band count as hits.

**Interpret.** The best-fit rates are your estimate of TE turnover along the branch. Compare them
to the ancestral and present-day TE loads to decide whether activity rose or fell - and use the
ancestral reconstruction to motivate which hypothesis (increasing vs decreasing rate) to test.

---
