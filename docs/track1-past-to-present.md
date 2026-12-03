# Ancestor → present: estimate past TE activity in your clade

Rebuild the common ancestor of your species, evolve it forward to a living species, and find
the TE insertion and deletion rates that reproduce that species' genome, as the paper did.

The [Arabidopsis tutorial](../examples/arabidopsis/) runs every step on five species in about
2 hours, unattended, and is built to be copied for your own species. This page tells you what
to gather, how to adapt the tutorial and how to read your result.

**Runs on** a Linux server or cluster with [Apptainer](https://apptainer.org), not a laptop:
its tools come as Linux container images, and the tutorial keeps 16 cores busy for 2 hours
(your own clade: days).

[Back to the README](../README.md)

---

## What you get

![The tutorial's result: the dated tree colored by genome size, with the rebuilt ancestor circled (a); the ancestor's LTR-RT ages (b); the fit score over insertion and deletion rate (c); the LTR-RT ages of the living species and of the best fit (d); the settings of the best fit and of the best 5% of runs (e–h)](../examples/arabidopsis/img/fit.png)

- **The ancestor** (a, b): its genome size with a 95% interval, how much of it was intact LTR
  retrotransposons (LTR-RTs), and their age profile.
- **The rates** (c, e–h): the TE insertion and deletion rates (per bp per generation), the
  solo-LTR % (the share of deleted LTR-RTs that leave one LTR behind) and the length bias (how
  much more often long TEs are deleted) whose simulations end closest to your living species,
  and how tightly the data pin each one down.
- **A check of the fit** (d): the LTR-RT ages of the best simulation next to the real genome's.

The figure is the tutorial's result, drawn by its last step as in the paper's Fig. 7.

## What you need

| | |
|---|---|
| **Genomes** | One FASTA per species, for several related species including the living one you fit to (the tutorial uses 5). Whole genomes, or the same matching chromosomes in every species. More species, especially ones that branch off near the ancestor, pin the ancestor down better. |
| **A dated tree** | Newick, with branch lengths in millions of years and tip names equal to your FASTA names (`Chis` for `Chis.fa`). No tree yet? See [No dated tree yet?](#no-dated-tree-yet) |
| **Proteins** | A protein FASTA of your species or a close relative, so genes are not called LTR-RTs. The *A. thaliana* proteins bundled with PrinTE work for most plants. |
| **Five numbers** | From the literature or your own annotation: the mutation rate (per bp per generation), the generation time (years), the transition/transversion ratio, the % of the genome in genes and the % in TE fragments ([how to work them out](../examples/arabidopsis/README.md#step-6-build-the-ancestor-genome-the-burn-in)). |
| **A computer** | Linux with [Apptainer](https://apptainer.org). For the tutorial: 16 cores, 16 GB of memory and 12 GB of disk. |

## Time, memory and disk

- **The tutorial:** about 2 hours on 16 cores, nearly all unattended. It uses one chromosome
  per species and 10 trial simulations.
- **Your own clade:** days on a server. The tutorial's full search, 1,100 simulations of a
  45 Mb ancestor over 8.9 million years, took about 50 thread-hours. Finding the LTR-RTs in
  the ~200 simulated genomes that end at the right size takes about 30 more hours on 16 cores
  (LTR_peel took a median of 18 min per genome on 8 threads).
  Both grow with genome size and repeat content, and the simulations also with the number of
  generations.
- **Memory and disk for the search:** each round runs its simulations side by side on your
  machine, at most `THREADS` at a time, each needing about 4 times your genome's size in
  memory. Budget runs at a time × 4 × genome size (100 at a time of a 400 Mb genome: about
  160 GB). Each run also saves
  its genome every `ST` generations until the round ends, about `N_RUNS` × (generations ÷ `ST`)
  × genome size of disk (the tutorial's 10 small runs, 20 saves each, used 7.2 GB). For a big
  genome, run fewer simulations per round (`N_RUNS`) or save less often (a larger `ST`).
- **Big genomes:** the ancestor's genes come from the 28.6 Mb of *A. thaliana* coding sequence
  bundled with PrinTE. Above about 143 Mb at the tutorial's 20% genes, the ancestor gets a
  smaller gene share than you asked for, with a warning (`Using all available CDS`).

## The easy way: copy the tutorial

1. **Run the tutorial once**, as it is. It proves that every tool runs on your machine and shows
   you what each step's output looks like ([Run it](../examples/arabidopsis/README.md#run-it)):

   ```bash
   git clone --depth 1 --branch v1.0.4 https://github.com/cwb14/PrinTE.git
   cd PrinTE/examples/arabidopsis
   bash run_all.sh
   ```

2. **Start a folder for your species.** Make a new folder that holds the tutorial's scripts but
   not its results, with the commands in the tutorial's
   [Use your own species](../examples/arabidopsis/README.md#use-your-own-species). Do not copy
   the tutorial's `work/` folder, and do not rerun the tutorial's own folder with a new
   `config.sh`: every step skips itself when its output exists, so you would silently keep the
   *Arabidopsis* tree, ancestor and fit. Put your FASTAs in `work/genomes/` and edit
   `config.sh`, the only file you change: your species, tree, proteins, five numbers and
   `THREADS`. Add every folder that holds your input files to `BINDS`, since a container sees
   only the folders you list. Each step's **For your species** part says what to supply.
3. **Check the annotator.** Run Steps 0–7 (`bash run_all.sh --until 07`). Step 7 scores LTR_peel
   on your simulated ancestor, where every LTR-RT is known; go on only if its F1 is about 0.9 or
   more ([Step 7](../examples/arabidopsis/README.md#step-7-check-ltr_peel-on-the-simulated-ancestor)).
4. **Run the search with `FULL=1`.** Set `FULL=1` in `config.sh` *before* Step 8 runs, then run
   `bash run_all.sh --from 08`. Step 8 evolves the ancestor under many candidate rates, in
   rounds, until 200 simulations end at your species' size; Steps 9 and 10 annotate and score
   them. With the default `FULL=0`, Step 8 searches the tutorial's narrow ranges, which were set
   for *C. hispida*, and its "best fit" means nothing for your species. If that happened,
   delete `work/search` and `work/score`, set `FULL=1` and run `--from 08` again.
5. **Read your result** ([below](#reading-your-result)).

## The steps at a glance

| | What happens | Tool | Tutorial step |
|---|---|---|---|
| 1 | Find the intact LTR-RTs in each genome and measure their ages | LTR_peel | [Step 3](../examples/arabidopsis/README.md#step-3-find-the-ltr-rts-in-each-genome) |
| 2 | Rebuild the ancestor: its genome size, LTR-RT content and age profile | R (phytools), `printe-track1` | [Step 4](../examples/arabidopsis/README.md#step-4-rebuild-the-ancestor) |
| 3 | Build a TE library from your species' own LTR-RTs | Kmer2LTR, `printe-track1 ratios` | [Step 5](../examples/arabidopsis/README.md#step-5-build-the-te-library) |
| 4 | Build the ancestor as a simulated genome | `printe --burnin_only` | [Step 6](../examples/arabidopsis/README.md#step-6-build-the-ancestor-genome-the-burn-in) |
| 5 | Check that LTR_peel finds the LTR-RTs of the simulated ancestor | `printe-benchmark` | [Step 7](../examples/arabidopsis/README.md#step-7-check-ltr_peel-on-the-simulated-ancestor) |
| 6 | Evolve the ancestor under many candidate rates | `printe-grid` | [Step 8](../examples/arabidopsis/README.md#step-8-evolve-the-ancestor-toward-chis) |
| 7 | Find the LTR-RTs in the simulated genomes that ended at the right size | LTR_peel | [Step 9](../examples/arabidopsis/README.md#step-9-find-the-ltr-rts-in-the-evolved-genomes) |
| 8 | Score each simulation against the real genome, and plot the fit | `printe-score` | [Step 10](../examples/arabidopsis/README.md#step-10-score-the-fit) |

Before these, the tutorial downloads the tools and genomes and checks the tree (Steps 0–2).

## Reading your result

Step 10 writes its tables and figures to `work/score/` and prints a summary.

- **The best-fit rates** are the top row of `composite_full.tsv` sorted by its `Composite`
  column, the distance from your species (lower is closer): insertion rate, deletion rate,
  solo-LTR % and length bias.
- **How tightly each is pinned down.** In the fit map (`fit.png` panel c, and
  `contour_full.pdf`) and the best-5% panels (e–h), a setting that the best runs share is
  constrained; one spread across its whole range is not. In the tutorial, genome size tied
  the insertion rate to the deletion rate, the LTR-RT ages favored the runs that delete, and
  solo-LTR % and length bias stayed open.
- **Compare content, not just size.** Check the LTR-RT count, bp and ages of the best fits
  against your species (Step 10's summary, and panel d). In the tutorial the simulations matched
  *C. hispida*'s size but carried 2.5 times its intact LTR-RTs; if yours do the same, the rate
  describes the model rather than the plant.
- **State your judgment calls** when you report: generation time, mutation rate, gene and
  fragment %, the size band, and the ancestor's size, which is one estimate inside a wide
  interval. The rates scale with the tree's dates.

The tutorial's [What the fit tells you](../examples/arabidopsis/README.md#what-the-fit-tells-you)
reads a real result in full, with its caveats.

## No dated tree yet?

PrinTE does not build trees. This is how we built the tutorial's
([details](../examples/arabidopsis/README.md#step-2-check-the-dated-tree)):

1. **Find single-copy genes.** [compleasm](https://github.com/huangnengCSU/compleasm) finds the
   BUSCO genes of your lineage (genes expected once per genome) in each genome; keep those found
   once in every species.
2. **Align** each gene's proteins with [MAFFT](https://mafft.cbrc.jp/alignment/software/) and
   trim the alignments with [trimAl](https://trimal.readthedocs.io/).
3. **Build one maximum-likelihood tree** from all the alignments with
   [IQ-TREE](https://iqtree.github.io/), a substitution model for each gene, and root it on the
   species that branched off first.
4. **Date it** with [PATHd8](https://www2.math.su.se/PATHd8/), fixing at least one split of known
   age, such as a fossil or a published divergence time. Our input and output:
   [arab_At4.pathd8.in](../examples/arabidopsis/data/arab_At4.pathd8.in) and
   [arab_At4.time.nwk](../examples/arabidopsis/data/arab_At4.time.nwk).

Name the tips as your FASTAs are named. Step 2 of the tutorial checks that they match and
measures the branch to your living species.

## Do it by hand

To run the steps without the tutorial's scripts, on your own cluster or with LTR-RT tables you
already have: [Ancestor → present, by hand](track1-by-hand.md). The search on its own, with
local and SLURM launchers, is in [Grid search](grid-search.md); LTR_peel and species-specific
libraries are in [Annotating LTR-RTs](ltr-annotation.md).
