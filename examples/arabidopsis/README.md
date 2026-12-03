# Arabidopsis tutorial: rebuild an ancestor and fit its TE rates

In this example PrinTE rebuilds the 8.9-million-year-old common ancestor of *Camelina hispida*
(Chis) and *Arabidopsis thaliana* (Atha), evolves it forward under many candidate rates of
transposable-element (TE) insertion and deletion, and finds which rates reproduce the size of
today's *C. hispida* chromosomes.

The fit rests on LTR retrotransposons (LTR-RTs), TEs whose every new copy carries two identical
long terminal repeats (LTRs), one at each end. The two LTRs then mutate independently, so their
difference dates the insertion. An intact LTR-RT still has both LTRs and the internal region
between them. To run in an afternoon, the example uses only *A. thaliana* chromosome 4 and the
matching chromosomes of four relatives.

![The dated tree colored by genome size, the rebuilt ancestor circled (a); the ancestor's LTR-RT ages (b); the fit score over insertion and deletion rate (c); LTR-RT ages of Chis and the best fit (d); the settings of the best fit and of the best 5% of runs (e–h)](img/fit.png)

The result, drawn by Step 10 as in the paper's
[Fig. 7](https://www.nature.com/articles/s41467-026-78884-0): PrinTE evolved the rebuilt
ancestor (circled, a) 1,100 times toward *C. hispida* (Chis). For this 45 Mb ancestor and 8.9
million years, a run that deletes little ends at Chis's size only if it inserts about
1.0 × 10⁻¹¹ TEs per bp per generation, and a run that deletes more must insert more (the
stripe in c). The runs that fit Chis's LTR-RT ages best are those that delete, whatever
their solo-LTR % and length bias (c, e–h). But the best fit carries 2.5 times as many intact
LTR-RTs as Chis, and older ones (d), as does every run on target (1.8 to 2.5 times; 1.7 to
1.9 times the bp). See [What the fit tells you](#what-the-fit-tells-you).

To use your own species, see [Use your own species](#use-your-own-species): you supply FASTAs,
a dated tree and a protein file, and edit config.sh. The
[Ancestor → present guide](../../docs/track1-past-to-present.md) lists what to gather, how long
it takes and how to read your result.

## What you need

- **A Linux server or cluster with [Apptainer](https://apptainer.org)** (or Singularity),
  which runs the two container images (single files that hold a program and all it needs):
  PrinTE, with R and samtools, and LTR_peel, which finds LTR-RTs. Check with
  `apptainer --version`; if it is missing,
  `mamba create -y -n apptainer -c conda-forge apptainer && conda activate apptainer` installs it without admin rights. The tutorial does not run on macOS or Windows; `run_all.sh`
  checks this first and stops, changing nothing, if something is missing.
- **16 or more cores and 16 GB of memory** (our run peaked at 12 GB).
- **About 12 GB of free disk**: 2.2 GB for the images, 0.4 GB for Steps 0–7, and about 7.5 GB
  more while Step 8 runs, which it deletes when it ends. Afterwards `work/` holds 0.9 GB.
- **Internet access** for Steps 0, 1 and 10.
- **About 2 hours**, nearly all unattended:

| Step | What it does | Output | Time |
|---|---|---|---|
| [0](#step-0-get-the-tools) | download the two images | `printe.sif`, `ltr_peel.sif` | 9 min |
| [1](#step-1-get-the-genomes) | download the chromosomes | `work/genomes/` | under 1 min |
| [2](#step-2-check-the-dated-tree) | check the dated tree | `work/genomes/tree.nwk` | under 1 min |
| [3](#step-3-find-the-ltr-rts-in-each-genome) | find the LTR-RTs in each genome | `work/ltr/` | 35 min |
| [4](#step-4-rebuild-the-ancestor) | rebuild the ancestor | `work/anc/` | under 1 min |
| [5](#step-5-build-the-te-library) | build the TE library | `work/lib/` | under 1 min |
| [6](#step-6-build-the-ancestor-genome-the-burn-in) | build the ancestor genome | `work/burnin/` | under 1 min |
| [7](#step-7-check-ltr_peel-on-the-simulated-ancestor) | check LTR_peel on it | `work/burnin/benchmark.txt` | 29 min |
| [8](#step-8-evolve-the-ancestor-toward-chis) | evolve it toward Chis, 10 runs | `work/search/` | 4 min |
| [9](#step-9-find-the-ltr-rts-in-the-evolved-genomes) | find the LTR-RTs in 2 evolved genomes | LTR tables in `work/search/<run>/` | 34 min |
| [10](#step-10-score-the-fit) | score the fit | `work/score/` | 1 min |
| | **all steps** | | **about 2 h** |

The times are for 16 threads on one node of a cluster, except Step 0 and Steps 8–10, which
we timed with 8 threads, so 16 make them a little faster. Yours may differ
([log lines](expected/log_excerpts.txt)). Steps 8 and 9 are heavy: you run a small batch of
each, and Step 10 scores our full-size results next to yours.

## Run it

```bash
git clone --depth 1 --branch v1.0.4 https://github.com/cwb14/PrinTE.git
cd PrinTE/examples/arabidopsis
bash run_all.sh
```

To keep it running after you log out, start it as `nohup bash run_all.sh > run_all.log 2>&1 &`.
On a cluster, submit it as a job instead, since login nodes are not for long runs (add
`-A <account> -p <partition>` if your cluster asks for them):

```bash
sbatch -c 16 --mem=16G -t 8:00:00 -o run_all.log --wrap 'bash run_all.sh'
```

Steps 0 and 1 download everything the tutorial needs. If your compute nodes have no internet
access, run `bash run_all.sh --until 01` on the login node first, then submit the job.

- Rerunning `bash run_all.sh` carries on where it stopped. A step whose output exists is
  skipped, and a step keeps its output under a temporary name until it succeeds, so a
  half-finished step never counts as done.
- Each step logs to `work/logs/<step>.log`, from a line like
  `== step 03: find LTR-RTs in each genome` to `== step 03 done in <N> min`. Our results are
  in [expected/](expected/) (tables on this page have aligned columns; the files are
  tab-separated).
- Every step is seeded, and `THREADS` changes only the speed. Your numbers can still differ a
  little from ours, in two places, both in LTR_peel: it gives each search 300 s on one piece
  of a genome, which a slower computer reaches more often
  ([Step 3](#step-3-find-the-ltr-rts-in-each-genome)), and what it masks before its second
  search of a simulated genome is not exactly repeatable
  ([Step 7](#step-7-check-ltr_peel-on-the-simulated-ancestor)).

<details>
<summary>Run part of it, change a setting, redo a step</summary>

- `bash run_all.sh --from 03 --until 07` runs Steps 3 to 7; `bash steps/03_find_ltr.sh` runs
  Step 3 alone.
- Every setting is in [config.sh](config.sh), the only file you edit. To change one for a
  single run: `THREADS=32 bash run_all.sh`. A changed setting reaches only the steps that have
  not run yet.
- To redo a step, delete its output (table above) and that of every later step, then run
  `bash run_all.sh --from NN`. For example, to redo Step 3 and everything after it:

  ```bash
  rm -rf work/ltr work/anc work/lib work/burnin work/search work/score
  bash run_all.sh --from 03
  ```

  Steps 7 and 9 write into an earlier step's folder. To redo Step 7 alone, delete
  `work/burnin/benchmark.txt`, `work/burnin/burnin_depth0_clean_ltr.tsv` and
  `work/burnin/ltr_peel/`; to redo Step 9, delete `work/search/*/gen*_LTR_depth0_clean_ltr.tsv`.

</details>

Under each step, the first block is what you type, and the next ones are the commands that
step's script runs, copied from it. They use variables from config.sh, such as `$PRINTE`,
which runs a command inside the PrinTE image.

<details>
<summary>All variables, and running a command by hand</summary>

| Variable | Meaning |
|---|---|
| `$PRINTE` | run what follows inside the PrinTE image (`apptainer exec -B <this folder> printe.sif`) |
| `$LTR_PEEL` | the same, inside the LTR_peel image |
| `$KMER2LTR` | Kmer2LTR, a tool in the LTR_peel image that finds the two LTRs of each copy |
| `$tip` | one species, named as in the tree: Atha, Aare, Ahal, Alyr or Chis |
| `$THREADS`, `$SEED`, `$MUT_RATE`, ... | the settings in config.sh |

To run one of these commands by hand, first run `source config.sh` in this folder (it sets the
variables), then go to the folder named above the block.

</details>

## Step 0: Get the tools

**What it does**

Downloads the two container images, pinned to exact versions so you run the same code we did.

**Run**

```bash
bash steps/00_get_tools.sh
```

It runs the following for each image, PrinTE's and then LTR_peel's, keeping each under a
temporary name until it is complete:

```bash
$APPTAINER pull --force "$sif.tmp" "docker://$image"
$PRINTE printe --version
```

**You'll see**

```
PrinTE 1.0.4
LTR_peel commit: d6516d4be5d30e422d7282feea4288fd8661401c
```

**What it means**

- `printe.sif` and `ltr_peel.sif`, about 1.1 GB each, now sit in this folder; a rerun keeps
  them.
- LTR_peel is pinned by its commit, `d6516d4`, so you run exactly the code we tested.
- If this version of PrinTE has no published image yet (a checkout newer than the latest
  release), the step builds one from the checkout instead and says so: allow about 20
  minutes (ours took 4).
  The build's output, with warnings that are normal, goes only to `work/logs/00.log`.
- Lines from Apptainer that start with `INFO:`, such as `fuse2fs not found`, are harmless.

**For your species**

Nothing changes. If Apptainer is installed off your `PATH` (e.g. in a conda environment),
give its full path: `APPTAINER=/path/to/apptainer bash run_all.sh`.

## Step 1: Get the genomes

**What it does**

Downloads *A. thaliana* chromosome 4 and, from each of four relatives, the two chromosomes that
together match it (its orthologs). Each species gets one FASTA file, `work/genomes/<tip>.fa`,
checked against the checksums in [data/accessions.tsv](data/accessions.tsv). It also downloads
our full results, which Step 10 scores your runs next to, so that no later step needs internet.

**Run**

```bash
bash steps/01_get_genomes.sh
```

In `work/genomes/` it fetches each record by its NCBI accession, `$acc`, and writes it with the
accession as its header:

```bash
curl -sSf --retry 3 "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=$acc&rettype=fasta&retmode=text" | grep -v '^>' || true
```

then checks the checksums and indexes each FASTA (the `.fai` index lists record lengths):

```bash
$PRINTE samtools faidx "$tip.fa" --fai-idx "$tip.fa.fai.tmp"
```

**You'll see**

```
Atha   1 record(s)   18.59 Mb
Aare   2 record(s)   38.47 Mb
Ahal   2 record(s)   53.31 Mb
Alyr   2 record(s)   45.84 Mb
Chis   2 record(s)   77.07 Mb
```

Ours, record by record: [expected/genome_sizes.tsv](expected/genome_sizes.tsv).

**What it means**

- Nine records, 233.3 Mb in all, from 18.59 Mb (Atha) to 77.07 Mb (Chis). Aare is
  *A. arenosa*, Ahal *A. halleri* and Alyr *A. lyrata*.
- Each record's md5 checksum, a fingerprint of its upper-cased sequence, is rechecked on every
  run. A download cut off midway fails the check: the step deletes that species' file and stops
  with `download incomplete; rerun step 1`.
- Only these chromosomes are used, so that the example runs in an afternoon. We chose
  *A. thaliana* chromosome 4 because in each relative two chromosomes together cover nearly all
  of it. Every result here describes these chromosomes, not whole genomes.

**For your species**

- One FASTA per species, named after its tree tip: `work/genomes/<tip>.fa`. Use whole genomes,
  or the same matching chromosomes in every species. Each record's name (the word after `>`)
  must be unique within its file; an accession is fine.
- Copy your FASTAs into `work/genomes/` before running. A species without a row in the
  accessions table is used as it is, unchecked.

<details>
<summary>Or let the step download them by accession</summary>

Write a table like [data/accessions.tsv](data/accessions.tsv), one row per record (species,
accession, md5), and set `ACCESSIONS` in config.sh to its full path. The md5 is that of the
record's sequence, upper-cased and without line breaks. For a record already in a FASTA file:

```bash
awk -v id=CP002687.1 '/^>/ {keep = (substr($1, 2) == id); next} keep' Atha.fa | tr -d '\n' | tr a-z A-Z | md5sum
```

</details>

## Step 2: Check the dated tree

**What it does**

A dated tree, whose branch lengths are in millions of years, gives the time from the ancestor to
today's Chis. This step checks that every tree tip has a genome file of the same name and
measures the branch the simulation follows.

**Run**

```bash
bash steps/02_check_tree.sh
```

It runs these in `work/`, checking a temporary copy of the tree before saving it as
`work/genomes/tree.nwk`:

```bash
$PRINTE printe-track1 check --newick genomes/tree.nwk.tmp --fasta-dir genomes
$PRINTE printe-track1 branch --newick genomes/tree.nwk.tmp --ancestor "${ANCESTOR[@]}" --target "$TARGET"
```

**You'll see**

```
Tree (tip labels, branch lengths in millions of years):
(Chis:8.900000,(Atha:5.100000,(Aare:2.435077,(Ahal:2.254267,Alyr:2.254267):0.180810):2.664923):3.800000):0;
From the common ancestor of Chis Atha to Chis: 8.9 million years
```

**What it means**

- The simulation follows the branch from the common ancestor of Chis and Atha (`ANCESTOR`) to
  Chis (`TARGET`): 8.9 million years, so 8.9 million generations at a generation time
  (`GEN_TIME`, the years from one generation to the next) of 1 year. Step 4 draws the tree.
- The 8.9 million years is the calibration fixed in
  [data/arab_At4.pathd8.in](data/arab_At4.pathd8.in), not an estimate from these data. The
  fitted rates scale with it: an older split spreads the same change over more generations and
  gives lower rates.

<details>
<summary>How we made the tree</summary>

1. In each species' chromosomes from Step 1, compleasm found the BUSCO genes of the Brassicales
   (genes expected once per genome in this plant order); 600 found once in all five species
   were kept.
2. MAFFT aligned each gene's proteins, and trimAl trimmed the alignments.
3. IQ-TREE built one maximum-likelihood tree from the 600 alignments (277,607 amino-acid sites),
   with a substitution model chosen for each gene, rooted on Chis.
4. PATHd8 turned branch lengths into millions of years, with the split of Chis from the
   Arabidopsis species fixed at 8.9 and bounds on the others: 5.1 to 10.4 for the split of Atha
   from the other three, and 0.3 to 12.6 for the two younger splits. It placed Atha's split at
   its lower bound. Input: [data/arab_At4.pathd8.in](data/arab_At4.pathd8.in); output:
   [data/arab_At4.time.nwk](data/arab_At4.time.nwk).

</details>

**For your species**

- A Newick tree (the bracket format above) with branch lengths in millions of years and tip
  labels equal to your FASTA names, without spaces. Set `TREE` in config.sh to its full path.
  Dating a tree needs at least one split of known age.
- Set `ANCESTOR`, `TARGET` and `GEN_TIME`. A name that is not a tip of the tree stops the step
  with `tip(s) not in the tree: ...`, and a tip without a FASTA, or a FASTA without a tip, with
  `missing FASTA for tip(s): ...` or `FASTA with no tip in the tree: ...`.

## Step 3: Find the LTR-RTs in each genome

**What it does**

Runs LTR_peel on each genome to find its intact LTR-RTs, the copies that still have both LTRs
and the internal region between them. For each copy it measures the p-distance, the share of
aligned sites at which the two LTRs differ. Both LTRs are identical at insertion, so p-distance
grows with age: age ≈ p-distance / (2 × mutation rate).

**Run**

```bash
bash steps/03_find_ltr.sh
```

It runs LTR_peel once per species, in `work/ltr/<tip>/`:

```bash
$LTR_PEEL ltr_peel --genome ../../genomes/$tip.fa --proteins "$PROTEINS" --max-rounds 1 --no-plots --threads $THREADS --out_prefix $tip
```

then counts each species' LTR-RTs into `work/ltr/ltr_summary.tsv` and plots their ages, in
`work/ltr/`:

```bash
$PRINTE python "$EXAMPLE_DIR/plots.py" ages --ltr-tables "${tables[@]}" --target $TARGET -o ages.png
```

**You'll see**

```
species  LTR_RTs  LTR_RT_bp  genome_bp  percent_of_genome
Atha     169      1116878    18585056   6.01
Aare     378      1916832    38468897   4.98
Ahal     1017     5922112    53314872   11.11
Alyr     651      3771181    45842474   8.23
Chis     2281     14881326   77065948   19.31
```

and `work/ltr/ages.png`:

![Each species' LTR-RTs by p-distance, one histogram per species](img/ages.png)

Ours: [expected/ltr_summary.tsv](expected/ltr_summary.tsv).

**What it means**

- Chis carries 2,281 intact LTR-RTs, 14.9 Mb or 19.3% of its chromosomes, about three times
  Atha's share (6.0%) and above the other three (5.0–11.1%).
- The plot counts each species' LTR-RTs by p-distance, as in the paper's Fig. 7b–d; at this
  tutorial's rate a p-distance of 0.01 is about 0.7 million years. Atha has the smallest share
  of young copies.
- Each species' table, `work/ltr/<tip>_depth0_clean_ltr.tsv`, has one row per LTR-RT, with its
  age in the column named `p_dist`.

<details>
<summary>Inside the LTR-RT table</summary>

The table has 34 columns, named in its header line. The ones this tutorial uses:

```
#seq_id                              seq_len  ltr5_len  p_dist     family
CP094635.1:4321-9716#LTR/Copia/Ale   5396     404       0.0123762  Chis_fam00051
```

- `seq_id` is `chromosome:start-end#class/superfamily/clade` (a clade is a lineage within a
  superfamily), counted from 1 with both ends included: 5396 = 9716 − 4321 + 1.
- Always pick `p_dist` by its header name, never by position: the column order has changed
  between LTR_peel versions. Every tool in this tutorial looks it up by name.
- Ignore `k2p_time`, an age in years from LTR_peel's own default rate of 3e-8, not this
  tutorial's 7e-9.
- `depth0` holds copies with no other element nested inside them, and `clean` means after
  LTR_peel's false-positive filter. The tutorial uses this table type for real and simulated
  genomes alike, though LTR_peel takes an extra pass on simulated ones (Step 7).

</details>

<details>
<summary>LTR_peel's settings and its run time</summary>

- `--max-rounds 1` searches once, without chasing copies hidden inside other copies.
- `--proteins` (*A. thaliana* proteins, bundled with PrinTE) lets LTR_peel mask genes first.
- LTR_peel's defaults do the rest. They drop candidates made mostly of simple sequence, move
  ends that the LTR callers placed a few bases off, and give each LTR caller at most 300 s on
  one piece of the genome, searching a piece it did not finish with a third caller, FastLTR,
  instead.

LTR_peel took 35 min for the five genomes: Atha 6, Aare 2, Ahal 9, Alyr 8 and Chis, the
largest, 10 ([log lines](expected/log_excerpts.txt)). The 300 s limit cut LTRharvest, one of
its LTR callers, short on 10 pieces: 8 of Ahal's, 1 of Alyr's and 1 of Chis's. A slower computer
reaches the limit on more pieces, so its tables can differ from ours by a few LTR-RTs, and with
them the numbers built on them in Steps 4 to 10.

</details>

**For your species**

- `PROTEINS` in config.sh: a protein FASTA (gzipped is fine) of your species or a close
  relative; the default is *A. thaliana*'s.
- If you change LTR_peel's settings, change them the same way in Steps 3, 7 and 9, so real and
  simulated genomes go through the same settings.
- Time grows with genome size and repeat content.

## Step 4: Rebuild the ancestor

**What it does**

Estimates the ancestor's genome size, its intact LTR-RT bp and its LTR-RT age profile from the
five species and the tree. PrinTE's R scripts use phytools' `fastAnc`, which treats each trait
as drifting at random along the branches (a Brownian-motion model) and finds its most likely
value at each ancestor, or node, of the tree.

**Run**

```bash
bash steps/04_ancestor.sh
```

It runs, in `work/anc/` (a temporary folder until every command has succeeded):

```bash
# Genome size, then intact LTR-RT bp, at every ancestral node (log scale, with a 95% interval)
$PRINTE Rscript /opt/printe/R/ancestral_reconstruction_gs.R --newick tree.nwk --suffix .fa --out ancestral_genome_size --highlight "${ANCESTOR[0]},${ANCESTOR[1]}"
$PRINTE Rscript /opt/printe/R/ancestral_reconstruction_gs.R --newick tree.nwk --suffix _depth0_clean_ltr.fa --out ancestral_ltrrt_size --highlight "${ANCESTOR[0]},${ANCESTOR[1]}" --legend_title "Intact LTR-RT Size (Mb)"
# LTR-RT age (p-distance) profile at every ancestral node; also writes node_map.tsv
$PRINTE Rscript /opt/printe/R/ancestral_reconstruction_ltr_age.R --newick tree.nwk --suffix _depth0_clean_ltr.tsv

# The node where ANCESTOR's two lineages meet, and the burn-in settings for it
NODE=$($PRINTE printe-track1 node --node-map node_map.tsv --tips "${ANCESTOR[@]}")
$PRINTE printe-track1 burnin-args --sizes ancestral_genome_size.ancestral_genome_sizes.tsv --ltr-sizes ancestral_ltrrt_size.ancestral_genome_sizes.tsv \
  --bins ancestral_summary_bins.tsv --node $NODE --out-bins ancestor.LTR.bins.freq > ancestor.env
```

**You'll see**

```
Ancestor: SIZE = genome size, ITP = % of it in intact LTR-RTs, SIZE_CI_BP = 95% interval of the size (bp), NODE = tree node
SIZE=44.96Mb
ITP=10.403
SIZE_CI_BP=21104868-95769200
NODE=6
```

and the tree colored by genome size, `work/anc/ancestral_genome_size.contMap.pdf`:

![The dated tree, colored by reconstructed genome size, with the ancestor circled](img/ancestral_genome_size.png)

As in the paper's Fig. 7a, color is genome size, from Atha's 19 Mb (red) to Chis's 77 Mb (blue),
and the circle marks the ancestor. Along Chis's branch the color runs from the ancestor's green
to blue, along Atha's to red. The color bar doubles as a scale for the branches.
Ours: [expected/ancestor.env](expected/ancestor.env),
[expected/ancestor.LTR.bins.freq](expected/ancestor.LTR.bins.freq), and every node's estimates in
[expected/ancestral_genome_size.ancestral_genome_sizes.tsv](expected/ancestral_genome_size.ancestral_genome_sizes.tsv)
and
[expected/ancestral_ltrrt_size.ancestral_genome_sizes.tsv](expected/ancestral_ltrrt_size.ancestral_genome_sizes.tsv).

**What it means**

- The ancestor is estimated at 44.96 Mb, of which 10.4% (4.68 Mb) were intact LTR-RTs, so the
  simulation must take a genome of about 45 Mb to Chis's 77 Mb in 8.9 million years. The
  ancestor is node 6, the root of the tree; `printe-track1 node` finds it in
  [node_map.tsv](expected/node_map.tsv), so you never read node numbers off a picture.
- The size is poorly constrained: its 95% confidence interval runs from 21.1 to 95.8 Mb, about
  half to twice the estimate, since five species and Chis's long, lone branch cannot pin it
  down. Starting from the middle estimate is a choice, not a measurement.
- `ancestor.LTR.bins.freq` is the age profile: the share of the ancestor's LTR-RTs in each of
  50 p-distance bins from 0 to 0.15 (0 to about 10.7 million years). The first bin is for
  identical LTRs, which 12.1% have. It pools the five species' copies, and 119 of their 4,496 lie beyond 0.15 and are left
  out ([log lines](expected/log_excerpts.txt)).

**For your species**

Set `ANCESTOR` to the two tips whose common ancestor starts the simulation; any internal node
works. With few species or a long target branch, expect an interval as wide as this one. More
species, especially ones that branch off near the ancestor, narrow it.

## Step 5: Build the TE library

**What it does**

Builds the library the simulation copies new TEs from: the LTR-RTs of Step 3, each rebuilt as a
fresh insertion, plus one family of short DNA transposons that supplies old TE fragments. It
also writes the ratios file, one weight per TE superfamily.

**Run**

```bash
bash steps/05_library.sh
```

Its main commands, in `work/lib/` (a temporary folder until every command has succeeded):

```bash
# "Perfect" LTR-RTs: copies whose two LTRs are identical, as if freshly inserted (age zero)
$KMER2LTR ../ltr/${tip}_depth0_clean_ltr.fa -o ${tip}_k2l.tsv --perfect-ltr-rt 5p -t $THREADS
# Weight of each LTR superfamily = its share of the intact LTR-RTs that step 3 found in
# the same species, counted as elements; the filler only supplies fragments
TABLES=()
for tip in "${SPECIES[@]}"; do TABLES+=(../ltr/${tip}_depth0_clean_ltr.tsv); done
$PRINTE printe-track1 ratios --ltr-tables "${TABLES[@]}" --filler $FILLER -o ratios.tsv
```

<details>
<summary>The other commands: the filler, joining the library, cleaning it</summary>

```bash
# One MITE family supplies the TE fragments of the burn-in. It is not an LTR-RT, but nearby
# fragments can look like the two LTRs of one copy; LTR_peel's false-positive check masks
# them (step 7). Take the first $FILLER record of PrinTE's bundled library.
$PRINTE cat "$($PRINTE python -m printe.paths maize_rice_arab_curated_TE.lib.gz)" | gzip -dc \
  | awk -v f="$FILLER" '/^>/ {n = split($1, a, "#"); keep = !found && n > 1 && a[n] == f; found = found || keep} keep' > filler.fa

for tip in "${SPECIES[@]}"; do cat ${tip}_k2l.perfect_5p.fa; done > lib.fa
cat filler.fa >> lib.fa
# PrinTE wants only A, C, G and T: other letters (N, IUPAC codes) become T
$PRINTE python -m printe.util.fix_non_ATGC lib.fa > lib_clean.fa
```

`fix_non_ATGC` replaced 646 letters other than A, C, G and T, in 8 sequences, with T.

</details>

**You'll see**

```
Filler: >DTA_ZM00044_consensus#MITE/DTA
Library: 4460 sequences; ratios.tsv:
# TE_class  TE_superfamily  intact_frequency  fragmented_frequency
LTR         Copia           0.311833          0
LTR         Gypsy           0.423043          0
LTR         mixture         0.000445          0
LTR         unknown         0.263345          0
mixture     mixture         0.001334          0
MITE        DTA             0                 1
```

Ours: [expected/ratios.tsv](expected/ratios.tsv), and the library's sequence counts by
superfamily in [expected/library_summary.tsv](expected/library_summary.tsv).

**What it means**

- The library holds 4,459 LTR-RTs from the five species, grouped into superfamilies: 1,891
  Gypsy, 1,400 Copia, 1,160 that LTR_peel could not assign (`unknown`) and 8 whose protein
  domains are split between superfamilies (`mixture`). Kmer2LTR rebuilt each with a copy of its
  first LTR at both ends, as at insertion, so new copies start at p-distance 0; it left out a
  few (2 of Atha's 169, 20 of Chis's 2,281).
- A weight is the chance that a new insertion comes from that superfamily: the third column for
  intact copies, the fourth for fragments. Each LTR-RT weight is the superfamily's share of the
  4,496 intact LTR-RTs found in Step 3, counted as elements, so that the burn-in's copies
  (Step 6) and the new insertions (Step 8) match the real mix by count.
- The filler is one MITE (miniature inverted-repeat transposable element), a 425 bp DNA
  transposon without LTRs. Its weights (intact 0, fragments 1) make it the only source of
  fragments, the old, broken TE pieces that fill real genomes. Fragments cut from LTR-RTs could
  be called as LTR-RTs; one MITE family rather than many is a modeling choice from earlier
  tests with an older LTR_peel. Step 7 shows that nearby MITE fragments still fool LTR_peel's
  first pass.

**For your species**

Nothing to supply. `FILLER` names the filler as `class/superfamily`; it must be a family in
PrinTE's bundled library that is not an LTR-RT.

## Step 6: Build the ancestor genome (the burn-in)

**What it does**

Builds the ancestor as a simulated genome, the burn-in, which Step 8 evolves: the size and
intact LTR-RT share of Step 4, LTR-RTs from the Step 5 library mutated to match the ancestor's
age profile, genes, and TE fragments.

**Run**

```bash
bash steps/06_burnin.sh
```

It runs, in `work/burnin/` (a temporary folder until PrinTE has succeeded):

```bash
source ../anc/ancestor.env    # SIZE: genome size; ITP: % of the genome in intact LTR-RTs
$PRINTE printe --burnin_only --cds_percent $CDS_PERCENT -sz $SIZE -itp $ITP -ftp $FRAG_PERCENT -mb ../anc/ancestor.LTR.bins.freq \
  -m $MUT_RATE -TsTv $TSTV --ex_LTR -r ../lib/ratios.tsv -cl ../lib/lib_clean.fa -t $THREADS --seed $SEED
```

**You'll see**

```
The burn-in genome is 44962590bp in length with 6160 genes (20.00%) and 106606 TEs (40.44%).
  INTACT:  insertions=749, TE bp inserted=4695972, (10.44% of genome)
  FRAG   : insertions=105857, TE bp inserted=13489129, (30.00% of genome)
Requested: INTACT 10.40% of genome, FRAG 30.00% of genome (reached)
Composition by superfamily (requested = TE_ratio weight, renormalized over the superfamilies in the TE library, or their share of the library without TE_ratio; achieved = share of the insertions):
class    superfamily  intact_requested  intact_achieved  intact_n  frag_requested  frag_achieved  frag_n
LTR      Copia        0.3118            0.3004           225       0.0000          0.0000         0
LTR      Gypsy        0.4230            0.4259           319       0.0000          0.0000         0
LTR      mixture      0.0004            0.0000           0         0.0000          0.0000         0
LTR      unknown      0.2633            0.2710           203       0.0000          0.0000         0
MITE     DTA          0.0000            0.0000           0         1.0000          1.0000         105857
mixture  mixture      0.0013            0.0027           2         0.0000          0.0000         0
```

and three lines of `work/burnin/burnin.bed`, which lists every gene and TE placed:

```
chr1  2       147     DTA_ZM00044_consensus_FRAG#MITE/DTA                       NA     -  e0.0
chr1  5419    6382    gene1                                                     NA     +  e0.17
chr1  132614  141179  CP094635.1:30364939-30373477#LTR/Gypsy/Tekay~LTRlen:1204  TTCCG  -  e0.367
```

Ours: [expected/burnin.stat](expected/burnin.stat).

**What it means**

- A 44,962,590 bp genome in 4 chromosomes (PrinTE's default number): genes 20.00%, 749
  intact LTR-RTs 10.44% and 105,857 MITE fragments 30.00%. The same seed and inputs give the
  same genome, so your `burnin.stat` matches ours when your Step 3 tables do.
  `--cds_percent 20` and `-ftp 30` are judgment values kept from our earlier work on these
  species, not reconstructions.
- The copies follow the library's mix. In the table, `intact_requested` is each
  superfamily's weight from Step 5 and `intact_achieved` its share of the 749 copies placed:
  Gypsy 0.42 and 0.43, Copia 0.31 and 0.30. The fragments are all MITEs, as asked.
- `burnin.bed` is a BED file, one feature per line: chromosome, start, end, name, target-site
  duplication (TSD, the few host bases copied on both sides of an insertion), strand and element
  ID. It counts from 0 with the end left out, so `2 147` covers bases 3 to 147 counted from 1.
  A name ending in `_FRAG` is a fragment and `gene1` a gene; the others name the library copy
  they came from, here a Gypsy LTR-RT from Chis chromosome CP094635.1. Every piece of one
  element carries the same ID.

<details>
<summary>What each flag does</summary>

- `-sz` and `-itp`: the size and the intact LTR-RT % from Step 4.
- `-mb`: the age profile the inserted copies are mutated to match, with transitions (A↔G or C↔T
  changes) and transversions (all other changes) in the ratio `-TsTv`.
- `--cds_percent`: the % of genes. `-ftp`: the % of TE fragments.
- `-r` and `-cl`: the ratios file and the library from Step 5.
- `--seed`: fixes every random choice. `-t`: threads.
- `-m`: the mutation rate, which matters only once the genome evolves (Step 8).
- `--ex_LTR` has no effect here: it acts only when PrinTE builds its own library, and `-cl`
  hands it a ready one.

The genes are *A. thaliana* coding sequences bundled with PrinTE. `pipeline.error` holds only
the start time; it is not an error.

</details>

**For your species**

- `CDS_PERCENT` = 100 × coding bp / genome bp, from the gene annotations of your present-day
  species.
- `FRAG_PERCENT` = 100 × (all TE bp − intact LTR-RT bp) / genome bp, from a whole-genome TE
  annotation. It counts TE fragments and solo-LTRs, the single LTRs left when the two LTRs of a
  copy recombine and delete the rest.
- `MUT_RATE` (substitutions per bp per generation) and `TSTV`: published values for your
  group. `SEED`: any whole number.

## Step 7: Check LTR_peel on the simulated ancestor

**What it does**

In the burn-in we know where every intact LTR-RT is. This step runs LTR_peel on it with exactly
the settings of Step 3 and scores its calls against the truth. A good score means LTR_peel finds
nearly every LTR-RT in a simulated genome and calls few false ones.

**Run**

```bash
bash steps/07_benchmark.sh
```

It runs LTR_peel in `work/burnin/ltr_peel/`:

```bash
$LTR_PEEL ltr_peel --genome ../burnin.fasta --proteins "$PROTEINS" --max-rounds 1 --no-plots --threads $THREADS --out_prefix burnin
```

then scores LTR_peel's table against the burn-in's BED file, in `work/burnin/`:

```bash
$PRINTE printe-benchmark -pass_scn burnin_depth0_clean_ltr.tsv -bed burnin.bed -r 0.9 --printe-intact > benchmark.txt.tmp
```

**You'll see**

```
Subset BED via --printe-intact: 747 intact LTR-RT entries
Overlapping entries: 704 (704 unique)        [TP: 704 predicted-side / 704 truth-side]
Entries unique to SCN/PASS file: 11        [FP]
Entries unique to BED file: 43        [FN]

Precision = 0.9846   (TP_pred 704 / predictions 715)
Recall    = 0.9424   (TP_truth 704 / truths 747)   [= sensitivity]
F1        = 0.9631
FDR       = 0.0154   (1 - precision)
```

Ours: [expected/benchmark.txt](expected/benchmark.txt).

**What it means**

- The truth is the burn-in's 747 intact LTR-RTs of class LTR (`--printe-intact` leaves out
  genes, fragments and the 2 `mixture` copies). A call is a hit when it and a true LTR-RT
  overlap by at least 90% of each one's length: 704 of LTR_peel's 715 calls are hits (true
  positives), 11 are false (FP), and 43 true LTR-RTs were missed (false negatives).
- Precision, hits / calls = 0.9846: nearly every call is real. Recall, hits / true LTR-RTs =
  0.9424: few are missed. F1 = 2 × precision × recall / (precision + recall) = 0.9631 is high
  only when both are. As a rule of thumb, not a law, an F1 below about 0.9 means fix the
  annotation before fitting rates.
- On simulated genomes LTR_peel flags many of its first-pass calls (76% here, most likely MITE
  fragments), masks them and searches again; on the real genomes it makes one pass. Step 7
  shows that the final calls on a simulated genome are accurate (F1 0.9631). It cannot show that
  the two paths treat real and simulated LTR-RTs the same.
- What LTR_peel masks between its two searches is not exactly repeatable. In an earlier run of
  ours on this same genome it flagged the same 2,397 calls but masked 12,738,339 bp where
  this run masked 12,731,649, and ended with 711 calls against 715 here (F1 0.9602 against
  0.9631; [log lines](expected/log_excerpts.txt)). Expect your numbers in Steps 7, 9 and 10
  to differ from ours by about that much.

<details>
<summary>The two passes in numbers, and coordinates</summary>

On its first pass LTR_peel's false-positive check flagged 2,397 of 3,139 calls and masked the
12,731,649 bp they matched, close to the 13,489,129 bp of MITE fragments in the burn-in. The
calls scored above come from its second pass on the masked genome. It took a second pass on
the two evolved genomes of Step 9 too (12% and 14% of its first calls flagged) and on all 211
genomes on target of our full search ([expected/fit_checks.tsv](expected/fit_checks.tsv)). On the five real genomes it flagged at
most 2.3% (58 of Chis's 2,509), under its 10% trigger ([log lines](expected/log_excerpts.txt)).

LTR_peel names each call `chromosome:start-end`, counted from 1 with both ends included, while
the BED counts from 0 and leaves out the end. `printe-benchmark` converts each call's start to
the BED's counting before it compares them.

</details>

**For your species**

Nothing to supply. If F1 is low, list the true LTR-RTs it missed: in `work/burnin/`, after
`source ../../config.sh`, run

```
$PRINTE printe-benchmark -pass_scn burnin_depth0_clean_ltr.tsv -bed burnin.bed -r 0.9 --printe-intact -print unique-bed
```

If you then change LTR_peel's settings, change Steps 3, 7 and 9 alike, delete `work/ltr` and
every later folder, and run `bash run_all.sh --from 03`.

## Step 8: Evolve the ancestor toward Chis

**What it does**

Evolves the burn-in for 8.9 million generations under 10 candidate settings, one run each, and
sorts the runs by their final genome size. Each run has four settings: the TE insertion rate
and the deletion rate (events per bp per generation), the solo-LTR % (the share of deleted
LTR-RTs that leave one LTR behind) and the length bias (how much more often long TEs are
deleted; 0 is none). A run is on target when it reaches the last generation with a genome in
the size band: Chis's size plus or minus 2% (`SIZE_TOL`).

**Run**

```bash
bash steps/08_evolve.sh
```

It runs, in `work/search/`:

```bash
$PRINTE printe-grid init --samples $N_INIT --seed $SEED \
    --ins-start ${INS[0]} --ins-end ${INS[1]} --del-start ${DEL[0]} --del-end ${DEL[1]} \
    --sr-start ${SR[0]} --sr-end ${SR[1]} --sr-step ${SR[2]} --k-start ${K[0]} --k-end ${K[1]} --k-step ${K[2]} \
    --printe-script /opt/printe/PrinTE.sh --ge $GE --st $ST --mut $MUT_RATE --tstv $TSTV --mxgs $MXGS --mngs $MNGS \
    --bed ../burnin/burnin.bed --fasta ../burnin/burnin.fasta --clean-lib ../lib/lib_clean.fa --ratios ../lib/ratios.tsv --threads $THREADS
$PRINTE bash slurm_grid/submit_array.sh
$PRINTE printe-grid harvest > harvest.txt.tmp
$PRINTE python -m printe.grid.purge_intermediates --run-dir . --execute
```

`init` spreads `N_INIT` settings evenly over the ranges (`N_RUNS`, here 10) and writes a launcher;
`submit_array.sh` runs them on this machine, sharing `THREADS` and at most `THREADS` at a time,
so all 10 at once with 16 threads (no cluster is needed, despite the folder's name); `harvest` sorts the runs; and `purge_intermediates` deletes
the genomes saved along the way.

**You'll see**

```
Branch: 8.9 million years = 8900000 generations; simulated as 20 snapshots x 445000 = 8900000 generations
On target = finished with a genome of 75524629 to 78607267 bp
...
Runs by outcome (hit = finished inside the size band):
  too_large 5
  too_small 4
  hit 1
ins                del                sr  k  genome_size  source     direction
1.01023020004e-11  1.60428773987e-11  80  1  73419919     completed  too_small
1.1391889457e-11   2.98972620394e-13  40  0  82652530     completed  too_large
1.27670594719e-11  1.39909480048e-12  15  9  77965076     completed  hit
1.57814347135e-11  4.99032836475e-11  5   3  64493140     projected  too_small
1.7382764437e-11   6.19655448917e-13  65  4  109544215    projected  too_large
2.11710915458e-11  2.86612013824e-12  25  7  109781136    projected  too_large
2.68787728962e-11  9.71291693886e-12  45  6  126227957    projected  too_large
3.16102045978e-11  4.98910219185e-12  55  4  199723670    projected  too_large
7.17847552793e-12  2.2795311225e-11   95  9  43220991     projected  too_small
7.22733453482e-12  8.79445767697e-13  75  7  62603806     projected  too_small
```

A `completed` run reached the last generation. A `projected` run was stopped early, once its
growth so far showed that it would end outside the band; its `genome_size` is that projection.
Ours: [expected/demo_harvest.tsv](expected/demo_harvest.tsv), from
`work/search/training_data.tsv`.

**What it means**

- One of the 10 runs landed on target, at 77.97 Mb. Two more finished, at 73.4 Mb, below the
  band of 75.5 to 78.6 Mb, and at 82.7 Mb, above it. Seven stopped early, four heading above
  the band and three below. Most single guesses miss, even in these narrow ranges, which is why
  a real search runs in rounds: ours needed 11 rounds of 100 runs, 1,100 in all, to get 211 on
  target ([expected/search_summary.tsv](expected/search_summary.tsv)).
- `SEED` fixes the 10 settings, and each run is seeded too (PrinTE's default seed, 42), so
  `THREADS` changes only the speed.
- At its end Step 8 deleted 7.16 GB of saved genomes and kept each finished run's final genome,
  `work/search/<run>/gen8900000_final.fasta`. The outcome of every run of our full search is in
  [full_results/all_runs.tsv](full_results/all_runs.tsv).

<details>
<summary>The tutorial's ranges, and how runs stop early</summary>

- The tutorial searches narrow ranges, `DEMO_*` in config.sh: the region that holds the 20 best
  fits of our full search, widened a little. They come from the answer, so that 10 runs can land
  near it in minutes. For your own species, use `FULL=1`.
- PrinTE projects each run's final size from its growth so far and stops the run once the
  projection lies clearly outside the band widened by 10% on each side, so runs near the band
  finish ([docs/grid-search.md](../../docs/grid-search.md)).
- Each run saves its genome every 445,000 generations (`ST`), 20 times in all; these are the
  saved genomes that Step 8 deletes at its end.

</details>

**For your species**

- With `FULL=1`, Step 8 searches the wide ranges of `FULL_*` in config.sh (rates from 10⁻¹⁷ to
  10⁻⁹ per bp per generation, solo-LTR 5–95%, length bias 0–10) in rounds. Round 0 has at least
  30 runs, the fewest the search learns from. After each round it learns from the runs so far
  which settings land in the size band, proposes `N_RUNS` new ones there (5% of them, and at
  least one, elsewhere, to keep exploring), and stops at 200 runs on target.
  [Use your own species](#use-your-own-species) gives the settings and costs.
- A search left unfinished in `work/search` resumes only with the settings it started with;
  with other settings Step 8 stops and says so.
- `SIZE_TOL` sets the width of the size band.

## Step 9: Find the LTR-RTs in the evolved genomes

**What it does**

Runs LTR_peel, with exactly the settings of Steps 3 and 7, on the final genome of the 2 finished
runs closest to Chis's size (`N_REANNOTATE`), on target or not, so that Step 10 compares
simulated and real LTR-RTs measured the same way.

**Run**

```bash
bash steps/09_reannotate.sh
```

For each chosen run `$run`, it runs LTR_peel in `work/search/$run/ltr_peel/`, then indexes the
run's final genome from `work/search/`:

```bash
$LTR_PEEL ltr_peel --genome ../gen${GE}_final.fasta --proteins "$PROTEINS" --max-rounds 1 --no-plots --threads $THREADS --out_prefix gen${GE}_LTR
$PRINTE samtools faidx $run/gen${GE}_final.fasta
```

**You'll see**

Among the many lines in `work/logs/09.log` ([ours](expected/log_excerpts.txt)):

```
2 finished runs to re-annotate
LTR_peel on insertion_rates_1.27670594719e-11_deletion_rates_1.39909480048e-12_solo_ratio_15_length_bias_9/gen8900000_final.fasta
...
[INFO] FP fraction: 599/4936 = 0.1214 (threshold 0.1)
[INFO] masked 10,934,609 bp -> N; wrote gen8900000_LTR_FP_masked.fa
...
[INFO] FP fraction: 22/5438 = 0.0040 (threshold 0.1)
FP-correction complete (2 attempt(s), total 17:38).
LTR_peel on insertion_rates_1.01023020004e-11_deletion_rates_1.60428773987e-11_solo_ratio_80_length_bias_1/gen8900000_final.fasta
...
FP-correction complete (2 attempt(s), total 16:27).
```

and in each run's folder `gen8900000_LTR_depth0_clean_ltr.tsv`, a table like those of Step 3.

**What it means**

- Both genomes took LTR_peel's mask-and-search-again path, like every simulated genome here
  (Step 7).
- The two tables hold 4,923 and 4,150 intact LTR-RTs, 2.2 and 1.8 times Chis's 2,281, though
  one genome is only 0.9 Mb larger than Chis's and the other is 3.6 Mb smaller. Step 10 shows
  them, and [What the fit tells you](#what-the-fit-tells-you) explains them.
- LTR_peel took 18 and 16 min per genome on 8 threads.

**For your species**

- `N_REANNOTATE` sets how many runs are annotated (2 here, to fit an afternoon). With `FULL=1`
  every run on target is annotated, the costly part of a full search
  ([Use your own species](#use-your-own-species)).
- Keep LTR_peel's settings the same in Steps 3, 7 and 9.

## Step 10: Score the fit

**What it does**

Scores how closely each run matches Chis, and plots the fit. A run's score, its Composite, adds
up its distances from Chis, each times a weight: the difference between their LTR-RT age
profiles (the p-distance histograms in bins over Chis's age range: 0 when the binned age
distributions are identical, 1 when all of each profile's ages sit in a single bin and the two
bins differ) times 10, and their relative difference in genome size times 1. Lower is closer. `ALPHAS` in config.sh holds
the weights, in the order LTR-RT count, LTR-RT bp, age profile, genome size, so count and bp are
reported but not scored. The step scores all 1,100 runs of our full search: the 211 on target
from their LTR-RT tables, and the 889 that missed the size band, which have no LTR-RT table,
with the worst score. It scores your runs from Steps 8 and 9 the same way; a run that Step 9
did not annotate also gets the worst score.

**Run**

```bash
bash steps/10_score.sh
```

It uses our full results (13 MB, from PrinTE's v1.0.4 release), which Step 1 downloaded and
checked against [full_results/full_results.sha256](full_results/full_results.sha256). If Step 1
could not, this step tries again. Without them (not published yet, or no internet), it scores
your own search alone and says so. It scores and plots in `work/score/`; `$RUNS` is `full`, the
folder our results are unpacked into:

```bash
$PRINTE printe-score --pattern "$RUNS/insertion_rates_*" --ref-tsv ../ltr/${TARGET}_depth0_clean_ltr.tsv --ref-fasta ../genomes/${TARGET}.fa.fai \
  --gen-prefix gen${GE}_final.fasta.fai --exp-tsv-name gen${GE}_LTR_depth0_clean_ltr.tsv --dist-metric rms --alphas $ALPHAS --pdist-col p_dist \
  --output composite_full.tsv --threads $THREADS
$PRINTE python -m printe.grid.contour_plot --input composite_full.tsv --output contour_full.pdf --log_params --highlight_top_pct 5
$PRINTE python "$EXAMPLE_DIR/plots.py" fit --tree ../genomes/tree.nwk --sizes ../anc/ancestral_genome_size.ancestral_genome_sizes.tsv \
  --fai-dir ../genomes --bins ../anc/ancestral_summary_bins.tsv --ancestor "${ANCESTOR[@]}" --target $TARGET \
  --composite composite_full.tsv --ref-tsv ../ltr/${TARGET}_depth0_clean_ltr.tsv --best-tsv $RUNS/$BEST/gen${GE}_LTR_depth0_clean_ltr.tsv \
  --yours composite_yours.tsv -o fit.png
```

Your runs are scored by the same `printe-score` command with
`--pattern '../search/insertion_rates_*'`, into `composite_yours.tsv`.

**You'll see**

After tables of the five best fits and of your runs, and a report on the fit maps
(`work/score/contour_full.pdf`, the score over each pair of settings), a summary:

```
best fit: insertion rate 1.82783e-11, deletion rate 5.00448e-12 per bp per generation; solo-LTR 15%; length bias 10
                      Chis      best fit
LTR-RTs              2,281         5,598
LTR-RT bp       14,881,326    25,183,201
genome bp       77,065,948    76,222,829
your run (insertion 1.27671e-11, deletion 1.39909e-12): score 1.234, would rank 12 of 212 in the full search
your run (insertion 1.01023e-11, deletion 1.60429e-11): score 1.367, would rank 207 of 212 in the full search
```

then `work/score/fit.png`, the figure at the top of this page. It draws our full search, so
yours should look the same, but in the PrinTE image's font (DejaVu Sans); your own runs appear
only in the lines above.
Ours: [expected/score_demo.txt](expected/score_demo.txt), all scores of your runs in
[expected/composite_yours.tsv](expected/composite_yours.tsv), and the ten best of our full
search in [expected/composite_full_top10.tsv](expected/composite_full_top10.tsv).

**What it means**

- Our best fit inserts 1.83 × 10⁻¹¹ TEs per bp per generation, deletes 5.0 × 10⁻¹² and ends
  at 76.22 Mb, against Chis's 77.07. In 8.9 million generations it deleted 2,705 TEs, with the
  strongest bias toward long ones (length bias 10). Your run on target would rank 12 of 212,
  and the one that ended below the size band 207; runs on target score 1.072 to 1.379, mostly
  through their age profiles ([expected/fit_checks.tsv](expected/fit_checks.tsv)).
- `fit.png` reads like the paper's Fig. 7. The score landscape (c, lower is closer) is one thin
  stripe, the runs on target. Below a deletion rate of about 10⁻¹² it stands upright at an
  insertion rate of 1.0 × 10⁻¹¹, since deletions that rare remove too little to matter. Above
  it the stripe bends to the right, as runs insert more to make up for what they delete, and
  there the scores are best; the star is the best fit. The best 5% of all 1,100 runs (e–h,
  55 dots) insert 1.0–1.8 × 10⁻¹¹ and most have deletion rates above 10⁻¹³, while their
  solo-LTR % and length bias cover the whole range; the bar is the best fit. (The printed
  report's "best 5%" is narrower: the 11 best of the 211 runs scored.) In d the best
  fit's LTR-RTs are older than Chis's, and 2.5 times as many. Panels a and b repeat Step 4's
  tree and the ancestor's age profile, which the simulation started from.
- [What the fit tells you](#what-the-fit-tells-you) reads these results.

**For your species**

- With `FULL=1`, or for a species we have no full results for, Step 10 scores your own search in
  `work/search`, and draws the fit maps once 3 or more runs are scored.
- `ALPHAS` sets the weights. [What the fit tells you](#what-the-fit-tells-you) shows why to try
  `"1 1 10 1"`, which also scores LTR-RT count and bp.
- Our full results fit only Chis, from this ancestor, over 8.9 million generations: they carry a
  manifest saying so, and Step 10 refuses them for any other target.

<details>
<summary>How we made our full results</summary>

- **The search**: the commands of Step 8 with `FULL=1` (`init`, the launcher, `harvest`, `next`),
  100 runs per round, run round by round as small cluster jobs in place of `run_loop`. Round 0
  spread 100 settings over the wide ranges and landed 1 on target, and the next three rounds
  1 more between them. From round 4 on, 23 to 38 of each round's 100 runs landed, for 1,100
  runs and 211 on target after 11 rounds
  ([expected/search_summary.tsv](expected/search_summary.tsv)). The outcome of every run, and
  the round that ran it, is in [full_results/all_runs.tsv](full_results/all_runs.tsv).
- **The annotation**: Step 9 on all 211 genomes on target, 8 threads each.
- **The download** (13 MB, attached to PrinTE's v1.0.4 release, as it is too large for the
  repository): for each run on target, its final genome's index (`.fai`, the chromosome lengths)
  and its LTR-RT table cut to the two columns scoring needs, `seq_id` and `p_dist`; plus
  `manifest.tsv` (target, ancestor, generations), `all_runs.tsv` and `round0_combos.tsv`.

</details>

## What the fit tells you

**What it does**

What Steps 8–10 pin down, what they leave open, and where the simulations and Chis disagree.

**You'll see**

Chis, our best fit and the 211 runs on target
([expected/fit_summary.txt](expected/fit_summary.txt),
[expected/fit_checks.tsv](expected/fit_checks.tsv)); the last line divides the gain in intact
LTR-RT bp since the burn-in by the gain in genome size:

```
                                    Chis   best fit   211 on target
genome (Mb)                        77.07      76.22   75.54–78.60
intact LTR-RTs                     2,281      5,598   4,219–5,618
intact LTR-RT bp (Mb)              14.88      25.18   24.87–27.80
median p-distance                  0.019      0.039   0.039–0.050
share of growth in intact LTR-RTs   0.32       0.66   0.64–0.71
```

**What it means**

- **Genome size ties the insertion rate to the deletion rate.** From 45 Mb over 8.9 million
  years, a run that deletes little ends at Chis's size only if it inserts about 1.0 × 10⁻¹¹
  TEs per bp per generation: the 144 runs on target with a deletion rate under 10⁻¹³ all
  insert 0.96–1.05 × 10⁻¹¹. A run that deletes more must insert more to end at the same
  size, up to 1.83 × 10⁻¹¹ among the 32 with a deletion rate of 10⁻¹² or more. An ancestor
  elsewhere in its 21–96 Mb interval would move these rates far more than that spread.
- **The LTR-RT ages favor the runs that delete.** The ten best fits all delete, at
  2.5 × 10⁻¹² to 1.7 × 10⁻¹¹ per bp per generation (1,320 to 9,419 TEs each), and insert
  1.2–1.8 × 10⁻¹¹. The 77 runs on target that deleted no TE score 1.300 to 1.371, against
  the best fit's 1.072. Turnover replaces old copies with new ones, which brings the simulated
  LTR-RTs closer to Chis's young ones ([expected/fit_checks.tsv](expected/fit_checks.tsv)).
- **The search does not show where that trend ends.** It is steered toward Chis's size, not
  toward the best score, and runs with this much turnover seldom land on target: only 3 of
  the 211 insert more than 1.5 × 10⁻¹¹, and the best fit has the highest insertion rate of
  all. So the best fit marks the edge of what the search sampled, not an optimum it closed in
  on. Solo-LTR % and length bias stay open: neither alone explains any of the score's
  variation (cross-validated R² below zero for both, in each of our two reports;
  [log lines](expected/log_excerpts.txt)).
- **The simulations match Chis's size, not its content.** Every run on target carries 1.8 to 2.5
  times Chis's intact LTR-RTs (1.7 to 1.9 times their bp), and older ones, the best fit
  included. Here a genome grows only by intact LTR-RT insertions; real Chis gained much of its
  DNA in other forms (TE fragments, decayed copies, solo-LTRs, other DNA): LTR_peel finds two
  thirds of the simulated growth as intact LTR-RTs, but a third of Chis's. So read the rates
  as those needed if all of Chis's growth were intact LTR-RT insertions.

**For your species**

- Compare LTR-RT count, bp and ages, not just size: see Step 10's summary, `fit.png` and
  `work/score/composite_full.tsv`.
- Score count and bp too: delete `work/score` and run `ALPHAS="1 1 10 1" bash steps/10_score.sh`.
  Here that favors the runs with the fewest LTR-RTs instead: the best has 4,343, still 1.9
  times Chis's (our [ten best](expected/composite_full_count_bp_top10.tsv) under these weights).
- Judge whether your question needs a model that also adds non-intact TE DNA: if your target
  holds far fewer intact LTR-RTs than its simulations, the rate describes the model, not the
  plant.

<details>
<summary>Caveats: what this fit does not show</summary>

- **Chromosome 4 only.** The rates describe these chromosomes, not whole genomes (Step 1).
- **The ancestor's size is uncertain.** Its 95% interval runs from 21 to 96 Mb; the search starts
  from the middle estimate, 45 Mb (Step 4).
- **The 8.9 million years are fixed** by the tree's calibration, and the rates scale with them
  (Step 2).
- **Constant rates, one lineage.** Each run keeps one insertion and one deletion rate for the
  whole 8.9 million years along the single branch to Chis, so a burst of activity, or any change
  along the way, is averaged out.
- **Effective rates.** These are the rates at which this model reproduces Chis's size, not
  measured rates of transposition or deletion.
- **Synthetic chromosomes.** The burn-in has 4 synthetic chromosomes, not homologous to Chis's 2;
  only totals and age profiles are compared.
- **The search follows size.** It stops once 200 runs are on target, wherever their scores
  lie, so it maps the settings that reach Chis's size better than it finds the best-scoring
  ones.
- **LTR_peel is the measuring tool.** In the best fit it calls 5,598 intact LTR-RTs where
  PrinTE's own records hold 5,906 (95%), and it searches simulated genomes twice (Step 7).
- **The tutorial's ranges come from our answer**, so its 10 runs are not a search (Step 8).
- **Reruns.** Every step is seeded and `THREADS` changes only the speed, but LTR_peel's calls
  can differ a little from one computer or run to the next, and with them the numbers from
  Step 3 on ([Run it](#run-it)).

</details>

## Use your own species

The steps read everything from config.sh, so a new species needs no change to the scripts. Work
in a copy of this folder. The images are linked rather than copied, and the copy gets an empty
accessions table, so Step 1 uses your own genome files and never downloads or deletes one:

```bash
mkdir ../my_species
cp -r config.sh run_all.sh plots.py steps ../my_species/
ln -s "$PWD/printe.sif" "$PWD/ltr_peel.sif" ../my_species/
cd ../my_species
mkdir -p data work/genomes
printf 'species\taccession\tsequence_md5\n' > data/accessions.tsv
```

1. **Genomes**: one FASTA per species, `work/genomes/<tip>.fa` ([Step 1](#step-1-get-the-genomes)).
2. **A dated tree**: set `TREE` ([Step 2](#step-2-check-the-dated-tree)).
3. **Proteins** of your species or a close relative: set `PROTEINS`
   ([Step 3](#step-3-find-the-ltr-rts-in-each-genome)).
4. **config.sh**: on each line you edit, change the value after `:-`, for example

   ```bash
   SPECIES=(${SPECIES[*]:-SpA SpB SpC SpD})
   TREE=${TREE:-/path/to/my_tree.nwk}
   ```

   Set `SPECIES` (your tips), `ANCESTOR`, `TARGET`, `TREE`, `PROTEINS`, `GEN_TIME`,
   `MUT_RATE`, `TSTV`, `CDS_PERCENT` and `FRAG_PERCENT`
   ([Step 6](#step-6-build-the-ancestor-genome-the-burn-in)), and `THREADS`. Add every folder
   that holds your input files to `BINDS`, comma-separated, as in
   `BINDS=$EXAMPLE_DIR,/path/to/data`: a container sees only your home folder, the current
   folder and these.
5. **Run Steps 0–7** with `bash run_all.sh --until 07`, and check the F1 of
   [Step 7](#step-7-check-ltr_peel-on-the-simulated-ancestor) before going on.
6. **The search.** Our tutorial ranges and full results fit Chis only, and Step 10 refuses our
   results for any other target. Set `FULL=1`: Step 8 then searches wide ranges in rounds until
   200 runs land in the size band ([Step 8](#step-8-evolve-the-ancestor-toward-chis)). A full
   search needs at least 30 runs in its first round, the fewest it learns from, so round 0 runs
   `N_RUNS` or 30 settings, whichever is more. With fewer than 30 `THREADS`, those 30 runs take
   one thread each and run `THREADS` at a time, the rest starting as others finish. Each later
   round runs `N_RUNS` new settings, which split `THREADS` between them, so set
   `N_RUNS` to `THREADS` to give each run one thread: we ran 100 per round, one thread each.
   Step 9 then finds the LTR-RTs in every genome on target, and Step 10 scores them all. Read
   [What the fit tells you](#what-the-fit-tells-you) before you trust the rates.
7. **Compute.** Our full search ran 1,100 runs, one thread each, in about 50 thread-hours
   ([log lines](expected/log_excerpts.txt)); runs that leave the size band stop early.
   LTR_peel then took a median of 18 min per genome on 8 threads, so 200 genomes take roughly
   30 hours on 16 cores ([expected/fit_checks.tsv](expected/fit_checks.tsv)). Both grow with
   genome size and repeat content, and the simulation also with the number of generations.
8. **Write down your judgment calls**: `GEN_TIME`, `MUT_RATE`, `CDS_PERCENT`, `FRAG_PERCENT` and
   `SIZE_TOL` are choices, and the ancestor's size is one estimate in a wide interval
   ([Step 4](#step-4-rebuild-the-ancestor)).
