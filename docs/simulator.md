# Run your own simulation

Simulate a genome under rates you choose: the commands for common runs, then how the
simulator works, every option, and what a run writes.

[Back to the README](../README.md)

---

**You get** a simulated genome (FASTA) at every step you ask for, a BED of where every gene
and TE is in it, a table of the TEs inserted and deleted per step, and summary tables and
plots of the whole run.

**You need** PrinTE ([install](install.md)) and nothing else: it ships a TE library and genes.
Your own genome or TE library are optional.

**Runs on** a Mac or Linux; a laptop is enough.

**Time:** each recipe below takes 5-50 s on a laptop (Apple M2 Pro), using under 1 GB of
memory. Dating the LTR-RTs (`--postproc`, the last recipe) takes far longer: tens of minutes.

## Common recipes

Run these in a directory you can write to: PrinTE writes everything into the directory you
start it from. Run `printe` on its own for a short menu, or `printe -h` for every option.

- **Build a starting genome and stop**: 100 Mb, 1 chromosome, 4% genes, 10% intact TE. Writes
  `burnin.fasta`, `burnin.bed` and `burnin.stat` here.

  ```bash
  printe --burnin_only -sz 100Mb -cn 1 -P 4 -itp 10
  ```

- **Evolve a genome with variable rates**, which follow the genome's own TE and gene content
  ([Variable rates](#variable-rates)), for 30,000 generations, saving it every 10,000:

  ```bash
  printe -sz 135Mb -cn 5 -P 20 -itp 21 -ir 1e-6 -dr 4e-6 -ge 30000 -st 10000 -t 8
  ```

  `-t` is the number of CPU threads; up to your computer's number of cores helps.

- **Evolve a genome with fixed rates**, constant insertions and deletions per bp per
  generation ([Fixed rates](#fixed-rates)):

  ```bash
  printe -sz 113Mb -cn 20 -P 20 -itn 6000 -F 3e-11,5e-11 -ge 300000 -st 100000 -t 8
  ```

- **Extend a finished run**, here the fixed-rate run above with new rates: in that run's
  folder, give a larger `-ge`,
  the run's own `-st` (and `--seed`, if you set one) and `--continue`. Options you leave out,
  such as the library and ratios, keep the run's values, except `-t`
  ([Resuming and extending a run](run-folder.md#resuming-and-extending-a-run)):

  ```bash
  printe -ge 400000 -st 100000 -F 7e-11,1e-11 -t 8 --continue
  ```

- **Start from your own genome** instead of a simulated one. The BED must be in PrinTE's
  format ([Starting from your own genome](#starting-from-your-own-genome)), and `-i` should be
  your clade's TE library. Give rates: the defaults make almost no events in a short run.

  ```bash
  printe -f genome.fasta -b genome.bed -i my_TE.lib -F 1e-9,1e-9 -ge 20000 -st 10000
  ```

- **Reuse the processed TE library.** A run starts by processing the TE library
  (`=== TE Library Processing ===`), which aligns each LTR-RT against itself to find its
  LTRs. For the bundled library the alignments ship with PrinTE, so this takes seconds. For
  a library of your own it takes a minute or more, and in a short run that is most of the
  run time. PrinTE writes the result as `lib_clean.fa` in the run's folder, and `--continue`
  uses it again. To skip the step in another run, pass the file with `-cl`:

  ```bash
  printe --burnin_only -sz 100Mb -cn 1 -P 4 -itp 10 -cl lib_clean.fa
  ```

- **Date the LTR-RTs of a finished run**: in its folder, rerun its command with
  `--continue --postproc` and the same `-ge` (`--postproc` under
  [General options](#general-options)):

  ```bash
  printe -sz 135Mb -cn 5 -P 20 -itp 21 -ir 1e-6 -dr 4e-6 -ge 30000 -st 10000 -t 8 --continue --postproc
  ```

  Dating is slow: each intact LTR-RT is aligned on its own, in the starting genome and the
  last one. For the variable-rate run above (about 3,800 intact LTR-RTs in each) it took
  8 min on 8 cores of a Linux server and 37 min on a 10-core laptop; the terminal counts down
  as it goes, and its first estimate is high. The first time, it downloads a dating tool (Kmer2LTR), so it needs internet.

**If something fails,** look at `pipeline.error` in the directory you ran from. On a
successful run it holds only banners, warnings and notes, so an error message or a traceback
in it is the real problem. A mistake on the command line is reported on the terminal before
any log is written. [Troubleshooting](troubleshooting.md) covers the common ones.

## How a run works

A PrinTE run has two phases:

- **Phase 1 - burn-in.** Build a starting genome: a synthetic genome seeded with genes and TEs
  (the paper's Synthetic Genome Mode). Skipped if you supply your own genome (`--fasta`/`--bed`,
  the paper's Custom Genome Mode) or resume a run (`--continue`).
- **Phase 2 - generation loop.** For each step: *mutate* the whole genome for the step's
  generations, *insert* new TEs, *mutate the new TEs* for the part of the step after their
  insertion (a decay-sampled window: the earliest insertion of the step gets the longest),
  *excise*, then *rebuild the TE library* from the genome's intact TEs. The next step copies
  from that library, so new copies carry the mutations of their source element. Each step
  writes `gen<N>_final.{fasta,bed,lib}`.

PrinTE models both **copy-and-paste** and **cut-and-paste** transposition.
Families flagged `cutpaste` in the `transposition` column of `ratios.tsv` never copy
themselves. Instead, each intact member a step deletes is re-inserted, from its own family,
in the next step. Real cut-and-paste transposons do not always conserve copy number, so
`--cutpaste_reinsertion` sets the average number of re-insertions per excision: 1.0 (the
default) re-inserts each excised element once, below 1.0 gives a net loss (failed
re-insertion), and above 1.0 a net gain. An excision whose family has no member left in the
step's library to copy from is not repaid: its debt is dropped, with a log line.

## Phase 1 - the burn-in genome

PrinTE's burn-in is flexible enough to mimic the composition of almost any real genome. It does
**not** create solo-LTRs in the burn-in - those arise during Phase 2.

**Inputs:**

1. **CDS FASTA (`--cds`)** - the **genes** inserted into the synthetic genome. The default is
   *Arabidopsis thaliana* TAIR10 CDS (19,621 sequences, 28.6 Mb in all). To request more genes
   than that (`--cds_percent` / `--cds_num`), supply your own CDS FASTA. Each CDS is inserted at
   most once. So with the default CDS, 20% genes fits a genome of up to 143 Mb; asked for more,
   PrinTE places all 28.6 Mb and goes on, with a warning (`Using all available CDS`): `-P 25` in a
   150 Mb genome gives 19.09%. Check `burnin.stat`.

2. **TE library FASTA (`--TE_lib`)** - the **TEs** to insert. Headers must use **RepeatMasker
   format**:

   ```
   >[name]#[class]/[superfamily]
   >Os2670#MITE/Tourist
   ```

   The supported `#[class]/[superfamily]` suffixes are listed in `ratios.tsv`. TEs are sampled
   with replacement, so a single element can be inserted many times - **larger libraries give
   more diverse TE landscapes**. Control abundance with `--intact_TE_percent`/`--intact_TE_num`
   (intact) and `--frag_TE_percent`/`--frag_TE_num` (fragmented). In the burn-in, genes and TEs
   are laid out in tandem (no nesting) at random distances ≥ 20 bp apart.

3. **TE ratios file (`--TE_ratio`, default `ratios.tsv`)** - the relative frequency of each
   superfamily. Columns:

   1. `class`
   2. `superfamily`
   3. `weight` of **intact** TE
   4. `weight` of **fragmented** TE
   5. `transposition` (optional) - `cutpaste` for cut-and-paste DNA transposons; blank or
      `copypaste` for copy-and-paste TEs (the default).

   ```text
   # class   superfamily   intact   fragmented   transposition
   DNA       Helitron      0.07     0.07         copypaste
   MITE      DTH           0.07     0.07         cutpaste
   LTR       Gypsy         0.19     0.19         copypaste
   ```

   The weights are normalized to sum to 1 and are per-insertion draw probabilities: each new
   TE is first assigned a superfamily with probability equal to its weight (intact and
   fragmented columns drawn separately), then a random library member of that superfamily.
   So `LTR/Gypsy` at `0.19` means 19% of new intact insertions are Gypsy; `--intact_TE_percent`
   and `--frag_TE_percent` set only the total TE amount, and the bp per superfamily also
   depends on the lengths of its members. A superfamily with no member in the library gets no
   draws, with a warning, and its weight goes to the others. Lines starting with `#` are
   comments, and a malformed row stops the run with its file and line. In Phase 2 the weights
   choose the superfamilies of born TEs and, with fixed rates, of the copy-and-paste
   insertions; with variable rates, new copies follow the genome's own intact TEs (see below).
   `printe-track1 ratios` writes weights as element-count shares by default (`--weights bp`
   for bp shares). A ready-made `ratios_ltr_only.tsv` is included for LTR-only studies.

**Key burn-in parameters:**

- **`--size` / `--chr_number`** - total genome size (must carry a `kb`/`Mb`/`Gb` suffix, e.g.
  `135Mb`) and chromosome count. Work is parallelized per chromosome, so more chromosomes
  generally run faster (but avoid oversplitting).
- **`--TE_mut_k` / `--TE_mut_Mmax`** - the age (substitution-divergence) distribution of TEs in
  the burn-in. TE mutations are clock-like, but old elements are preferentially lost, so the
  *observed* distribution skews young. `--TE_mut_k` sets the decay slope (larger → more young
  TEs); `--TE_mut_Mmax` sets the maximum divergence (use `--TE_mut_Mmax 0` to disable aging).
  PrinTE writes the chosen distribution to `burnin_mut_dist.pdf`.
- **`--mutation_bins`** - supply an explicit TE age distribution (a 3-column `start end frequency`
  file) instead of the decay model. **This is how the past→present track injects a reconstructed
  ancestral age distribution** (overrides `--TE_mut_k`/`--TE_mut_Mmax`).
- **`--burnin_only`** - build the burn-in and stop (no `-ge`/`-st` needed, and no
  `ltr_mutator`, which only Phase 2 runs).

## Phase 2 - evolving the genome

PrinTE offers two rate models. Choose one.

### Fixed rates

Constant TE insertion and deletion **per base of genome per generation**.

```bash
--fix 5e-9,1e-8     # insertion=5e-9, deletion=1e-8 per bp per generation
```

- **`--disable_genes`** - forbid TE insertion into genes (fixed mode only).

### Variable rates

Insertion and deletion scale with the genome's current composition. In each step, the
numbers of insertions, deletions and births are Poisson draws with the means below.

- **`--insert_rate`** - insertions per generation per intact copy-and-paste TE: the mean is
  `--insert_rate` × the intact TEs of copy-and-paste families × the generations, and each
  family's share of the new copies is its share of those intact TEs.
- **`--delete_rate`** - deletions per generation per unit of disrupted-gene weight: the
  mean is `--delete_rate` × the summed weights (see `--sigma`) of the genes that TEs
  disrupt × the generations. A genome with no disrupted gene loses no TEs.
- **`--birth_rate`** - births per generation per TE of the starting genome, copied from the
  original library, modeling horizontal transfer or the revival of a lost lineage (default
  1e-8; 0 turns it off): the mean is `--birth_rate` × N0 × the generations, where N0 is the
  number of TEs in the starting genome, counted once per run. The **original** library is
  `lib_clean.fa` (or `--clean_lib`), and the superfamilies of born TEs are drawn by the
  `ratios.tsv` weights. Runs started from `--fasta`/`--bed` have births too.

**Selective constraint** (variable mode). PrinTE treats genes as selectively constrained and
TEs + intergenic DNA as neutral.

- **`--sigma`** - how unevenly constraint is spread across genes. Each gene's weight is drawn
  once per run from a log-normal distribution (μ = σ², σ) and kept in `gene_selection.tsv`.
  Low → most genes similarly constrained; high → a few highly constrained, the rest mild. A
  higher σ also raises the mean weight, exp(1.5σ²), and with it the deletion rate. Visualized
  in `lognormal_distribution.pdf`.
- **`--sel_coeff`** - by default PrinTE does not purge TEs by fitness; set this to make more
  deleterious (gene-disrupting) insertions more likely to be deleted.
- **`--promoter-boundary`** - bp up/downstream of a gene where an overlapping TE still counts as
  disrupting that gene.

**Chromatin bias** (variable mode). TEs may insert/delete more readily in euchromatin. PrinTE
approximates euchromatin as the neighborhood of genes, which moves with the genes as
insertions shift them.

- **`--chromatin_buffer`** - bp around genes treated as euchromatin.
- **`--chromatin_bias_insert` / `--chromatin_bias_delete`** - euchromatin bias for insertion / deletion.

In short: use **fixed** for simple constant-rate experiments, and **variable** for dynamics
shaped by genome composition, selection, and chromatin.

### Solo-LTR formation and deletion length bias

Both apply to fixed and variable rates.

- **`--solo_rate`** - when an intact LTR-RT (one carrying `~LTRlen`) is removed, the % chance
  it leaves a **solo-LTR** rather than disappearing entirely.
- **`--k`** - length bias of deletion: longer elements (more prone to unequal recombination) are
  removed faster. A TE of length L is picked with weight exp(−k (1 − L/S)), where S is the
  95th-percentile length of the run's TE library (longer TEs count as S). At the default `--k 1`
  a TE of length S is 2.7 times as likely to be picked as a very short one; at `--k 10`, about
  22,000 times, so long elements take nearly every deletion. `--k 0` disables it. See
  `weighted_candidate_selection.pdf`. The paper's default of `--k 10` was on another scale,
  which measured each TE against the TEs then in the genome, so a k from the paper does not
  carry over.

## General options

- **`--generation_end` / `--step`** - total generations and generations per step.
  `--generation_end 3000 --step 1000` samples generations 1000, 2000, 3000.
- **`--mutation_rate` / `--TsTv`** - DNA substitution rate per bp per generation, and the
  transition/transversion ratio.
- **`--max_size` / `--min_size`** - stop Phase 2 early once a regression projection of the
  terminal genome size is *confidently* above (`--max_size`) or below (`--min_size`) a bound,
  given in bp or with a k, M or G suffix, where 1G = 1e9 bp (e.g. `800M`, `1.5G`). Handy for
  parameter scans that would otherwise blow up or collapse. Early projections can overshoot
  the final size by several percent, so give the bounds some room.
- **`--fasta` / `--bed`** - start from your own genome + PrinTE-format BED (skips the burn-in;
  see [Starting from your own genome](#starting-from-your-own-genome)).
- **`--continue`** - resume from the last completed generation in the working directory. Combine
  with a larger `--generation_end` (and new rates) to **extend** a finished run; left alone it
  gives the same genome as an uninterrupted run. Give the run's own `--seed` and `--step`:
  PrinTE checks them against `printe_state.tsv` and stops if they differ. Options you leave
  out (library, ratios, rates, mutation and deletion settings) keep the run's values. Details,
  also for folders of earlier PrinTE versions:
  [Resuming and extending a run](run-folder.md#resuming-and-extending-a-run).
- **`--model`** - substitution model for LTR-RT dating (`raw`, `K2P`, `JC69`; default `K2P`).
- **`--pergen_select`** - how many generations get the (slower) per-generation LTR-RT dating
  analysis (default 2 = first + last).
- **`--ex_LTR`** - drop library LTR-RTs that lack a detectable LTR (when PrinTE processes
  `--TE_lib`; a `--clean_lib` is used as given).
- **`--postproc`** - also date the intact LTR-RTs and plot their ages, which is slow. Every
  run already ends with summary tables and plots of the starting genome and each step
  ([what a run writes](run-folder.md#what-a-run-writes)), and prints the counts at the start
  and the end. `--no_postproc` leaves those out too.
  A step that fails is recorded in `pipeline.error`, the remaining steps still run, and PrinTE
  exits non-zero. To date the LTR-RTs of a finished run, rerun its command with
  `--continue --postproc` and the same `-ge`: PrinTE runs only the post-processing and leaves
  the simulated generations as they are.
- **`--verbose`** - show every step's command on the terminal. Without it the terminal shows
  each phase, each generation and the result, and `pipeline.log` holds the rest.
- **`--keep_temps`** - keep intermediate files, including every generation's `.lib` (only the
  last is kept otherwise).
- **`--seed` / `--threads`** - reproducibility and parallelism. The seed is a whole number from
  0 to 2^64 - 1 (default 42), and the same seed gives the same result at any `--threads`.
  `--threads` is used as given, also where the shell sets `OMP_NUM_THREADS`; only the CPUs
  the run may use (a Slurm allocation, say) cap it.

## Outputs

For each sampled generation, the primary outputs are the **genome** and its **annotation**. The
last generation also keeps its **evolved TE library** (earlier ones are removed unless
`--keep_temps`):

```bash
ls gen30000_final.*
gen30000_final.fasta   # genome
gen30000_final.bed     # gene + TE coordinates (PrinTE BED, see below)
gen30000_final.lib     # FASTA of the intact TEs that can transpose in the next step
```

In the `.lib`, each LTR-RT has its 3' LTR replaced by a copy of its 5' LTR, as at insertion,
and each superfamily is resampled toward its lengths in the original library, as far as the
elements still intact in the genome allow. Its headers are the bare
feature IDs (e.g. `>tuteh_AC183372_584#LTR/unknown~LTRlen:126`). You can inspect it
(`grep '>' gen30000_final.lib`) or feed it to a later run via `--clean_lib`.

The **BED** has seven tab-separated columns - `chromosome`, `start`, `end`, `feature_ID`,
`TSD`, `strand`, `element_ID` (coordinates are 0-based, half-open):

```text
chr1  1857719  1859314  tuteh_AC183372_584#LTR/unknown~LTRlen:126;CUT_BY:Os2721#DNAnona/hAT     CATTC   +  e0.41
chr1  1859314  1859734  Os2721#DNAnona/hAT;NESTED_IN:tuteh_AC183372_584#LTR/unknown~LTRlen:126  CTTCCG  +  e20000.7
chr1  1859740  1860355  tuteh_AC183372_584#LTR/unknown~LTRlen:126;CUT_BY:Os2721#DNAnona/hAT     CATTC   +  e0.41
chr1  1862094  1863435  TE_00016444_FRAG#MITE/DTA                                               NA      -  e0.42
chr1  1869245  1869502  anysaf_AC211487_11211#LTR/Gypsy~LTRlen:257_SOLO                         GCGCG   -  e10000.12
```

- `Os2721#DNAnona/hAT` is **nested inside** `tuteh_AC183372_584#LTR/unknown`, which it split in
  two: both pieces are tagged `CUT_BY` and share the host's element ID. The 6 bp between the
  nested TE and the second piece are its target-site duplication.
- `_FRAG` marks a fragmented element, `_SOLO` a solo-LTR. Neither is intact, so neither can
  transpose, but both remain available for deletion.
- The **element ID** `e<G>.<K>` is shared by every piece of one element: G is the generation
  that inserted it (0 for the genome the run started from), K its order of insertion on the
  chromosome.

The mutation reports, the cut-and-paste debt, the run state that `--continue` reads, the logs
and the figures are described in [The run folder](run-folder.md#what-a-run-writes).

## Starting from your own genome

To skip the burn-in (`--fasta genome.fasta --bed genome.bed`), your BED needs the first six
columns of the **PrinTE BED** (shown above): `chromosome  start  end  feature_ID  TSD  strand`,
with 0-based half-open coordinates, where:

- `feature_ID` ends in `#class/superfamily` matching a row in `ratios.tsv` (genes have no `#`,
  e.g. `gene1`, `gene2`, …);
- **LTR-RTs must carry `~LTRlen:<N>`** (the LTR length in bp), or they never enter the TE
  library (so never transpose) and never leave solo-LTRs;
- `TSD` is the target-site-duplication sequence, or `NA` if none;
- rows lie on the FASTA's sequences, within their length, and never overlap: an element with
  another inside it is written as pieces on either side, as in the BED above;
- columns are separated by tabs; the easiest non-nested starting line, written with them, is
  `printf 'chr1\t20000\t25000\tmyCopia_1#LTR/Copia~LTRlen:430\tATGCA\t+\n' > genome.bed`.

PrinTE checks the BED before any work and stops at the first problem, naming your file and
line. A seventh column of element IDs, as PrinTE writes, says exactly which rows are pieces of
one element; without it PrinTE links the pieces by their names, which is approximate. Your
files are never changed: the run starts from a copy that is its generation 0, also in
post-processing, whatever your files are called. Details:
[Starting from your own genome](run-folder.md#starting-from-your-own-genome).

The two supported ways to obtain a valid BED without hand-editing are **(a)** let PrinTE build
a burn-in (as in [Ancestor → present](track1-past-to-present.md)), or **(b)** convert a
TEgenomeSimulator genome (as in [Present → future](track2-present-to-future.md)):

```bash
python -m printe.util.gff_to_bed TEgenomeSimulator.gff TEgenomeSimulator.bed --lib lib_clean.fa
```

The converter turns the GFF's 1-based closed coordinates into BED's 0-based half-open ones,
gives the pieces of each TE one element ID when the GFF names identify elements, and copies
each LTR-RT family's `~LTRlen` from the library PrinTE processed (`lib_clean.fa`); see
[Present → future](track2-present-to-future.md) for what it checks. If you omit `-i/--TE_lib`
here, new insertions are drawn from the bundled default library - supply `-i your_TE.lib`
(RepeatMasker headers) so they match your organism.

## Bundled files

You do not have to supply anything to try it - these ship with the tool and are used by
default. Look at them before you build your own, so you can see the formats expected.

| file | what it is |
|---|---|
| `ratios.tsv` | how often each TE superfamily is inserted, and which ones cut-and-paste. The default `-r`. |
| `ratios_ltr_only.tsv` | the same, restricted to LTR retrotransposons |
| `maize_rice_arab_curated_TE.lib.gz` | the TE library new insertions are drawn from. The default `-i`. |
| `TAIR10.cds.fa.gz` | *Arabidopsis* CDS, used as the "genes" in a simulated genome. The default `-c`. |
| `TAIR10.pep.fa.gz` | proteins, for classifying LTR-RTs during annotation |
| `ltr-db.fa.gz` | a larger LTR-RT exemplar database. Not bundled - `make fetch-data` downloads it into `data/`. |

To see where they are on your system:

```bash
python -m printe.paths                       # source or pip install
apptainer exec printe.sif python -m printe.paths     # if you installed the container
```

That prints one line per file. Add a filename to get just that path, which you can use
straight away:

```bash
less "$(python -m printe.paths ratios.tsv)"
gzip -dc "$(python -m printe.paths TAIR10.cds.fa.gz)" | head
```

**To edit one**, copy it out first, change your copy, and pass it back:

```bash
cp "$(python -m printe.paths ratios.tsv)" my_ratios.tsv
# edit my_ratios.tsv, then
printe --burnin_only -sz 100Mb -cn 1 -P 4 -itp 10 -r my_ratios.tsv
```

With the container, the paths are inside the image, so copy the file out through it:

```bash
apptainer exec printe.sif cat "$(apptainer exec printe.sif python -m printe.paths ratios.tsv)" > my_ratios.tsv
```

The same applies to the TE library and CDS: `-i my_TE.lib` and `-c my_cds.fa`. For a
species-specific library, see [Annotating LTR-RTs](ltr-annotation.md).
