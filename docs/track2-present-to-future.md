# Present → future: project a genome forward

Take a faithful copy of a present-day genome, evolve it forward under many TE rates, and see
which rates keep it stable and which make it grow or shrink. PrinTE's docs call this Track 2.

[Back to the README](../README.md)

---

**You get** the TE insertion and deletion rates (with the solo-LTR % and length bias) under
which your genome holds its size and TE content over a short horizon, about a million years,
and the rates that make it expand or erode.

**You need**

- one genome assembly, rebuilt as a digital replica: by PrinTE, from an LTR_peel annotation of
  your genome, or by [TEgenomeSimulator](https://github.com/Plant-Food-Research-Open/TEgenomeSimulator),
  as in the paper ([Build a digital replica](#1-build-a-digital-replica));
- PrinTE ([install](install.md)). With the container, type `./printe.sif` in place of
  `printe` and in front of PrinTE's other commands (`printe-track1`, `python -m printe...`).

**Runs on** a Linux server or cluster: building the replica runs LTR_peel or
TEgenomeSimulator, which need Linux, and the search runs 100 or more simulations.

**Time and compute:** the replica (LTR_peel on your genome, about 25 min per 50–77 Mb genome on 8
threads, for PrinTE's; a RepeatMasker run for TEgenomeSimulator's), then a grid search of 100 or
more simulations on a server or cluster. For scale, the tutorial's search ran 900
simulations of a 45–77 Mb genome over 8.9 million generations in 1.5 hours on 100 threads.
On one machine, a round starts all its runs at once, each needing about 4 times the genome's
size in memory (100 runs of a 180 Mb genome: about 72 GB), and each run keeps every genome it
saves until the round ends (100 runs × 10 saves × 180 Mb: about 180 GB of disk); use fewer runs
per round, or SLURM, for big genomes. Scoring the runs with `printe-score` adds an LTR-RT
annotation of each one (LTR_peel: about 25 min per genome on 8 threads); the stability map
below needs none.

## How this differs from Ancestor → present

| | **[Ancestor → present](track1-past-to-present.md)** | **Present → future** |
|---|---|---|
| **You start from** | a time-scaled tree + TE annotations for a clade | one present-day genome |
| **Build the burn-in with** | **PrinTE** (from a reconstructed ancestor) | **PrinTE** or **TEgenomeSimulator** (a digital replica) |
| **You evolve toward** | the **real** present-day genome | an unknown future |
| **You can score the result?** | **Yes** - against the real genome | **No** - the future hasn't happened |
| **Typical question** | Did TE activity **speed up or slow down** over time? | Under which parameters does the genome stay **stable**? |
| **Typical horizon** | the full branch length (millions of years) | short (~1 My) |

There is no future genome to compare against, so instead of fitting, you **scan for
stability**: under which PrinTE parameters does a faithful replica of the genome stay roughly
unchanged in size, TE content and age distribution over a short horizon (~1 My)?

## 1. Build a digital replica

Pick one route. Both end with `replica.fa` and `replica.bed`, the genome the search starts from.

| | **With PrinTE** | **With TEgenomeSimulator** (as in the paper) |
|---|---|---|
| **Reads your genome with** | LTR_peel, as Ancestor → present does | RepeatMasker, in TEgenomeSimulator's container |
| **The replica copies** | its size, % genes and intact LTR-RTs (their share of the genome, superfamilies and ages, from its own elements); every other TE, solo-LTRs included, becomes a filler fragment, and the chromosomes are of equal length | the make-up of every TE class, approximated |

### With PrinTE

This is the burn-in that Ancestor → present builds for a reconstructed ancestor, made from your
living genome's own numbers instead:

1. Find your genome's intact LTR-RTs with LTR_peel ([Annotating LTR-RTs](ltr-annotation.md)),
   naming the output `my_genome` so the commands below find it:
   `cp "$(python -m printe.paths TAIR10.pep.fa.gz)" .`, then
   `./ltr_peel.sif --genome my_genome.fa --proteins TAIR10.pep.fa.gz --max-rounds 1 --no-plots --threads 16 --out_prefix my_genome`.
   It writes `my_genome_depth0_clean_ltr.tsv` and `my_genome_depth0_clean_ltr.fa`.
2. Build a library of your genome's elements, `lib_clean.fa`, and their superfamily weights,
   `ratios.tsv` (as the tutorial's
   [Step 5](../examples/arabidopsis/README.md#step-5-build-the-te-library) does for several
   species). In the folder holding the step 1 files and `ltr_peel.sif`:

```bash
# Perfect copies of your LTR-RTs (both LTRs identical, as if just inserted), made by
# Kmer2LTR inside LTR_peel's image: writes my_genome_k2l.perfect_5p.fa
apptainer exec ltr_peel.sif env PYTHONPATH=/opt/ltr_peel/tools/Kmer2LTR/src \
    python -m kmer2ltr my_genome_depth0_clean_ltr.fa -o my_genome_k2l.tsv --perfect-ltr-rt 5p -t 8
# One family that supplies the TE fragments: the first MITE/DTA of PrinTE's bundled library
gzip -dc "$(python -m printe.paths maize_rice_arab_curated_TE.lib.gz)" \
  | awk '/^>/ {n = split($1, a, "#"); keep = !found && n > 1 && a[n] == "MITE/DTA"; found = found || keep} keep' > filler.fa
# The library (other letters than A, C, G, T become T) and each superfamily's weight
cat my_genome_k2l.perfect_5p.fa filler.fa > lib.fa
python -m printe.util.fix_non_ATGC lib.fa > lib_clean.fa
printe-track1 ratios --ltr-tables my_genome_depth0_clean_ltr.tsv --filler MITE/DTA -o ratios.tsv
```

<details>
<summary>The same with PrinTE's container</summary>

```bash
apptainer exec ltr_peel.sif env PYTHONPATH=/opt/ltr_peel/tools/Kmer2LTR/src \
    python -m kmer2ltr my_genome_depth0_clean_ltr.fa -o my_genome_k2l.tsv --perfect-ltr-rt 5p -t 8
apptainer exec printe.sif cat "$(apptainer exec printe.sif python -m printe.paths maize_rice_arab_curated_TE.lib.gz)" \
  | gzip -dc \
  | awk '/^>/ {n = split($1, a, "#"); keep = !found && n > 1 && a[n] == "MITE/DTA"; found = found || keep} keep' > filler.fa
cat my_genome_k2l.perfect_5p.fa filler.fa > lib.fa
./printe.sif python -m printe.util.fix_non_ATGC lib.fa > lib_clean.fa
./printe.sif printe-track1 ratios --ltr-tables my_genome_depth0_clean_ltr.tsv --filler MITE/DTA -o ratios.tsv
```

In step 3, likewise put `./printe.sif` in front of `printe-track1`, and type `./printe.sif`
in place of `printe`.

</details>

3. Build the replica. Set `-cn`, `-P`, `-ftp` and `-TsTv` to your genome's values first (below
   the block):

```bash
# your genome's size (SIZE), its % in intact LTR-RTs (ITP), and their ages as -mb bins
eval "$(printe-track1 burnin-args --genome my_genome.fa \
    --ltr-table my_genome_depth0_clean_ltr.tsv --out-bins replica.LTR.bins.freq)"
printe --burnin_only -sz "$SIZE" -itp "$ITP" -mb replica.LTR.bins.freq \
    -cn 10 -P 20 -ftp 30 -TsTv 2.0 -cl lib_clean.fa -r ratios.tsv -t 8
cp burnin.fasta replica.fa && cp burnin.bed replica.bed
```

Set `-cn` to your genome's number of chromosomes, `-P` to its % in genes (add `-c your_cds.fa`
when genome size × % genes is over 28.6 Mb, the bundled CDS), `-ftp` to its % in all other TEs
(its total TE % from a whole-genome annotation such as EDTA's, minus `ITP`), and `-TsTv` to your
species' transition/transversion ratio. `burnin.stat` shows what you asked for beside what was
reached. The age bins are those Ancestor → present uses for an ancestor: 50 bins up to a
p-distance of 0.15, older LTR-RTs left out (`--n-bins`, `--bin-max`). On a 5 Mb test genome this
route took 6 s and matched its size within 0.2% and its intact LTR-RT share within half a
percentage point.

### With TEgenomeSimulator

Run [TEgenomeSimulator](https://github.com/Plant-Food-Research-Open/TEgenomeSimulator) in its
TE Composition Approximation mode (`-M 2`), which builds a simulated genome whose TE make-up
approximates your real one. Give it your genome (`-g`) and your TE library as both `-r` and
`-r2`; it masks the genome with RepeatMasker, which its container includes (its README has the
full command). It writes `<prefix>_genome_sequence_out_final.fasta` and
`<prefix>_repeat_annotation_out_final.gff`, where `<prefix>` is its `-p`.

Convert them to PrinTE format. The converter needs PrinTE's processed copy of the TE library
you gave TEgenomeSimulator (`lib_clean.fa`), so make that first:

```bash
PREFIX=my_genome     # the -p you gave TEgenomeSimulator
# Processes my_TE.lib and writes lib_clean.fa (plus a 1 Mb burn-in you can delete).
printe --burnin_only -sz 1Mb -cn 1 -P 4 -itp 10 -i my_TE.lib
python -m printe.util.gff_to_bed "${PREFIX}_repeat_annotation_out_final.gff" replica.bed --lib lib_clean.fa
cp "${PREFIX}_genome_sequence_out_final.fasta" replica.fa
```

<details>
<summary>What the converter does and checks</summary>

`gff_to_bed` turns the GFF's 1-based closed coordinates into BED's 0-based half-open ones,
gives the pieces of each TE one element ID when the GFF names identify elements, and copies
each LTR-RT family's `~LTRlen` from `--lib`. Without `--lib` it warns: the imported LTR-RTs
would never transpose or leave solo-LTRs. A record of only an LTR or only the internal region
(its name ends, before the `#`, in a part marker such as `_LTR` or `_INT`, as in
`TE_00000004_INT#LTR/Copia`) is not a whole LTR-RT: it is marked `_FRAG` and gets no
`~LTRlen`, and the converter warns once with the number of such records. A record whose
strand is not + or -, or whose start is not between 1 and its end, stops the conversion with
the file and line, and nothing is written.

</details>

### Check that it loads

Either way, one short step from the replica should run cleanly (for TEgenomeSimulator's
replica, first make its `ratios.tsv` as described at the start of section 2):

```bash
printe -f replica.fa -b replica.bed -cl lib_clean.fa -r ratios.tsv -ge 100000 -st 100000 -t 8
```

## 2. Scan for the stability regime

Use the same [grid search](grid-search.md) as Ancestor → present, but with the **replica genome
as the reference**, a **tight size band** around the current size, and a **short horizon**.

**First, a ratios file that matches your library.** PrinTE's replica comes with one
(`ratios.tsv`); for TEgenomeSimulator's, make it now. The search runs use fixed rates, and with
fixed rates each new insertion's superfamily is drawn from the ratios file: a superfamily
missing from it is never inserted. The bundled `ratios.tsv` names the superfamilies of PrinTE's
bundled library. If yours names them differently (`LINE/L1`, `DNA/hAT-Ac`, ...), copy the bundled
file and edit it, so that its rows are your library's `#class/superfamily` names, weighted by
their share of your genome's intact TEs (its format:
[the TE ratios file](simulator.md#phase-1---the-burn-in-genome)).

Then start the search in a folder of its own, next to the replica's. For example, with a
current genome of ~180,000,000 bp:

```bash
mkdir search && cd search
# PrinTE's replica: its ratios.tsv. TEgenomeSimulator's: a ratios file whose superfamilies
# match your library; to start from the bundled one:
#   cp "$(python -m printe.paths ratios.tsv)" my_ratios.tsv
RATIOS=../ratios.tsv

python -m printe.grid.guided_search init --samples 100 --seed 7 \
    --ins-start 1e-10 --ins-end 1e-13 --del-start 1e-10 --del-end 1e-13 \
    --sr-start 5 --sr-end 95 --sr-step 10 --k-start 0 --k-end 10 --k-step 2 \
    --ge 1000000 --st 100000 --mut 1.3e-8 --tstv 2.0 \
    --mxgs 181800000 --mngs 178200000 \
    --bed ../replica.bed --fasta ../replica.fa \
    --clean-lib ../lib_clean.fa --ratios "$RATIOS" --threads 64
```

On one machine, `--threads` is shared by the runs of a round, at most that many running at a
time. On SLURM it is each run's cores unless you pass `--slurm-cpus` (4 is plenty). `init`
prints what each run will request and the command that launches the round; [Grid search](grid-search.md) explains how to run the rounds, locally or on SLURM.

By default `init` lets runs go past the band before stopping them early: PrinTE stops a run only
once it is confidently outside the band widened by 10% on each side (`--stop-margin 0.10`), here
about 160-200 Mb rather than 178.2-181.8 Mb. Whether a run held steady is still judged on the
tight band. Add `--stop-margin 0` to stop runs at the tight band itself, which saves compute but
can stop runs that would have ended inside it, as early projections overshoot (see the
[grid search](grid-search.md)).

## Reading the result

**The stability map.** After each round, `printe-grid harvest` (which `run_loop` runs for you)
writes `training_data.tsv` in the search folder, one row per run: its four settings
(`ins`, `del`, `sr`, `k`), its final `genome_size` and its `direction`:

- `hit`: it ended inside your size band, so it **held steady** in size;
- `too_large` / `too_small`: the genome grew or shrank out of the band. `source` says whether
  the run finished (`completed`) or was judged on its last projection (`projected`): stopped
  early, or not finished when harvested.

The hits are your stability regime; `printe-grid map`, run in the search folder, draws
`direction` over insertion × deletion rate in `direction_map.pdf`, to show its shape. Not every hit is balanced turnover: in the low-rate corner almost nothing happens, and
the genome holds steady because it is inactive. Each run's `pipeline.report` counts its
insertions and deletions, which tells the two apart. The grid runs skip post-processing, so they draw no plots of their own. Each run's
`genome_size_trajectory.tsv` holds its genome size in bp after every step (flat = stable). To
judge TE content and ages as well as size, annotate the runs and the replica as in the grid
search and score each run against the replica with `printe-score` (low Composite = stayed close
to the start). Rank Composite among the hits only: the default weights favour TE ages over
size, so a run that grew out of the band can still score best. Because there is no ground truth, treat Present → future as **hypothesis
generation** about genome stability - report *which rate regimes maintain the genome* and which
let it expand or erode, not a single historical rate.
