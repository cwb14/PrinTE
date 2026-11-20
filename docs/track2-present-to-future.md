# Present → future: project a genome forward

Take a faithful copy of a present-day genome, evolve it forward under many TE rates, and see
which rates keep it stable and which make it grow or shrink. PrinTE's docs call this Track 2.

[Back to the README](../README.md)

---

**You get** the TE insertion and deletion rates (with the solo-LTR % and length bias) under
which your genome holds its size and TE content over a short horizon, about a million years,
and the rates that make it expand or erode.

**You need**

- one genome assembly and its TE library, rebuilt as a digital replica with
  [TEgenomeSimulator](https://github.com/Plant-Food-Research-Open/TEgenomeSimulator), which you
  install and run yourself;
- PrinTE ([install](install.md)). The commands below run from a clone; for the container, see
  [Grid search](grid-search.md).

**Time and compute:** TEgenomeSimulator's RepeatMasker run on your genome, then a grid search of
100 or more simulations on a server or cluster. For scale, the tutorial's search ran 900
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
| **Build the burn-in with** | **PrinTE** (from a reconstructed ancestor) | **TEgenomeSimulator** (a digital replica) |
| **You evolve toward** | the **real** present-day genome | an unknown future |
| **You can score the result?** | **Yes** - against the real genome | **No** - the future hasn't happened |
| **Typical question** | Did TE activity **speed up or slow down** over time? | Under which parameters does the genome stay **stable**? |
| **Typical horizon** | the full branch length (millions of years) | short (~1 My) |

There is no future genome to compare against, so instead of fitting, you **scan for
stability**: under which PrinTE parameters does a faithful replica of the genome stay roughly
unchanged in size, TE content and age distribution over a short horizon (~1 My)?

## 1. Build a digital replica

Run [TEgenomeSimulator](https://github.com/Plant-Food-Research-Open/TEgenomeSimulator) in its
TE Composition Approximation mode (`-M 2`), which builds a simulated genome whose TE make-up
approximates your real one. Give it your genome (`-g`) and your TE library as both `-r` and
`-r2`; it masks the genome with RepeatMasker, which its container includes (its README has the
full command). Unlike Ancestor → present, TEgenomeSimulator, not PrinTE, creates the burn-in
here.

It writes `<prefix>_genome_sequence_out_final.fasta` and
`<prefix>_repeat_annotation_out_final.gff`, where `<prefix>` is its `-p`. Copy them to the
names the commands below use:

```bash
PREFIX=my_genome     # the -p you gave TEgenomeSimulator
cp "${PREFIX}_genome_sequence_out_final.fasta" TEgenomeSimulator.fa
cp "${PREFIX}_repeat_annotation_out_final.gff" TEgenomeSimulator.gff
```

## 2. Convert it to PrinTE format

Convert it and, optionally, confirm it loads. The converter needs PrinTE's processed copy of the
TE library you gave TEgenomeSimulator (`lib_clean.fa`), so make that first:

```bash
# Processes my_TE.lib and writes lib_clean.fa (plus a 1 Mb burn-in you can delete).
printe --burnin_only -sz 1Mb -cn 1 -P 4 -itp 10 -i my_TE.lib
python -m printe.util.gff_to_bed TEgenomeSimulator.gff TEgenomeSimulator.bed --lib lib_clean.fa
# Sanity check: one short evolve step should run cleanly.
printe -f TEgenomeSimulator.fa -b TEgenomeSimulator.bed -cl lib_clean.fa -ge 100000 -st 100000 -t 20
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

## 3. Scan for the stability regime

Use the same [grid search](grid-search.md) as Ancestor → present, but with the **replica genome
as the reference**, a **tight size band** around the current size, and a **short horizon**.

**First, a ratios file that matches your library.** The search runs use fixed rates, and with
fixed rates each new insertion's superfamily is drawn from the ratios file: a superfamily
missing from it is never inserted. The bundled `ratios.tsv` names the superfamilies of PrinTE's
bundled library. If yours names them differently (`LINE/L1`, `DNA/hAT-Ac`, ...), copy the bundled
file and edit it, so that its rows are your library's `#class/superfamily` names, weighted by
their share of your genome's intact TEs (its format:
[the TE ratios file](simulator.md#phase-1---the-burn-in-genome)).

Then start the search. For example, with a current genome of ~180,000,000 bp:

```bash
# a ratios file whose superfamilies match your library; to start from the bundled one:
#   cp "$(python -m printe.paths ratios.tsv)" my_ratios.tsv
RATIOS=my_ratios.tsv

python -m printe.grid.guided_search init --samples 100 --seed 7 \
    --ins-start 1e-10 --ins-end 1e-13 --del-start 1e-10 --del-end 1e-13 \
    --sr-start 5 --sr-end 95 --sr-step 10 --k-start 0 --k-end 10 --k-step 2 \
    --printe-script /path/to/PrinTE/PrinTE.sh --ge 1000000 --st 100000 --mut 1.3e-8 --tstv 2.0 \
    --mxgs 181800000 --mngs 178200000 \
    --bed TEgenomeSimulator.bed --fasta TEgenomeSimulator.fa \
    --clean-lib lib_clean.fa --ratios "$RATIOS" --threads 64
```

`--printe-script` is the `PrinTE.sh` of your clone, given in full so that you can run the
search from a folder of its own (from the container, `/opt/printe/PrinTE.sh`). `init` prints the
command that launches the round; [Grid search](grid-search.md) explains how to run the rounds,
locally or on SLURM.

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
  the run finished (`completed`) or was stopped early on a projection (`projected`).

The hits are your stability regime; plot `direction` over insertion × deletion rate to see its
shape. The grid runs skip post-processing, so they draw no plots of their own. Each run's
`genome_size_trajectory.tsv` holds its genome size in bp after every step (flat = stable). To
judge TE content and ages as well as size, annotate the runs and the replica as in the grid
search and score each run against the replica with `printe-score` (low Composite = stayed close
to the start). Because there is no ground truth, treat Present → future as **hypothesis
generation** about genome stability - report *which rate regimes maintain the genome* and which
let it expand or erode, not a single historical rate.
