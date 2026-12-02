# Grid search: finding parameters without bias

Finding the insertion and deletion rates that make a simulation match a
target genome, without hand-tuning by eye.

**Runs on** a Linux server or cluster, with or without Slurm. It runs on a Mac too, but a
search runs hundreds of simulations, more than a laptop can finish in reasonable time.

[Back to the README](../README.md)

---

[Ancestor → present](track1-past-to-present.md) and
[Present → future](track2-present-to-future.md) need the same thing: the TE insertion/deletion
rates (and solo-LTR and length-bias settings) that make a simulation match a target. Rather than guess, PrinTE's `grid/` tools
**search the parameter space reproducibly** and score every simulation against a reference.

The search space is four dimensions: **insertion rate × deletion rate × solo ratio (`sr`) ×
length bias (`k`)**. Two ways to cover it:

- **`printe-grid`** (`printe.grid.guided_search`) - *active learning*: round 0 explores with
  Latin-hypercube sampling; later rounds train a random-forest surrogate on the results so far
  and propose the most informative next batch. This converges on the target with far fewer
  simulations, and it is what the published analysis used.
- **`nextflow run . --mode sweep`** - a fixed grid, scattered across whatever executor you
  point it at. Use this when you want to cover a defined space rather than let a surrogate
  choose, or when you want the portability. See [the Nextflow pipeline](nextflow.md).

Both run PrinTE the same way: fixed rates per bp per generation (`-F <ins>,<del>`), with
`--ex_LTR`, so a run folder means the same whichever made it.

**What the grid writes to disk:** every sampled parameter combination becomes its own directory
named `insertion_rates_<x>_deletion_rates_<y>_solo_ratio_<s>_length_bias_<k>/`, each holding that
run's `gen<N>_final.fasta/.bed/.lib`. The re-annotation and scoring steps below iterate over
these directories automatically.

**You will need a cleaned TE library** (`--clean-lib`). PrinTE writes `lib_clean.fa` into the
working directory whenever it processes a `--TE_lib`; reuse that file. To make one from your
library without a long run, build a small throwaway burn-in:

```bash
# Processes my_TE.lib once and writes lib_clean.fa (plus a 1 Mb burn-in you can delete).
printe --burnin_only -sz 1Mb -cn 1 -P 4 -itp 10 -i my_TE.lib
```

That processing adds the `~LTRlen` tags PrinTE needs on LTR-RTs: a library without them (one
only cleaned to ACGT, say) loses its LTR-RTs from the evolving library, and they never leave
solo-LTRs.

### Step 1 - seed and launch the search

```bash
# the bundled ratios file, wherever PrinTE was installed
RATIOS=$(python -m printe.paths ratios_ltr_only.tsv)

python -m printe.grid.guided_search init \
    --samples 100 --seed 7 \
    --ins-start 1e-9 --ins-end 1e-17 --del-start 1e-9 --del-end 1e-17 \
    --sr-start 5 --sr-end 95 --sr-step 5 --k-start 0 --k-end 10 --k-step 1 \
    --ge 5400000 --st 54000 --mut 2e-9 --tstv 2.0 \
    --mxgs 215863286 --mngs 207398060 \
    --bed burnin.bed --fasta burnin.fasta \
    --clean-lib lib_clean.fa --ratios "$RATIOS" \
    --threads 250
```

`--mxgs`/`--mngs` bracket the target genome size in bp (e.g. the real genome's length ±2%). A run
counts as a **hit** only if it finished *and* its final genome is inside that band; the search
prioritizes parameter combinations that give hits. Harvest reads each run's state from its
`pipeline.log` (a stop line means it stopped early, `Pipeline completed` that it finished,
anything else that it is still running or failed) and names every folder it skips and why.
`next` learns from every run so far, finished or stopped early, and needs at least 30 of them,
so give `init` 30 or more `--samples`. PrinTE stops a run early
when its projected final size is confidently outside the bounds, but early projections overshoot: in a
20-iteration Arabidopsis run the projection was 5-8% above the true final size at 15% of the run, 2-3% at
25%, and near zero by 50%. A tight band therefore stops runs that would have finished on target. `init`
gives PrinTE a wider early-stop band, `--mxgs` and `--mngs` widened by `--stop-margin` (default 0.10, i.e.
10% each side; 0 turns it off). The value is saved in `search_state.json`, so `next` and `run_loop` reuse it,
and hits are still judged on the narrow `--mxgs`/`--mngs` band. Set `--ge`/`--st`
so the run spans your branch. Generations are the branch's years divided by the generation
time, so a 5.4-million-year branch at one generation per year is `--ge 5400000`.

`init` writes the launcher into `slurm_grid/` (each round's combinations go in
`slurm_grid/combos_round_<N>.tsv`) and prints the command that starts the round. The search's
seed, given with `--seed` or drawn, is saved in `search_state.json`, so every round can be
repeated. `init` refuses a folder that already holds a `search_state.json`: start each search
in a new folder. **Choose local or SLURM:**

- **Local (default).** `init` wrote `slurm_grid/submit_array.sh`, which runs the round's runs
  on this machine, sharing `--threads` between them and at most `--threads` at a time. Launch
  this round, then hand the whole loop to the orchestrator (run both under `nohup` so they survive logout):

  ```bash
  nohup bash slurm_grid/submit_array.sh > submit.log 2>&1 &
  nohup python -m printe.grid.run_loop --target-hits 200 --max-rounds 500 \
        --samples 100 --explore-frac 0.2 > orchestrator.log 2>&1 &
  ```

  `run_loop` harvests results, proposes the next batch, and launches each round itself - run
  it from the directory containing `search_state.json` (written by `init`). When it stops at
  `--max-rounds`, the last round it launched has been harvested and purged too. It drives the
  local and the SLURM launcher alike. Between rounds it purges the runs' intermediate files
  (`--no-purge` keeps them) but keeps what harvest and `--continue` need: the logs,
  `genome_size_trajectory.tsv`, the final generation of a completed run, every
  `gen<N>_mut.txt` and `gen<N>_cutpaste_debt.tsv`, and `printe_state.tsv`.

  **From the container image** the same steps run inside it. Apptainer only sees the current
  directory (and `$HOME`); add `-B /path` for files elsewhere:

  ```bash
  apptainer exec printe.sif printe-grid init ...
  apptainer exec printe.sif bash slurm_grid/submit_array.sh
  apptainer exec printe.sif printe-grid harvest      # then: printe-grid next
  # or the whole loop:
  apptainer exec printe.sif python -m printe.grid.run_loop --target-hits 200 --max-rounds 500
  ```

- **SLURM.** Add `--scheduler slurm --slurm-partition <p> --slurm-account <account>
  --slurm-cpus 4 --slurm-time 24:00:00` to the `init` command. These are each run's own
  resources, not the round's. Without `--slurm-cpus`, each run asks for `--threads` cores, so
  give a few. Without `--slurm-mem`, `init` sizes memory itself, at 4 times the largest genome a
  run may reach plus 1 GB. `init` prints what each run will request. Give `--slurm-account`
  when you have more than one, or the runs bill Slurm's default. it writes `slurm_grid/submit_array.sbatch`, which
  you submit with `sbatch slurm_grid/submit_array.sbatch`. When the array is larger than the
  cluster accepts at once, it also writes `slurm_grid/submit_chunks.sh`, which submits it in
  chunks, and `init` prints that command instead (the `# chunks=N` line of
  `submit_array.sbatch` records which). Then run the same
  `python -m printe.grid.run_loop` command as above on a login node, where `sbatch` and
  `squeue` work: it submits each round and waits for it (`next` fits its model on at most 4
  threads there). To drive the rounds by hand instead:
  `printe-grid harvest`, `printe-grid next`, then submit what `next` prints.

### Step 2 - re-annotate the simulated genomes

The grid runs skip post-processing for speed, so the simulated genomes are **not** dated
automatically. Annotate each one's LTR-RTs with the **same tool you used to benchmark**
([LTR_peel](ltr-annotation.md)), producing in every simulation directory a
`<genome>_depth0_clean_ltr.tsv` table (a `#` header line; **`seq_id` =
`chrom:start-end#class/superfamily/clade`, age in the column named `p_dist`**, which is what the
scorer reads by name). `scripts/discover_ltr.sh` loops over every simulation directory and runs
LTR_peel (from the image or an installed copy); see its header for the settings. It annotates
only runs whose `pipeline.log` says they completed, and says why it skips the others (stopped
early, or still running or failed). Build the **reference** table the same way on your real
genome.

```bash
# from the folder holding the insertion_rates_* run folders, with ltr_peel.sif beside it
LTR_PEEL_SIF=ltr_peel.sif THREADS=8 bash /path/to/PrinTE/scripts/discover_ltr.sh
```

With PrinTE's container and no clone, fetch the script and the proteins it gives LTR_peel
first:

```bash
curl -LO https://raw.githubusercontent.com/cwb14/PrinTE/v1.0.4/scripts/discover_ltr.sh
apptainer exec printe.sif cat "$(apptainer exec printe.sif python -m printe.paths TAIR10.pep.fa.gz)" > TAIR10.pep.fa.gz
LTR_PEEL_SIF=ltr_peel.sif PROTEINS=TAIR10.pep.fa.gz THREADS=8 bash discover_ltr.sh
```

### Step 3 - score and visualize

```bash
printe-score \
    --ref-tsv real_genome_depth0_clean_ltr.tsv --ref-fasta real_genome.fa.fai \
    --gen-prefix gen5400000_final.fasta \
    --exp-tsv-name gen5400000_depth0_clean_ltr.tsv \
    --dist-metric rms --alphas 0 0 10 1 --pdist-col p_dist \
    --output composite_matrix.tsv --threads 64

# Best-fitting parameters = the row with the lowest Composite (column 20).
(head -1 composite_matrix.tsv; tail -n +2 composite_matrix.tsv | sort -t$'\t' -k20,20g) | head

# Visualize how each parameter affects the fit (rates on log axes).
python -m printe.grid.contour_plot --input composite_matrix.tsv --log_params
```

`printe-score` is `python -m printe.grid.build_composite_matrix`.

- **`real_genome.fa.fai` / `real_genome_depth0_clean_ltr.tsv`** are the index of your real target
  assembly (`samtools faidx real_genome.fa`; a plain FASTA also works, and `--gen-prefix` can be
  a `.fai` too) and *its* LTR-RT table, produced by the **same** re-annotation command as the simulations (so the columns match).
- **`--gen-prefix`** must equal the FASTA filename inside each simulation directory;
  **`--exp-tsv-name`** is the basename of the per-simulation LTR TSV inside each directory.
  Without it, `printe-score` looks for what `scripts/discover_ltr.sh` writes,
  `<prefix>_depth0_clean_ltr.tsv`, where the prefix is the genome's name without
  `_final.fasta` (e.g. `gen5400000_depth0_clean_ltr.tsv`). Pass it for any other name.
- **Reading the winner:** the first four columns of the top row are your best-fit
  `insertion_rate`, `deletion_rate`, `solo_ratio`, `length_bias`. `--alphas` weights the four
  distance terms in the order LTR-RT count, LTR-RT bp, age distribution, genome size; `0 0 10 1`
  ignores count and bp, weights the age distribution ×10 and genome size ×1. `--pdist-col p_dist`
  names the age column; a table without the header is refused rather than guessed.
- **Runs without a score of their own** (stopped early or not finished, no LTR-RT table, or a
  table without LTR-RT ages) get the worst score, the highest Composite of the scored runs + 0.1, and
  `printe-score` lists them by reason on stderr; their `exp_genome_size` is 0. If no run can be
  scored, it writes nothing and stops.
- **Annotation is the slow part.** `discover_ltr.sh` annotates one genome after another; LTR_peel
  took about 9 minutes per 6 Mb genome on 8 cores, and about 25 minutes per 50–77 Mb genome.

**The age term.** The age distance compares the run's and the reference's LTR-RT ages
(p-distances) on a scale set by the reference alone, so every run of a search is measured on
the same scale. `--dist-metric` (default `rms`) picks the distance: `rms` is the
root-mean-square difference between the two samples' shares of ages in 50 equal-width bins
over the reference's age range, plus one bin below and one above it, scaled to run from 0
(identical) to 1 (all ages of each sample in a different single bin); `wasserstein` is the
Wasserstein distance divided by the reference's age range; `ks` is the Kolmogorov-Smirnov
statistic. A reference with fewer than two distinct ages is refused. This departs from the
paper's Methods, which binned over the joint age range of the reference and the run, so a
run's own oldest and youngest ages rescaled the bins it was compared in. Here the reference
alone fixes the bins and the scale, the same for every run.

`contour_plot` writes pairwise contour maps of the Composite score (`contour_plot.pdf`) and
prints a sensitivity report: each parameter's range, its range over the best 5% of runs (a
description of those runs, not a confidence interval), and a cross-validated random-forest
estimate of how much each parameter matters, which needs at least 30 scored runs.
`printe-grid map`, run in the search folder, draws each run's `direction` (too large, too small
or in the band) over insertion × deletion rate, in `direction_map.pdf`. Between
sampled settings the colour is filled in from the nearest runs, so trust the regions where
the runs lie, marked on the map.

---
