## Grid search: finding parameters without bias

Finding the insertion and deletion rates that make a simulation match a
target genome, without hand-tuning by eye.

[Back to the README](../README.md)

---

Both tracks need the same thing: the TE insertion/deletion rates (and solo-LTR and length-bias
settings) that make a simulation match a target. Rather than guess, PrinTE's `grid/` tools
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

**What the grid writes to disk:** every sampled parameter combination becomes its own directory
named `insertion_rates_<x>_deletion_rates_<y>_solo_ratio_<s>_length_bias_<k>/`, each holding that
run's `gen<N>_final.fasta/.bed/.lib`. The re-annotation and scoring steps below iterate over
these directories automatically.

**You will need a cleaned TE library** (`--clean-lib`). PrinTE writes `lib_clean.fa` into the
working directory whenever it processes a `--TE_lib`; reuse that file. To build one directly:

```bash
# Clean a TE library to pure ACGT and pre-process it once; reuse as --clean-lib / -cl.
zcat data/maize_rice_arab_curated_TE.lib.gz \
  | python -m printe.util.fix_non_ATGC - > lib_clean.fa
```

### Step 1 - seed and launch the search

```bash
# the bundled ratios file, wherever PrinTE was installed
RATIOS=$(python -m printe.paths ratios_ltr_only.tsv)

python -m printe.grid.guided_search init \
    --samples 100 --seed 7 \
    --ins-start 1e-9 --ins-end 1e-17 --del-start 1e-9 --del-end 1e-17 \
    --sr-start 5 --sr-end 95 --sr-step 5 --k-start 0 --k-end 10 --k-step 1 \
    --printe-script ./PrinTE.sh \
    --ge 5400000 --st 54000 --mut 2e-9 --tstv 2.0 \
    --mxgs 215863286 --mngs 207398060 \
    --bed burnin.bed --fasta burnin.fasta \
    --clean-lib lib_clean.fa --ratios "$RATIOS" \
    --threads 250
```

`--mxgs`/`--mngs` bracket the target genome size in bp (e.g. the real genome's length ±2%). A run
counts as a **hit** only if it finished *and* its final genome is inside that band; the search
prioritizes parameter combinations that give hits. `next` learns from every run so far, finished or
stopped early, and needs at least 30 of them, so give `init` 30 or more `--samples`. PrinTE stops a run early
when its projected final size is confidently outside the bounds, but early projections overshoot: in a
20-iteration Arabidopsis run the projection was 5-8% above the true final size at 15% of the run, 2-3% at
25%, and near zero by 50%. A tight band therefore stops runs that would have finished on target. `init`
gives PrinTE a wider early-stop band, `--mxgs` and `--mngs` widened by `--stop-margin` (default 0.10, i.e.
10% each side; 0 turns it off). The value is saved in `search_state.json`, so `next` and `run_loop` reuse it,
and hits are still judged on the narrow `--mxgs`/`--mngs` band. Set `--ge`/`--st`
so the run spans your branch (a 5.4-My branch at 100-yr generations is `--ge 5400000`).

`init` writes the launcher into `slurm_grid/`. **Choose local or SLURM:**

- **Local (default).** `init` wrote `slurm_grid/submit_array.sh`. Launch this round, then hand the
  whole loop to the orchestrator (run both under `nohup` so they survive logout):

  ```bash
  nohup bash slurm_grid/submit_array.sh > submit.log 2>&1 &
  nohup python -m printe.grid.run_loop --target-hits 200 --max-rounds 500 \
        --samples 100 --explore-frac 0.2 > orchestrator.log 2>&1 &
  ```

  `run_loop.py` harvests results, proposes the next batch, and re-launches each round itself -
  run it from the directory containing `search_state.json` (written by `init`). It only drives
  the **local** launcher.

  **From the container image** the same steps run inside it. Apptainer only sees the current
  directory (and `$HOME`); add `-B /path` for files elsewhere:

  ```bash
  apptainer exec printe.sif printe-grid init ... --printe-script /opt/printe/PrinTE.sh
  apptainer exec printe.sif bash slurm_grid/submit_array.sh
  apptainer exec printe.sif printe-grid harvest      # then: printe-grid next
  # or the whole loop:
  apptainer exec printe.sif python -m printe.grid.run_loop --target-hits 200 --max-rounds 500
  ```

- **SLURM.** Add `--scheduler slurm --slurm-partition <p> --slurm-cpus 48 --slurm-mem 120G
  --slurm-time 24:00:00` to the `init` command; it writes `slurm_grid/submit_array.sbatch`, which
  you submit with `sbatch slurm_grid/submit_array.sbatch`. On SLURM, drive the rounds manually
  (`guided_search.py harvest` → `next` → `sbatch`) rather than with `run_loop.py`.

### Step 2 - re-annotate the simulated genomes

The grid runs skip post-processing for speed, so the simulated genomes are **not** dated
automatically. Annotate each one's LTR-RTs with the **same tool you used to benchmark**
([LTRquest](#annotating-ltr-rts-and-building-a-species-specific-library)), producing in every
simulation directory a `<genome>_depth0_clean_ltr.tsv` table (a `#` header line; **`seq_id` =
`chrom:start-end`, age in the column named `p_dist`**, which is what the scorer reads by name).
`scripts/discover_ltr.sh` loops over every simulation directory and runs LTRquest (from the image
or an installed copy); see its header for the settings. Build the **reference** table the same way on your real genome.

### Step 3 - score and visualize

```bash
python -m printe.grid.build_composite_matrix \
    --ref-tsv real_genome_depth0_clean_ltr.tsv --ref-fasta real_genome.fa.fai \
    --gen-prefix gen5400000_final.fasta \
    --exp-tsv-name gen5400000_depth0_clean_ltr.tsv \
    --dist-metric rms --alphas 0 0 10 1 --pdist-col p_dist \
    --output composite_matrix.tsv --threads 64

# Best-fitting parameters = the row with the lowest Composite (column 20).
(head -1 composite_matrix.tsv; tail -n +2 composite_matrix.tsv | sort -t$'\t' -k20,20n) | head

# Visualize how each parameter affects the fit.
python -m printe.grid.contour_plot --input composite_matrix.tsv
```

- **`real_genome.fa.fai` / `real_genome_depth0_clean_ltr.tsv`** are the index of your real target
  assembly (`samtools faidx real_genome.fa`; a plain FASTA also works, and `--gen-prefix` can be
  a `.fai` too) and *its* LTR-RT table, produced by the **same** re-annotation command as the simulations (so the columns match).
- **`--gen-prefix`** must equal the FASTA filename inside each simulation directory;
  **`--exp-tsv-name`** is the basename of the per-simulation LTR TSV inside each directory. Always
  pass it: `scripts/discover_ltr.sh` writes `<prefix>_depth0_clean_ltr.tsv`, where the prefix is
  the genome's name without `_final.fasta`, e.g. `gen5400000_depth0_clean_ltr.tsv`.
- **Reading the winner:** the first four columns of the top row are your best-fit
  `insertion_rate`, `deletion_rate`, `solo_ratio`, `length_bias`. `--alphas` weights the four
  distance terms in the order LTR-RT count, LTR-RT bp, age distribution, genome size; `0 0 10 1`
  ignores count and bp, weights the age distribution ×10 and genome size ×1. `--pdist-col p_dist`
  names the age column; a table without the header is refused rather than guessed.

`contour_plot.py` writes pairwise contour maps of the Composite score and prints a sensitivity
report (parameter ranges, correlations, and confidence intervals for the optimum).

---
