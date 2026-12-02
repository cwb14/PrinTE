# The Nextflow pipeline

Runs PrinTE on a laptop, a Slurm cluster, or AWS Batch from the same command, and
scatters a parameter sweep across whatever the executor gives it.

[Back to the README](../README.md)

---

### Try it

You need Nextflow 23.10 or newer (`nextflow -version`). On a cluster, `module avail nextflow`
may list one; if not, or if it is older, put it in an environment of its own:
`mamba create -y -n nextflow -c conda-forge -c bioconda nextflow`, then
`conda activate nextflow` (no `mamba`? see [Install](install.md#2-from-source---if-you-want-to-read-or-change-the-code)).
Then, from any directory:

```bash
export PATH="$PATH:$(dirname "$CONDA_EXE")"    # so the pipeline's own tasks find conda
nextflow run cwb14/PrinTE -profile test,conda
```

That pulls the pipeline from GitHub, so you do not need to clone anything. It runs the
**simulate** path end to end on the bundled test fixtures in a couple of minutes: burn-in,
then two generations, on the machine you launch it from. The first run in a folder also
builds PrinTE's conda environment (about 3 GB, a few minutes) in `work/conda`; to build it
once for every folder, `export NXF_CONDA_CACHEDIR=$SCRATCH/nxf-conda` first. CI runs the same thing on every push as `-profile test,local`, and
runs the **sweep** path end to end on the same fixtures, with LTR-RT tables planted where
annotation would put them.

The examples below use `nextflow run .`, which works when you are inside a clone. Replace
the `.` with `cwb14/PrinTE` to run from anywhere without cloning.

### The two modes

**`--mode simulate`** (the default) runs one parameter set: burn-in, then the generation
loop, then post-processing if you ask for it. Its `--insert_rate`/`--delete_rate` are
PrinTE's variable rates (`-ir`/`-dr`).

```bash
nextflow run . -profile conda \
    --te_lib my_TE.lib --size 135Mb --chr_number 5 \
    --intact_te_percent 21 --generation_end 30000 --step 10000 \
    --insert_rate 1e-6 --delete_rate 4e-6 --outdir results
```

**`--mode sweep`** builds the parameter grid, runs one simulation per combination, scores
the annotated simulations against a reference genome in one table, and draws the contour
maps.

```
BUILD START ─┐
             ├─▶ SIMULATE (× N combos) ─▶ SCORE (all annotated runs, one table) ─▶ CONTOUR
EMIT_GRID  ──┘
```

```bash
nextflow run . -profile singularity,slurm --mode sweep \
    --fasta burnin.fasta --bed burnin.bed --clean_lib lib_clean.fa \
    --generation_end 10000 --step 5000 \
    --ins_start 1e-9 --ins_end 1e-11 --ins_count 5 \
    --del_start 1e-9 --del_end 1e-11 --del_count 5 \
    --ref_tsv real_genome_depth0_clean_ltr.tsv --ref_fasta real_genome.fa \
    --exp_tsv_name gen10000_depth0_clean_ltr.tsv \
    --outdir sweep_results
```

Pipeline parameters are written with underscores. Nextflow reads `--ins-start`, the spelling
`printe-grid` uses, as a different parameter (`insStart`) that the pipeline never looks at, so
the grid would silently keep its defaults.

Each simulation lands in `<outdir>/simulations/insertion_rates_<i>_deletion_rates_<d>_solo_ratio_<s>_length_bias_<k>/`,
named as `printe-grid` names its runs. A sweep runs PrinTE as `printe-grid` does, with fixed
rates per bp per generation (`-F <ins>,<del>`) and `--ex_LTR`, so a folder means the same from
either. `--fasta` and `--bed` go together (give both, or neither to build a burn-in), and
`--mode` takes only `simulate` or `sweep`; anything else stops before any work.

**Scoring needs an LTR-RT table per simulation.** The sweep skips post-processing for
speed, so nothing dates the simulated LTR-RTs for you. Annotate each simulation with the same
tool you benchmarked with (see [Annotating LTR-RTs](ltr-annotation.md)); from a clone,
`scripts/discover_ltr.sh` run in `<outdir>/simulations/` writes `gen<N>_depth0_clean_ltr.tsv`
beside each final genome. Each table must sit in its simulation's folder under the name
`--exp_tsv_name` gives (default `ltr.tsv`). Then run the same command again with `-resume`:
the simulations come from the cache, SCORE scores every simulation that has a table with
`printe-score` into `<outdir>/composite_matrix.tsv` (a run it cannot score gets the worst
score), and CONTOUR draws `<outdir>/contour_plot.pdf`. A simulation without a table is left
out, and with no table at all the sweep finishes, without an error, before SCORE, so there is
no `composite_matrix.tsv`. The score settings are `--dist_metric` (default `rms`),
`--pdist_col` (default `auto`) and `--alphas` (default `0 0 10 1`), as for `printe-score`
([Grid search](grid-search.md)).

### Profiles

Combine one environment profile with one executor profile.

| profile | what it does |
|---|---|
| `conda` | builds an environment from `environment.yml` and runs this pipeline's own PrinTE in it |
| `docker` | uses `ghcr.io/cwb14/printe:1.0.4`, running as your uid so bind-mounted output is not root-owned |
| `singularity` | same image through Apptainer or Singularity, with automounts |
| `local` | runs on the current machine |
| `slurm` | submits jobs, rate-limited to 10/min |
| `awsbatch` | see [AWS Batch](aws-batch.md) |
| `test` | tiny fixtures, capped at 2 cpus |

The image of a version is built when that version is released, so the `docker`,
`singularity` and `awsbatch` profiles work from the v1.0.4 release on; from a checkout of
unreleased code, use `conda`.

Slurm needs a partition, and possibly an account, which are site-specific and so are not
baked in:

```bash
nextflow run . -profile singularity,slurm \
    -process.queue mypartition -process.clusterOptions '-A myaccount'
```

Download the image once on the login node first, into a folder Nextflow reuses. The download
needs about 5 GB of memory, which a small batch job running Nextflow does not have:

```bash
export NXF_SINGULARITY_CACHEDIR=$SCRATCH/nxf-sif
mkdir -p $NXF_SINGULARITY_CACHEDIR
apptainer pull $NXF_SINGULARITY_CACHEDIR/ghcr.io-cwb14-printe-1.0.4.img docker://ghcr.io/cwb14/printe:1.0.4
```

### Resources and retries

Processes carry `process_low`, `process_medium`, or `process_high` labels; the ceilings
live in `nf/conf/base.config`. A task that exits with one of the out-of-memory or interruption
codes listed there is retried up to twice, with two and then three times the label's memory. See
[Troubleshooting](troubleshooting.md#how-much-memory-do-i-need) for what to budget.

The ceilings are generous (`SIMULATE` asks for 16 cores and 64 GB), and a cluster that bills
by memory charges for all of it. Most genomes need far less, about 4 times their size. Lower
the ceilings with a file of your own, passed as `-c my.config`:

```groovy
process {
    withLabel: process_medium { cpus = 4; memory = { 6.GB * task.attempt } }
    withLabel: process_high   { cpus = 4; memory = { 6.GB * task.attempt } }
}
```

`-resume` works as usual. Because `SIMULATE` is keyed on the parameter combination,
adding combinations to a sweep re-runs only the new ones.

Each run writes `pipeline_info/` with a timeline, an execution report, a trace, and the
DAG.

### What this does not replace

`printe-grid` stays the tool for active-learning search. Its loop is iterative -
harvest the finished runs, fit a random-forest surrogate, propose the next batch, relaunch
- and that does not map onto a DAG without leaning on preview features for no benefit to
anyone. Use the Nextflow sweep when you want to cover a fixed grid and the portability
that comes with it; use `printe-grid` when you want the surrogate to spend your
compute for you. See [Grid search](grid-search.md).
