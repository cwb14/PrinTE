# Troubleshooting

Common problems, in roughly the order people hit them.

[Back to the README](../README.md)

---

### A run failed. Where is the error?

`pipeline.error`, in the directory you ran from. On a successful run it holds nothing but
banners (the start banner, and one `=== Resumed at ... ===` banner per `--continue`), warnings,
and notes such as ltr_mutator's "Requested N threads, but only M available"; an error message
or a traceback in it is the actual failure, and names the step that failed. A mistake on the
command line, such as an unknown option or a bad value, is reported on the terminal before any
log is written, so the logs of a run already in the folder are left as they were.
`pipeline.log` has the full transcript including every command PrinTE ran, which is what you
want when a step produced the wrong answer rather than no answer.

```bash
tail -40 pipeline.error
grep 'Running:' pipeline.log | tail -5     # the last command that started
```

### My run was interrupted (Ctrl-C, a closed terminal, a time limit)

Run the same command again, in the same folder, with `--continue` added. PrinTE keeps every
generation it finished and redoes only the step that was cut off, so the result is the same
as a run that was never interrupted. When PrinTE is stopped it says which to do on the
terminal and at the end of `pipeline.error`; a traceback just above that line comes from the
step that was stopped and can be ignored. If the starting genome was not finished, there is
nothing to continue: run the command again without `--continue`.

### `apptainer: command not found`

- **On a Mac:** Apptainer does not run on macOS. Install PrinTE from source
  ([Install](install.md), route 2) to run it on the Mac. The guides that need Apptainer
  ([Ancestor → present](track1-past-to-present.md) and its tutorial) run on a Linux server.
- **On a Linux server or cluster:** load it first (`module load apptainer`; if that fails,
  `module spider apptainer` lists what your cluster has), or install it into your own space
  with `mamba create -y -n apptainer -c conda-forge apptainer && conda activate apptainer`. If it sits in a conda environment that is
  not active, give the tutorial its full path: `APPTAINER=/path/to/apptainer bash run_all.sh`.

### `ERROR: ld.so: object ... from LD_PRELOAD cannot be preloaded ... ignored`

Harmless. Your cluster adds a usage tracker (often XALT) to every program it runs, and that
tracker does not exist inside PrinTE's image; the program runs normally after the line. To
silence it, run `unset LD_PRELOAD` first, or add `--env=LD_PRELOAD=` after `apptainer exec`.
The tutorial does this for you.

### How much memory do I need?

Every genome-touching step loads the whole genome into memory, and the excision step
hands a copy to each worker process. Budget roughly **four times your genome size**:

| genome | comfortable |
|---|---|
| 150 Mb (Arabidopsis-scale) | 4 GB |
| 400 Mb | 8 GB |
| 1 Gb | 8-16 GB |
| 3 Gb (maize-scale) | 16-32 GB |

More threads (`-t`) means more concurrent chromosome copies, so on a memory-tight node
lower `-t` before you lower anything else. Under Nextflow a task killed for lack of memory
is retried up to twice, with two and then three times its label's memory, which covers most
first-attempt out-of-memory failures.

### `printe` runs the wrong PrinTE, or fails with `apptainer`/`run-singularity` not found

You installed PrinTE more than one way. The container route's optional launcher lives in
`~/.local/bin/printe` and that directory sits at the front of your `PATH`, so it wins over
the `printe` that `pip install -e .` puts in your conda environment. Depending on whether
Apptainer is on your `PATH` you will either get an error like

```
/usr/bin/env: 'run-singularity': No such file or directory
```

or, more confusingly, no error at all - just the container's PrinTE rather than the source
copy you meant to run.

Find out which one you are getting:

```bash
command -v printe
```

If that prints `~/.local/bin/printe` and you meant to use the source or conda install,
delete the launcher:

```bash
rm ~/.local/bin/printe
```

If you did mean to use the container, the message means Apptainer is not available in this
shell - load the module that provides it, or install it yourself (Linux only): `mamba create -y -n apptainer -c conda-forge apptainer && conda activate apptainer`.
You can always skip the launcher entirely and run the image directly as
`/full/path/to/printe.sif --burnin_only ...`.

### Building the Apptainer image yourself

Each released version's image is published, so `apptainer pull` (route 1 of
[Install](install.md)) needs no build. To run code that has no published image yet, such as a
checkout newer than the latest release, build the image from the checkout, with no Docker and
no root (about 20 minutes and 3 GB of disk, with network access):

```bash
make apptainer        # writes printe_<version>.sif
```

The tutorial's Step 0 does this by itself when it finds no published image. An unprivileged
build runs under fakeroot; on a host that lists you in `/etc/subuid` but has no `newuidmap`,
it stops with `newuidmap was not found in PATH`. Adding `--ignore-subuid` gets past that, and
Step 0 adds it by itself:

```bash
apptainer build --fakeroot --ignore-subuid printe_1.0.4.sif containers/printe.def
```

### ltr_mutator will not build

PrinTE compiles the point-mutation binary on first use rather than shipping one, so a
clone works on any libc. It needs a C++17 compiler with OpenMP.

PrinTE's conda environment holds both (on macOS, its compiler still needs Apple's command
line tools, which `git` asks to install the first time you use it). Build it by hand to see
the error:

```bash
conda activate PrinTE
make -C /path/to/PrinTE ltr-mutator      # the folder you cloned
```

Outside the conda environment, install a compiler (`mamba install cxx-compiler` on Linux, no
root needed) and, on macOS, OpenMP from Homebrew (`brew install libomp`).

If you already have a binary somewhere, point at it and skip the build:

```bash
export PRINTE_MUTATOR=/path/to/ltr_mutator
```

PrinTE uses `PRINTE_MUTATOR` if set, else an `ltr_mutator` on your `PATH`, else its own
`bin/ltr_mutator`, and checks it first: it must run, and `ltr_mutator -version` must print
`ltr_mutator api 3`. PrinTE rebuilds only its own build, `bin/ltr_mutator` in the PrinTE
directory (or in `PRINTE_CACHE`), also when it finds that build on your `PATH`, as under
Nextflow. A binary you chose that fails the check stops the run with one line saying why;
rebuild it from this PrinTE with `make ltr-mutator MUTATOR=/path/to/ltr_mutator`, or unset
`PRINTE_MUTATOR` so PrinTE builds its own (for one elsewhere on your `PATH`, point
`PRINTE_MUTATOR` at a binary that passes).

### Where does PrinTE put what it builds or downloads?

In its own directory, never a hidden one: `bin/ltr_mutator`, `Kmer2LTR/`, and
`data/ltr-db.fa.gz` if you run `make fetch-data`. If that directory is read-only, set
`PRINTE_CACHE` to a writable one and PrinTE keeps `bin/` and `Kmer2LTR/` there instead.
The container needs neither: both are built into the image.

### Can I run without network access?

Yes with the container, which has [Kmer2LTR](https://github.com/cwb14/Kmer2LTR) built in.
From source, post-processing clones Kmer2LTR into the PrinTE directory on the first
`--postproc` run to date the LTR-RTs. To stay offline, clone it there yourself beforehand:

```bash
cd PrinTE && git clone -b legacy https://github.com/cwb14/Kmer2LTR.git
```

(or into `$PRINTE_CACHE/Kmer2LTR` if you set that), or leave off `--postproc`, and PrinTE
never fetches it. With `--postproc`, PrinTE checks for Kmer2LTR before it starts simulating,
so a missing network fails straight away rather than after the run.

PrinTE runs Kmer2LTR's original `Kmer2LTR.py`, which lives on its `legacy` branch; `main` is a
rewrite with a different interface. If PrinTE reports that your copy has no `Kmer2LTR.py`, it
is a `main` clone: switch it with the `git checkout` command in the message, or delete it.

### Where are the bundled TE libraries?

Ask PrinTE:

```bash
python -m printe.paths                                # source install
apptainer exec printe.sif python -m printe.paths      # container
```

That lists every bundled file and where it resolves on your system. Anything shown as
`not found` is just not present in the way you installed: the reference libraries come
with a clone and with the container, but a bare `pip install` of the package gets the
code and the small `.tsv` tables only.

If you have the libraries elsewhere, point PrinTE at that directory:

```bash
export PRINTE_DATA=/path/to/your/data
```

`ltr-db.fa.gz` is different again - it is 38 MB and nothing reads it automatically, so it
ships as a release asset rather than in the repository. `make fetch-data` downloads it
into `data/`, next to the other libraries.

### `mamba env create -f env.yml` fails

The file is `environment.yml` now. `env.yml` was removed in 1.0.0.

### Cloning is slow

The repository carries a long history. For a working copy you only need the tip:

```bash
git clone --depth 1 https://github.com/cwb14/PrinTE.git
```

### Do two runs with the same --seed give identical output?

Yes, with the same inputs and the same PrinTE version, at any thread count: every random draw
comes from a stream set by the seed, the step and the chromosome, never by how the work is
split across threads. A run extended with `--continue` gives the same genome as an
uninterrupted run to the same generation. Two things still change the output: the PrinTE
version (1.0.4 draws differently from 1.0.3 for the same seed), and the platform, since the
C++ libraries of Linux and macOS turn the same random numbers into mutations differently.

### Nextflow: "stickied on revision", a version warning, or `conda` not found

PrinTE's pipeline needs Nextflow 23.10 or newer; an older one (a cluster's module, often)
warns that the version does not match and can fail later. Install a current one into its own
environment ([Nextflow](nextflow.md#try-it)). If a run says the project is "stickied on
revision", add `-r main` (or a release, `-r v1.0.4`). If it says `Script compilation failed`,
Nextflow is running an old copy of the pipeline it saved earlier: `nextflow pull cwb14/PrinTE`
updates it.

`-profile conda` failing with `Failed to create Conda environment ... conda: command not
found` means Nextflow's tasks cannot see `conda` (common when it comes from `module load
conda`). After `conda activate nextflow`, run `export PATH="$PATH:$(dirname "$CONDA_EXE")"`
and start again.

### The grid search cannot find sbatch

`printe-grid init --slurm-submit` and `python -m printe.grid.run_loop` submit jobs from
wherever you launch them, so they need the Slurm client commands on PATH, i.e. a login node
rather than inside a compute allocation. On Slurm, `run_loop` checks for `sbatch` and
`squeue` when it starts and says so; `init` fails at submit time. `--scheduler local` runs
everything on the current machine instead.

### A TE family never gets inserted

Check `ratios.tsv` for that family. Lines starting with `#` are comments, and a row whose
weight is not a number of 0 or more stops the run with its file and line. A family with a
weight but no member in the library gets no draws, and `pipeline.error` has a warning naming
it. A family present in your library but absent from `ratios.tsv` gets no weight either, so
the burn-in never places it, and neither do births or fixed-rate runs.
