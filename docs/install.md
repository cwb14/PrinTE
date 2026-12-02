# Install PrinTE

Three ways to install PrinTE, and the systems it runs on.

[Back to the README](../README.md)

---

## Which route?

| your situation | route |
|---|---|
| a Linux server or cluster with Apptainer | [1. Container](#1-container---least-trouble-on-a-shared-cluster) |
| a Mac, Linux without Apptainer, or you want to read or change the code | [2. From source](#2-from-source---if-you-want-to-read-or-change-the-code) |
| many parameter sets, on a cluster or on AWS | [3. Nextflow](#3-nextflow---if-you-want-to-run-many-parameter-sets-or-use-a-cluster) |

Pick **one** of the three routes below and paste its block. Each ends with a check, so you
know it worked before you go any further. None of them needs root.

## 1. Container - least trouble on a shared cluster

Nothing to compile and nothing to resolve. Most HPC systems already have Apptainer: check
with `apptainer --version`. If that fails, try `module load apptainer`; if your cluster has
none, install it into your own space (Linux only, no admin rights):
`mamba create -y -n apptainer -c conda-forge apptainer && conda activate apptainer`.

The download needs about 5 GB of memory, so run it on the login node rather than in a small
batch job. If your home folder is small, first move Apptainer's download cache:
`export APPTAINER_CACHEDIR=$SCRATCH/.apptainer` (or your cluster's equivalent of `$SCRATCH`).

```bash
apptainer pull printe.sif docker://ghcr.io/cwb14/printe:1.0.4

./printe.sif --version
```

You should see `PrinTE 1.0.4`. **The image is the
program** - run it as `./printe.sif` followed by the usual options. `ls` shows you the whole
of PrinTE, and `rm printe.sif` removes it; Apptainer also keeps a download cache in your home
directory, which `apptainer cache clean` empties. Apptainer makes your current directory
visible inside the image, so results land where you ran the command.

In the guides, wherever you see `printe`, type `./printe.sif` instead (or the full
path to it, if you are working in a different directory). Put it in front of PrinTE's other
commands too: `./printe.sif printe-benchmark ...` (likewise `printe-grid`, `printe-score`,
`printe-track1`, `python -m printe...` and `Rscript`). Some guides write this as
`apptainer exec printe.sif printe-benchmark ...`, which is the same; that form also takes
`-B /path` to show the image a folder outside your current one and `$HOME`.

<details>
<summary><b>Optional:</b> type <code>printe</code> from anywhere instead of <code>./printe.sif</code></summary>

Apart from Apptainer's cache, this is the only step in these instructions that changes
anything outside the current folder. It writes one small launcher and adds one line to
`~/.bashrc`. Re-running it is
harmless, and the last line tells you how to undo it.

```bash
mkdir -p ~/.local/bin
printf '#!/bin/bash\nexec "%s/printe.sif" "$@"\n' "$PWD" > ~/.local/bin/printe
chmod +x ~/.local/bin/printe
grep -qxF 'export PATH="$HOME/.local/bin:$PATH"' ~/.bashrc \
  || echo 'export PATH="$HOME/.local/bin:$PATH"' >> ~/.bashrc
export PATH="$HOME/.local/bin:$PATH"

printe --version        # to undo later:  rm ~/.local/bin/printe
```

The launcher points at that exact `printe.sif`, so do not move the image afterwards. If
you later install PrinTE from source as well, delete this launcher first - it sits ahead
of your conda environment on `PATH` and would shadow the other copy.

</details>

## 2. From source - if you want to read or change the code

This route needs `mamba` (or `conda`). No `mamba` yet? On a cluster, try
`module load conda` (`module avail conda` lists what yours has). Elsewhere, install
[Miniforge](https://conda-forge.org/download/): one installer, no admin rights, then open a
new terminal. The environment takes 2 to 15 minutes to build and about 3 GB of disk, plus a
download cache of up to 5 GB that `conda clean -a -y` empties afterwards.

```bash
git clone --depth 1 https://github.com/cwb14/PrinTE.git
cd PrinTE
mamba env create -f environment.yml
conda activate PrinTE
pip install -e .

printe --version
```

You should see `PrinTE 1.0.4`. The `pip install -e .` line is the one that puts `printe`
on your PATH - without it the commands in the guides will not run. You can also call
`bash PrinTE.sh` from inside the clone instead; it is the same program.

Remember to `conda activate PrinTE` in every new terminal (after `module load conda`, if that
is how you got conda).

If `printe --version` fails with `'run-singularity': No such file or directory`, you have a
leftover launcher from route 1 shadowing this install. Run `command -v printe` to confirm,
then `rm ~/.local/bin/printe`.

## 3. Nextflow - if you want to run many parameter sets, or use a cluster

```bash
mamba create -y -n nextflow -c conda-forge -c bioconda nextflow    # needs Nextflow 23.10 or newer
conda activate nextflow
export PATH="$PATH:$(dirname "$CONDA_EXE")"    # so the pipeline's own tasks find conda

nextflow run cwb14/PrinTE -profile test,conda
```

That downloads the pipeline from GitHub and runs a small test simulation, so you do not
need to clone anything. See [the Nextflow pipeline](nextflow.md) for real runs.

## On a cluster

The login node, where you land when you connect, is for small things such as the README's
check. Run anything longer as a batch job, so it gets its own cores and keeps running after
you log out. With Slurm, save this as `run_printe.sh` next to `printe.sif`, change the
`printe` line to your run, and submit it with `sbatch run_printe.sh`:

```bash
#!/bin/bash
#SBATCH --job-name=printe
#SBATCH --cpus-per-task=8          # the same number as -t below
#SBATCH --mem=4G                   # about 4 x genome size, plus 1 GB
#SBATCH --time=4:00:00
##SBATCH --account=YOUR_ACCOUNT    # remove one '#' if your cluster asks for these
##SBATCH --partition=YOUR_PARTITION
# from source: type printe in place of ../printe.sif, and run sbatch after conda activate PrinTE
mkdir -p my_run && cd my_run
../printe.sif -sz 135Mb -cn 5 -P 20 -itp 21 -ir 1e-6 -dr 4e-6 -ge 30000 -st 10000 -t 8
```

`squeue -u $USER` shows whether it is waiting or running; what it prints goes to
`slurm-<job number>.out`.

## Not available yet

`pip install printe` and `mamba install -c bioconda printe` do **not** work yet - the
package is not on PyPI and the bioconda recipe in `conda/` has not been submitted. Use one
of the three routes above.

## Extras, only if you need them

The R scripts in `R/` (the ancestral reconstruction of
[Ancestor → present](track1-past-to-present.md), and the R plotters) run in the same `PrinTE`
environment, and the container has them in `/opt/printe/R`. Ancestor → present also needs an
LTR-RT discovery tool ([LTR_peel](ltr-annotation.md)), which its tutorial downloads for you.
[Present → future](track2-present-to-future.md) also needs
[TEgenomeSimulator](https://github.com/Plant-Food-Research-Open/TEgenomeSimulator).

Post-processing, which is off unless you pass `--postproc`, dates the LTR-RTs with
[Kmer2LTR](https://github.com/cwb14/Kmer2LTR). The container has it built in. From source, the
first `--postproc` run clones it into `PrinTE/Kmer2LTR/`, so that one run needs internet.

## Requirements and supported systems

Supported on **Linux** and **macOS**. Tested on macOS 14.6.1 (Apple M2 Pro, 16 GB RAM),
Ubuntu 22.04.5 LTS (AMD EPYC 7763) and Rocky Linux 8.10 in a 4-core Slurm job (AMD EPYC 7763,
glibc 2.28). Requires ~2 GB RAM minimum; 16 GB+ and 4+ cores are
recommended. A source install needs a network connection once, to clone Kmer2LTR on the first
`--postproc` run; the container needs none. PrinTE compiles its own `ltr_mutator` from
source on first use, with the conda environment's C++ compiler and OpenMP (on macOS, the
compiler also uses Apple's command line tools, which `git` asks to install the first time
you use it), and again whenever that build won't run
or was built from another version of PrinTE (`ltr_mutator -version` must print
`ltr_mutator api 3`). A binary you chose (`PRINTE_MUTATOR`, or an `ltr_mutator` elsewhere on
your `PATH`) is never rebuilt: if it fails that check, the run stops and says how to rebuild it.
