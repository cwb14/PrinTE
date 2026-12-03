# PrinTE: a forward simulator of transposable-element genome evolution
<!-- Notes for AI assistants helping someone run PrinTE (goal-to-guide routing, rate units,
     run times, how to tell success from failure): .github/AGENTS.md -->

[![CI](https://github.com/cwb14/PrinTE/actions/workflows/ci.yml/badge.svg)](https://github.com/cwb14/PrinTE/actions/workflows/ci.yml)
[![Container](https://img.shields.io/badge/container-ghcr.io-blue)](https://github.com/cwb14/PrinTE/pkgs/container/printe)
[![Nextflow](https://img.shields.io/badge/nextflow-%E2%89%A523.10-brightgreen)](https://www.nextflow.io/)
[![Python](https://img.shields.io/badge/python-3.10%2B-blue)](pyproject.toml)
[![License: GPL-3.0-or-later](https://img.shields.io/badge/License-GPL--3.0--or--later-blue.svg)](LICENSE)

**PrinTE** evolves a genome one generation at a time. It mutates the DNA, inserts new
transposable elements (TEs) and deletes old ones, and it records exactly where every TE is.
Use it to estimate how fast TEs were gained and lost in your clade's past, to test a TE
annotation tool against a known answer, or to project a genome into the future. It handles
plant-genome-scale data, on a laptop or a cluster. Published in
[*Nature Communications* (2026)](https://doi.org/10.1038/s41467-026-78884-0).

New here? [Install it](#install) and [check that it works](#check-that-it-works): a few
minutes, on a Mac or Linux. Then pick your goal below.

![How PrinTE works. a, the simulator builds a genome or reads yours, then mutates it and inserts and deletes TEs generation by generation. b, the search finds the TE rates that turn a rebuilt ancestor into a present-day genome.](docs/img/fig1.png)

*Fig. 1 of the paper.* **a**, the simulator builds a genome or reads yours, then mutates it
and inserts and deletes TEs, generation by generation. **b**, the search finds the TE rates
that turn a rebuilt ancestor into a present-day genome.

## What do you want to do?

Pick your goal. Each guide starts with what you get, what you need, where it runs and how
long it takes.

| I want to... | Go to | Runs on | You need | Time |
|---|---|---|---|---|
| **Estimate past TE activity in my clade**, as in the paper: rebuild the common ancestor of my species, evolve it to a living species, and find the TE insertion and deletion rates that fit | [**Ancestor → present**](docs/track1-past-to-present.md) | a Linux server or cluster with Apptainer | genome assemblies of several related species, and a dated tree | [tutorial](examples/arabidopsis/): 2 h on 16 cores; your own clade: days |
| **Benchmark my TE annotation tool** on a genome where every TE position is known | [**Benchmark an annotator**](docs/benchmarking.md) | Mac or Linux, a laptop is enough (your tool: wherever it runs) | your tool | 1 min to simulate, plus your tool's own run time |
| **Project a present-day genome into the future**, and ask which TE rates keep it stable | [**Present → future**](docs/track2-present-to-future.md) | a Linux server or cluster | one genome, rebuilt as a digital replica by PrinTE or [TEgenomeSimulator](https://github.com/Plant-Food-Research-Open/TEgenomeSimulator) | a grid search: hours to days |
| **Run my own simulation**: fixed or variable rates, my own genome or TE library | [**Run your own simulation**](docs/simulator.md) | Mac or Linux, a laptop is enough | nothing; defaults ship with PrinTE | seconds to minutes; dating LTR-RTs (`--postproc`) adds tens of minutes |

> **Good to know.** PrinTE simulates every TE class, but its fitting and scoring follow LTR
> retrotransposons (LTR-RTs), the main drivers of plant genome size. Its answers are only as
> good as your LTR-RT annotation, so check your annotator first: the
> [Ancestor → present](docs/track1-past-to-present.md) guide does this for you, and
> [Benchmark an annotator](docs/benchmarking.md) shows how to do it for any tool.

## What a result looks like

![The Arabidopsis tutorial's result. a, the dated tree colored by genome size, the rebuilt ancestor circled. b, the ancestor's LTR-RT ages. c, the fit score over insertion and deletion rate. d, LTR-RT ages of the living species and of the best fit. e to h, the settings of the best fit and of the best 5% of runs.](examples/arabidopsis/img/fit.png)

The result of the [Arabidopsis tutorial](examples/arabidopsis/), drawn by its last step as
in the paper's Fig. 7. **a**, five species on a dated tree colored by genome size, with the
rebuilt ancestor circled. **b**, the ancestor's LTR-RT ages. **c**, how closely 1,100
simulations of that ancestor match *Camelina hispida*, over insertion and deletion rate
(lower is closer; star, the best fit). **d**, LTR-RT ages of *C. hispida* and of the best fit.
**e–h**, the settings of the best fit (bar) and of the best 5% of runs (dots).

## Install

**On a Mac, or on Linux without Apptainer**, install with conda: 2 to 15 minutes and 3 GB of
disk. No `mamba` yet? On a cluster, try `module load conda`; elsewhere, install
[Miniforge](https://conda-forge.org/download/) (no admin rights needed) and open a new
terminal.

```bash
git clone --depth 1 https://github.com/cwb14/PrinTE.git
cd PrinTE
mamba env create -f environment.yml
conda activate PrinTE
pip install -e .

printe --version
```

You should see `PrinTE 1.0.4`. Run `conda activate PrinTE` in every new terminal.

**On a Linux server or cluster with [Apptainer](https://apptainer.org)** (check with
`apptainer --version`; if it is missing,
`mamba create -y -n apptainer -c conda-forge apptainer && conda activate apptainer` installs it without admin rights), download the
container image instead, a single file that holds PrinTE and everything it needs:

```bash
apptainer pull printe.sif docker://ghcr.io/cwb14/printe:1.0.4
./printe.sif --version
```

You should see `PrinTE 1.0.4`. Wherever these pages say `printe`, type the image's path
(`./printe.sif` here), and put it in front of PrinTE's other commands:
`./printe.sif printe-benchmark ...`.

On a cluster, run anything longer than the check below as a batch job:
[On a cluster](docs/install.md#on-a-cluster) has a template. Nextflow, a shortcut that lets
you type `printe` instead of `./printe.sif`, and the systems we test on are in
[Install](docs/install.md). Budget about four times your genome's size in memory, and at
least 1 GB ([details](docs/troubleshooting.md#how-much-memory-do-i-need)).

## Check that it works

In a new, empty folder (PrinTE writes its results into the folder you run it from):

```bash
mkdir printe_check && cd printe_check
printe -sz 100Mb -cn 1 -P 4 -itp 10 -F 1e-9,1e-9 -ge 10000 -st 10000
```

With the container, type `../printe.sif` in place of `printe` (the image is in the folder
above).

This builds a 100 Mb test genome (one chromosome, 4% genes, 10% intact TEs), then evolves it
for 10,000 generations. It takes well under a minute on a laptop and about 2 minutes on a
cluster login node, which limits your cores (0.6 GB of memory). The very first run adds up
to a minute to compile a small helper program. It ends with the genes and TEs in the genome
at the start and at the end, and you should see these numbers:

```
=== Summary tables and plots ===
                    generation 0  generation 10000
Intact gene                 2732              2692
Fragmented gene                0                81
Intact TE                   3588              3507
SoloLTR                        0               537
Fragmented TE                  0               197
```

`gen10000_final.fasta` is the evolved genome, and `gen10000_final.bed` says where every gene
and TE in it is. `pipeline.report` counts the TEs inserted and deleted, and the `.pdf` files
plot genome size and TE content through the run
([every file](docs/run-folder.md#what-a-run-writes)). Run `printe` alone for a short menu of
options, or `printe -h` for all of them.

**If something fails**, read `pipeline.error` in the folder you ran from. On a run that worked
it holds only banners, warnings and notes, so an error message there is the real problem. A
mistake on the command line is printed on the terminal instead.
[Troubleshooting](docs/troubleshooting.md) covers the common problems. If you are still stuck,
[open an issue](https://github.com/cwb14/PrinTE/issues) and paste the end of `pipeline.error`.

## All documentation

**Guides, by goal**

| | |
|---|---|
| [Ancestor → present](docs/track1-past-to-present.md) | Fit your clade's TE rates, as in the paper, with the [Arabidopsis tutorial](examples/arabidopsis/) as a template |
| [Benchmark an annotator](docs/benchmarking.md) | Score a TE annotation tool against a genome where every TE is known |
| [Present → future](docs/track2-present-to-future.md) | Project a genome forward and scan for the rates that keep it stable |
| [Run your own simulation](docs/simulator.md) | Recipes, how the simulator works, every option, and the files it writes |

**Reference, for when you need the details**

| | |
|---|---|
| [Install](docs/install.md) | Container, source and Nextflow installs; requirements and tested systems |
| [Ancestor → present, by hand](docs/track1-by-hand.md) | The ancestor → present commands without the tutorial's scripts |
| [Grid search](docs/grid-search.md) | Find the rates that reproduce a target genome, as the paper did |
| [Annotating LTR-RTs](docs/ltr-annotation.md) | Run LTR_peel, and build a TE library from your own species |
| [Custom TE libraries](docs/custom-te-library.md) | Assemble a TE library by hand |
| [The run folder](docs/run-folder.md) | Every file a run writes, `--continue`, and starting from your own genome |
| [Nextflow](docs/nextflow.md) and [AWS Batch](docs/aws-batch.md) | Run many simulations on a cluster or on AWS |
| [Troubleshooting](docs/troubleshooting.md) | Errors, memory, offline runs, the compiler |
| [Manuscript figures](manuscript_figures/) | The paper's figures and the scripts that drew them |
| [Changelog](CHANGELOG.md) | What changed in each version |

## Citation

If you use PrinTE, please cite the paper and the version you used (`printe --version`):

> Benson CW, Chen TH, Thomson SJ, Deng CH, Ou S. PrinTE: a forward simulation framework for
> studying the role of transposable elements in genome expansion and contraction.
> *Nature Communications* 17, 11126 (2026). https://doi.org/10.1038/s41467-026-78884-0

[CITATION.cff](CITATION.cff) holds the same in machine-readable form.

**Coming from the paper?** It used PrinTE 1.0.3, and the option names it writes work here.
One option changed scale: the deletion length bias `--k` now defaults to 1, where the paper's
default was 10, so choose it from
[its description here](docs/simulator.md#solo-ltr-formation-and-deletion-length-bias) and
not from the paper. The [changelog](CHANGELOG.md) lists every change.

## License

PrinTE is free software under the GNU General Public License, version 3 or any later version
(GPL-3.0-or-later); see [LICENSE](LICENSE).
