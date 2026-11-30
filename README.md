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
plant-genome-scale data, on a laptop or a cluster.

New here? The [Arabidopsis tutorial](examples/arabidopsis/) runs the paper's analysis from
start to finish in an afternoon.

```
                 Present
Ancestor        ╭─▶▬▶─▶▬▶─▶▬◀─▶─▶▬▶─▶▬▶─▶▬▶  Expansion
─▶▬▶──▶▬◀──▶▬▶──┤ ⟶ forward time
                ╰─▶▬▶──▶▬▶──                 Contraction

▶▬▶ LTR-RT · ▶▬◀ DNA transposon (TIR) · ▶ solo-LTR · ── DNA
```

## What do you want to do?

Pick your goal. Each guide starts with what you get, what you need and how long it takes.

| I want to... | Go to | You need | Time |
|---|---|---|---|
| **Estimate past TE activity in my clade**, as in the paper: rebuild the common ancestor of my species, evolve it to a living species, and find the TE insertion and deletion rates that fit | [**Ancestor → present**](docs/track1-past-to-present.md) | genome assemblies of several related species, and a dated tree | tutorial: 2.5 h on 16 cores; your own clade: days on a server |
| **Benchmark my TE annotation tool** on a genome where every TE position is known | [**Benchmark an annotator**](docs/benchmarking.md) | your tool | 1 min to simulate, plus your tool's own run time |
| **Project a present-day genome into the future**, and ask which TE rates keep it stable | [**Present → future**](docs/track2-present-to-future.md) | one genome, rebuilt as a digital replica by PrinTE or [TEgenomeSimulator](https://github.com/Plant-Food-Research-Open/TEgenomeSimulator) | a grid search: hours to days on a server |
| **Run my own simulation**: fixed or variable rates, my own genome or TE library | [**Run your own simulation**](docs/simulator.md) | nothing; defaults ship with PrinTE | seconds to minutes |

> **Good to know.** PrinTE simulates every TE class, but its fitting and scoring follow LTR
> retrotransposons (LTR-RTs), the main drivers of plant genome size. Its answers are only as
> good as your LTR-RT annotation, so check your annotator first: the
> [Ancestor → present](docs/track1-past-to-present.md) guide does this for you, and
> [Benchmark an annotator](docs/benchmarking.md) shows how to do it for any tool.

## Install

On a Linux server or cluster with [Apptainer](https://apptainer.org) (check with
`apptainer --version`), download the container image, a single file that holds PrinTE and
everything it needs:

```bash
apptainer pull printe.sif docker://ghcr.io/cwb14/printe:1.0.4
./printe.sif --version
```

You should see `PrinTE 1.0.4`. Wherever these pages say `printe`, type `./printe.sif`.

<details>
<summary><b>On macOS, or to read and change the code:</b> install from source</summary>

```bash
git clone https://github.com/cwb14/PrinTE.git
cd PrinTE
mamba env create -f environment.yml
conda activate PrinTE
pip install -e .

printe --version
```

Run `conda activate PrinTE` in every new terminal.

</details>

Nextflow, a shortcut that lets you type `printe` instead of `./printe.sif`, and the systems
we test on: [Install](docs/install.md). PrinTE runs on Linux and macOS, from a laptop (2 GB
of memory) to a cluster. Budget about four times your genome's size in memory
([details](docs/troubleshooting.md#how-much-memory-do-i-need)).

## Check that it works

In an empty folder (with the container, type the image's path, such as `../printe.sif`, in
place of `printe`):

```bash
printe --burnin_only -sz 100Mb -cn 1 -P 4 -itp 10
```

This builds a 100 Mb test genome: one chromosome, 4% genes, 10% intact TEs. It takes under a
minute (16 s on a 2023 MacBook Pro, 600 MB of memory) and writes three files: `burnin.fasta`
(the genome), `burnin.bed` (where every gene and TE is) and `burnin.stat`, which starts with

```
The burn-in genome is 100002225bp in length with 2732 genes (4.00%) and 3588 TEs (10.01%).
```

Run `printe` alone for a short menu of options, or `printe -h` for all of them.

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

## License

PrinTE is free software under the GNU General Public License, version 3 or any later version
(GPL-3.0-or-later); see [LICENSE](LICENSE).
