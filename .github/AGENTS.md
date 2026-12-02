# PrinTE: notes for AI assistants

These notes are for coding assistants helping someone run PrinTE. The human docs start at
`README.md`; paths below are relative to the repository root. Everything here was checked by
running PrinTE 1.0.4.

## Which guide fits the user's goal

| Goal | Guide | Needs |
|---|---|---|
| Fit TE insertion and deletion rates for a clade, as in the paper (ancestor → present) | `docs/track1-past-to-present.md`, template `examples/arabidopsis/` | Linux + Apptainer, 16+ cores, ~10 GB memory, ~12 GB disk; the tutorial takes ~2.5 h |
| Benchmark a TE annotation tool on a genome with known TE positions | `docs/benchmarking.md` | any OS; ~1 min to simulate |
| Project a present-day genome forward | `docs/track2-present-to-future.md` | a digital replica of the genome, built by PrinTE (LTR_peel table → `printe-track1 burnin-args --genome`) or by TEgenomeSimulator (as in the paper); a server; a grid search takes hours to days |
| A custom simulation | `docs/simulator.md` | any OS; seconds to minutes |

For the clade fit, the user supplies: genome FASTAs and a dated tree (tip names = file
names), the two tips whose ancestor is rebuilt, the target species, generation time, mutation
rate, the target's CDS % and TE-fragment %, and a protein FASTA. Settings go in
`examples/arabidopsis/config.sh`. The bundled CDS holds 28.6 Mb, so an ancestor whose size ×
CDS % exceeds that gets fewer genes than asked (a `Using all available CDS` warning).
`config.sh` has no CDS setting: a larger CDS FASTA goes in as `-c <file>` on the `printe`
line of `steps/06_burnin.sh`.

## Running it

- Container: `./printe.sif <options>` runs `printe`; `./printe.sif printe-grid ...` (or
  `apptainer exec printe.sif printe-grid ...`) runs another tool (also `printe-score`,
  `printe-benchmark`, `printe-track1`, `python`, `Rscript`). The image sees the current folder
  and `$HOME`; `apptainer exec -B /path ...` for other folders. A grid round started from
  the image must be launched through it (`printe-grid init` prints that command).
- Clusters: the login node only for checks; runs as Slurm jobs (`docs/install.md#on-a-cluster`
  has a template). LTR_peel needs ~9 GB of memory.
- No published image for the checkout's version (unreleased code; `apptainer pull` says
  `manifest unknown`): `make apptainer` builds it from the checkout without root. The
  tutorial's Step 0 does this itself. The release file of our full results is missing too
  until the release: Step 10 then scores the user's own search alone, which is expected.
- Source: `mamba env create -f environment.yml && conda activate PrinTE && pip install -e .`.
  The first evolution run builds `ltr_mutator` with the environment's compiler and OpenMP
  (Homebrew's libomp is used only outside the conda environment); `--burnin_only` does not.
- A run writes into the working directory: one new, empty folder per run.
- A read-only checkout: `PRINTE_CACHE=<writable folder>` moves the `ltr_mutator` build and
  the Kmer2LTR clone there.
- `printe -h` lists every option; `printe` alone prints a short menu.

## Success and failure

- Success: exit 0, and `pipeline.log` contains `Pipeline completed at`. The run then writes
  its summary tables and plots, prints the counts at the start and the end, and ends with
  `Summary written at` (with `--postproc`, with `Post-processing completed at`; with
  `--no_postproc` it stops at `Pipeline completed at`). A `--burnin_only` run ends with
  `Burn-in complete` instead.
- The terminal shows each phase, each generation and the result. Each step's command and
  output are in `pipeline.log`, or on the terminal with `--verbose`.
- A command-line mistake (a bad value, an option missing its value, a missing input file)
  stops before any file is touched, with an `Error:` line on the terminal.
- A failure during the run prints `Error running <module>.py (exit N):` on the terminal with
  the step's last error lines; the full cause is near the end of `pipeline.error`. On a
  successful run that file holds only banners, warnings and notes.
- An interrupted run (Ctrl-C, SIGTERM, SIGHUP) exits 130 and prints, on the terminal and at
  the end of both logs, a line holding `To pick up where it stopped, ...`: usually the same
  command with `--continue` added (identical result to an uninterrupted run), or, if the
  burn-in had not finished, the same command again without it.

## Rates and sizes

- `-F INS,DEL`: fixed rates per bp per generation. Expected events per step = rate × genome
  bp × `-st`; 1e-9 on 100 Mb gives ~1,000 insertions per 10,000 generations. The
  `TE_inserts` column of `pipeline.report` also counts cut-and-paste TEs that moved, so it
  runs somewhat higher.
- `-ir`, `-dr`, `-br`: variable rates, per intact copy-and-paste TE, per unit of
  disrupted-gene weight, per TE of the starting genome. Births (`-br`) happen only with
  variable rates.
- Equal insertion and deletion rates do not hold genome size steady: an insertion adds a whole
  element from the library, while a deletion removes one TE row of any kind, fragments
  included, mildly favouring long ones (`-k`, default 1, against the library's 95th-percentile
  length), and an excised LTR-RT leaves a solo-LTR 95% of the time (`-sr`).
  `printe -sz 50Mb -cn 1 -P 4 -itp 10 -F 5e-10,5e-10 -ge 50000 -st 10000` grew 3.3%.
- The defaults (`-sz 400Mb`, `-ir 1e-8`, `-dr 1e-7`) give almost no events in short runs
  (10 insertions in 20,000 generations).
- `-sz` takes a kb, Mb or Gb suffix. `-ge` must be a multiple of `-st`. On a small genome,
  give `-P`: without it every bundled CDS (28.6 Mb) is inserted.
- The paper's `-TiTv 10` is `-TsTv 10` in `printe -h`; both spellings work. The paper's
  default `--k 10` is on an older scale: the default is now `-k 1`, and k values fitted in the
  paper do not carry over.

## Time and memory (Apple M2 Pro)

- Burn-in of 100 Mb: ~18 s, 0.6 GB. A 50 Mb genome over five 10,000-generation steps: ~40 s.
- A cluster login node that caps each user's cores (2 on the one tested) is several times
  slower: the README check took about 2 min there, and several runs at once share that cap.
- The bundled TE library is processed in seconds, because its alignments ship with PrinTE.
  A library of the user's own (`-i`) is aligned in every fresh run, which takes a minute or
  more. `--continue` uses the run's `lib_clean.fa` again, and `-cl lib_clean.fa` skips the
  step in another run.
- `--postproc` dates LTR-RTs with Kmer2LTR and takes far longer than the simulation: ~14 min
  per ~1,900 intact LTR-RTs on 8 threads (37 min for two genomes of ~3,800 on 10 threads),
  for the starting genome and the last generation (`-pgs`). It can be added later with
  `--continue --postproc` and the same `-ge`. The first `--postproc` from source clones
  Kmer2LTR, so it needs internet.

## Resuming

`--continue` with a larger `-ge` extends a run, run from that run's folder (elsewhere it stops:
"there is no PrinTE run in this folder"); give the run's `-st` and its `-s` if one was set. Options left out keep the run's values (library, ratios, rates, mutation and deletion
settings, from `printe_state.tsv`); options given change the steps that follow.
`pipeline.log` lists the settings kept and changed.

## Outputs

- `gen<N>_final.fasta` and `gen<N>_final.bed` per step, `gen<N>_final.lib` for the last one.
  BED column 7 is an element ID, `e<G>.<K>`, shared by the pieces of one element (G: the
  generation that inserted it, 0 for the starting genome).
- `pipeline.report`: insertions and deletions per step.
- Intact, solo-LTR and fragment counts of genes and TEs, for the starting genome and every
  step: `stat_overall.tsv`, and `stat_intact.tsv` and `stat_frag.tsv` by superfamily. Every
  run writes them at its end, with plots (`genome_size_plot.pdf`, `percent_TE.pdf`,
  `solo_intact.pdf` and others), except with `--no_postproc`, which `printe-grid` passes.
  For a run without them:
  `python -m printe.util.stats_report --bed burnin.bed gen<N>_final.bed --out_prefix stat`.
  Genome size is the summed sequence length of `gen<N>_final.fasta`; `burnin.stat` gives the
  starting size.
- Benchmark: `printe-benchmark -pass_scn calls.pass -bed truth.bed --printe-intact -r 0.9`.
  PASS lines are `chr:start..end`, 1-based; `docs/benchmarking.md` has GFF3 and BED
  converters. F1 of about 0.9 or more is the usable bar.

## macOS

`zcat file.gz` fails on macOS; `gzip -dc file.gz` works everywhere.

## Working on PrinTE's code

`CONTRIBUTING.md`: `pip install -e '.[dev]'`, `make ltr-mutator`, `make lint` (ruff and
shellcheck), `make test-fast` (seconds), `make test` (adds end-to-end runs, minutes).
