# Changelog

Notable changes to PrinTE. Format follows [Keep a Changelog](https://keepachangelog.com/).

## [1.0.4] - 2026-12-01

This release fixes the simulator's model and bookkeeping, so a run gives different results
from 1.0.3 for the same seed; see [Results change for existing seeds](#results-change-for-existing-seeds).

### Highlights

- A seed gives the same genome at any `--threads` ([Changed](#changed)).
- An element-ID column in every BED ties the pieces of each element together ([Added](#added)).
- Fixes to births, mutation timing and deletions change results for a given seed ([list](#results-change-for-existing-seeds)).
- `printe-score` compares ages on a scale the reference alone sets; its default distance is `rms` ([Changed](#changed)).
- `--continue` resumes a run exactly where it stopped, from its new `printe_state.tsv` ([Changed](#changed)).
- A `--fasta`/`--bed` start is checked strictly before any work ([Changed](#changed)).
- `printe-benchmark` is about 40 times faster on large inputs ([Changed](#changed)).
- A worked Arabidopsis tutorial, a page on the run folder, and the paper's citation ([Added](#added)).
- The README is a short landing page that sends each reader to a guide for their goal ([Changed](#changed)).
- Common mistakes stop at once with one plain message, and the tutorial builds its own image
  when a version has none published yet ([Changed](#changed)).

### Added

- `printe` accepts the option spellings the paper prints: `-TiTv` (for `-TsTv`), `--tk`,
  `--tmx`, `--mxgs`, `--mngs` and `--st`. They stopped as unknown options.
- Every run ends with summary tables and plots (`stat_*.tsv`, `genome_size_plot.pdf`,
  `percent_TE.pdf` and others) and prints the counts of genes and TEs at the start and the
  end. They came only with `--postproc`, which also dates the LTR-RTs and takes far longer.
  `--no_postproc` leaves them out, as `printe-grid` and the Nextflow sweep do. `--continue` on
  a finished run that has no summary writes it.
- `--verbose` shows every step's command on the terminal.
- `scripts/tutorial_results.py` rebuilds the tutorial's stored results from finished runs
  (`expected`), the file Step 10 downloads (`bundle`) and the tutorial's narrowed ranges
  (`ranges`); CONTRIBUTING.md says when to run it.
- `make check-release` (`scripts/check_release_refs.py`) lists every container image, git tag
  and release file the docs pin and whether it exists; CONTRIBUTING.md has the release
  checklist that uses it.
- Element IDs: a seventh BED column, `e<G>.<K>`, shared by the pieces of one element (G, the
  generation of the step that inserted it, 0 for the starting genome; K, its insertion order on
  its chromosome in that step), so pieces are known exactly, not guessed from names.
  Six-column BEDs are still read.
- `printe_state.tsv` (seed, step, N0, the starting files and size), which `--continue` reads;
  `gen<N>_newte.txt`, the mutation report of step N's new TEs; and the run's provenance atop
  `pipeline.log` (version, command, folder, host, inputs, seeds, `ltr_mutator`, Kmer2LTR commit).
- `gff_to_bed --lib lib_clean.fa` copies each LTR-RT family's `~LTRlen` onto imported LTR-RTs,
  so they can transpose and leave solo-LTRs (it warns without `--lib`); records of only an LTR
  or an internal region (`TE_00000004_INT#LTR/Copia`) get `_FRAG` instead, with one warning.
- `ltr_mutator -version`, which prints `ltr_mutator api 3`. PrinTE rebuilds its own build (its
  `bin/` or `PRINTE_CACHE`, also found on `PATH` as under Nextflow) when it reports anything
  else; one you chose (`PRINTE_MUTATOR`, or elsewhere on `PATH`) is never overwritten, and the
  run stops with how to rebuild it.
- `burnin.stat` gives the requested composition per superfamily beside what was reached.
- `examples/arabidopsis`, a Track 1 tutorial on five Arabidopsis-family chromosome sets, and
  `printe-track1` with `check`, `node`, `branch`, `burnin-args` and `ratios` (superfamily
  weights from LTR_peel tables as element-count shares, or bp shares with `--weights bp`).
  Every result on the tutorial's page was made with this version and LTR_peel d6516d4.
  `docs/run-folder.md` describes every file a run writes, `--continue`, and starting from your
  own genome.
- Digital replicas built by PrinTE, beside TEgenomeSimulator's: `printe-track1 burnin-args
  --genome <FASTA> --ltr-table <LTR_peel table>` prints a living genome's size and intact
  LTR-RT % and writes its LTR-RT age bins (`-mb`), binned as for an ancestor, so a burn-in
  copies the genome. The Present → future guide offers both routes.
- The Nextflow sweep's `--pdist_col` (default `auto`), the age column SCORE reads; a citation
  of the published paper in the README and `CITATION.cff`.
- `make apptainer` builds the image from the checkout (`containers/printe.def`), with no Docker
  and no root, for code that has no published image yet. The tutorial's Step 0 does this by
  itself when the version's image is not published.
- `printe-grid map` draws each run's `direction` over insertion × deletion rate
  (`direction_map.pdf`), the main result of Present → future.

### Changed

- The terminal shows each phase, each generation and the result. Each step's command and
  output go to `pipeline.log`, which holds what the terminal used to show.
- The bundled TE library is processed in seconds: the alignments of its LTR-RTs ship in
  `data/` and are read back in place of running blastn, which was two thirds of a short run.
  The result is the same file. A library of your own is aligned as before.
- `--continue` uses the run's `lib_clean.fa` again when it and the library are unchanged
  (`printe_state.tsv` keeps their checksums), where it processed the library afresh.
- `--postproc` now means the LTR-RT dating and its age plot; the other tables and plots come
  with every run.
- `printe-grid` searches the length bias from 0 to 10 in steps of 1 by default (was 0 to 20
  in steps of 2), and the Nextflow sweep and `emit_combos` try 0, 1 and 2 (was 0, 5 and 10),
  to suit the scale `-k` has now.
- The six summary tools run in one Python process (`printe.util.summary`), and the
  superfamily plot takes its colours from matplotlib, the same ones, without loading seaborn.
- Pins: LTR_peel `d6516d4` (expected situations no longer print as warnings, a genome with X
  no longer loses chunks, and a lost chunk says how much went unsearched) and Kmer2LTR
  `bf617bd` on `legacy` (no "Primary WFA failed" on machines that need its second build).
  PrinTE moves its own clone of Kmer2LTR from an earlier `legacy` commit to the pin by itself.
- Births: a Poisson number per step, mean `--birth_rate` × N0 × its generations (N0, the
  starting genome's TEs), copied from the original library, in `--fasta`/`--bed` runs too (they
  were a rounded count from the evolved library, none in those runs). `printe -h` gives the
  rates per generation: `-ir` per intact copy-and-paste TE, `-dr` per unit of disrupted-gene
  weight, `-br` per starting TE.
- Mutation order: each step mutates the whole genome, inserts, then mutates only its new TEs,
  each for its part of the step. New TEs were first mutated in the next step, and for only part
  of it, so LTR-RT ages came out about one step young, and step 1 mutated the burn-in for only
  part of the step.
- A seed gives the same result at any `--threads` (threads changed mutations and deletions).
- `ltr_mutator` uses `--threads` as given: an `OMP_NUM_THREADS` from the shell (some servers set
  one for every login) no longer lowers it. Only the CPUs the run may use cap it.
- `--continue` gives the same genome as an uninterrupted run (last library, its cut-and-paste
  debt, the run's N0 and starting files), checks `-s`, `-st` and any `--fasta`/`--bed` against
  `printe_state.tsv`, logs under `=== Resumed at ... ===`, and refuses a half-written last
  generation, saying what to delete. At a `-ge` already reached it says there is nothing to do
  and exits 0, leaving the folder untouched; with `--postproc` it runs only the
  post-processing, leaves the simulated files as they are, and keeps the run's status
  (completed, stopped early, or unfinished, with a warning). A smaller `-ge` is refused.
  Folders of earlier versions extend too: the `new_TE` TEs of their last BED first get their
  partial mutation, and their `./cutpaste_debt.tsv` is repaid.
- A `--fasta`/`--bed` start is checked before any work: a malformed row, a row on a sequence the
  FASTA lacks or past its end, overlapping rows (accepted before), a FASTA with a repeated
  sequence name, a header without a name or no sequences stop the run with your file and line,
  and a corrupt gzipped start with one line. It becomes generation 0 of the run
  (`gen0_start.bed`, elements renumbered `e0.<K>`), in post-processing too, whatever its file
  name (a start named `gen100_final.bed` is labeled `start_gen100_final`). Your files are
  never changed.
- The command line is checked before any work or log (a typo no longer wipes a run's logs):
  `-s` a whole number below 2^64 (`042` is 42), `-ge`/`-st` positive, `-F` two rates, no tab
  or newline in a name. `--max_size`/`--min_size` take k, M and G as decimal units (1G = 1e9
  bp, as for `--size`); they were binary, and a value such as `1.5G` disabled the bound.
- A fresh run in a used folder removes the earlier run's state files, warns about its
  `gen*_final` files and refuses an input it would overwrite. `--burnin_only` needs no
  `ltr_mutator`, removes `backbone.*` unless `--keep_temps`, and refuses `--fasta`/`--bed` and
  `--continue`. A generation that loses every intact TE logs `Library for generation N is
  empty` and goes on, with births; the run used to stop.
- Post-processing: a failed step goes to `pipeline.error` and the run exits non-zero (it exited
  0); a generation without intact LTR-RTs is skipped; the starting genome is generation 0 in
  every plot and table; `all_LTR_density.pdf` shows only the generations this run dated.
- Ratios files: `#` lines are comments, a malformed row stops the run with its file and line,
  and a family with no library member gets a warning, its weight going to the others.
  `ratios_ltr_only.tsv` holds the shares of the bundled library's LTR-RTs (Gypsy 0.457, Copia
  0.423, unknown 0.077, Ty3 0.023, TRIM 0.017, CRM 0.004); Ty3 had 0.684 and Gypsy 0.023.
- `printe-score`: the default `--dist-metric` is `rms` (was `wasserstein`), and the reference
  alone sets the age distance's scale: `rms` compares shares of ages in 50 equal-width bins
  over the reference's age range plus one below and one above it, scaled to 0-1, and
  `wasserstein` is divided by that range. The paper's Methods binned over the joint range of
  reference and run, so a run's own extremes rescaled its bins. A reference with under two
  distinct ages is refused, a run without ages scores worst (it was dropped), and with no run
  to score nothing is written (it wrote imputed scores).
- `printe-benchmark` converts 1-based PASS/SCN coordinates to the BED's 0-based ones (it read
  them as 0-based), counts a call at `-r 0` only if it overlaps a true element (one overlapping
  nothing counted as a hit), and credits a call to the true element it overlaps best, found
  through an index: 2,000 calls against 20,000 true elements take 0.09 s at `-r 0.9` (3.4 s in
  1.0.3). It, `solo_intact_count`, `plot_solo_intact`, `plot_TE_frac`, `stats_report` and
  `plot_bed_fa_density` count intact, solo and fragment as the simulator does.
- The Nextflow sweep runs PrinTE as `printe-grid` does, with `-F` per-bp rates and `--ex_LTR` (it
  ran per-TE rates under the same folder names); the conda profile runs the pipeline's own
  PrinTE, the container profiles use `ghcr.io/cwb14/printe:1.0.4`, and `--fasta` without
  `--bed`, or an unknown `--mode`, stops before any work.
- `printe-grid init` saves the search's seed, given or drawn, which every round draws from, so a
  search can be repeated; draws each solo-ratio and length-bias value equally often, the end
  values included (they had half the share); and refuses a folder with a `search_state.json`.
  The new `--stop-margin` (default 0.10) stops runs only beyond a band that much wider on each
  side than the hit band, as early projections overshoot; hits are still judged on
  `--mngs`/`--mxgs`, and `--stop-margin 0` keeps the old band. `next` trains its model on
  `--threads` cores, not all.
- Genome sizes are bp everywhere (early stop, harvest, scoring, `scan_results --target-size`),
  not file bytes; scoring also reads a `.fai`, and old byte tables are converted on read. A grid
  run's state comes from its `pipeline.log` (stopped early, completed, or running or failed); a
  hit is a completed run in the size band; harvest names every folder it skips and why; and
  `purge_intermediates` keeps what `--continue` needs.
- The tree plot of `ancestral_reconstruction_gs.R` reads as in the paper's Fig. 7a (sizes in Mb
  on a titled color bar, the bar's length in words, no cut-off labels, no title), with new
  options `--legend_title`, `--bar_unit` and `--highlight TIP1,TIP2`; the reconstruction and
  its table are unchanged.
- LTR_peel (formerly LTRquest) replaces synLTR in the docs and `scripts/discover_ltr.sh`
  (`LTR_PEEL_SIF` image or `LTR_PEEL` install, optional `BIND`; `SYNLTR` is not read). It is
  pinned at fa36482 (image `ghcr.io/cwb14/ltr_peel:sha-fa36482`, the same code as LTRquest
  88f960c under its new name) instead of 5042a1e: its dust filter and re-boundarying are on
  by default, so nothing passes `--run-sdust` or `--reboundary`, and each LTR caller gets at
  most 300 s per piece of genome. The pin has since moved to d6516d4 (see Pins, above).
- The container runs a command that starts with `bash`, `sh`, `env` or a program's absolute
  path as given, as Nextflow's executors start tasks (Fusion's as `/usr/bin/fusion bash ...`);
  it ran every command as options of `printe`.
- The documentation is organized by goal. The README is now a short landing page: what PrinTE
  does, a table of four goals (fit your clade's TE rates as in the paper, benchmark a TE
  annotation tool, project a genome forward, run your own simulation), install, a one-minute
  check and an index of every page. Each goal has a guide that opens with what you get, what
  you need and how long it takes: `docs/track1-past-to-present.md` (now a guide into the
  tutorial, with how to build a dated tree), `docs/benchmarking.md` (with how to turn GFF3 or
  BED calls into the list `printe-benchmark` reads, an evolved test genome with nested TEs and
  solo-LTRs, and other TE classes), `docs/track2-present-to-future.md` and the new
  `docs/simulator.md`. The README's install routes moved to the new `docs/install.md`; its
  simulator reference (rate models, every option, outputs, the BED format, starting from your
  own genome) to `docs/simulator.md`; and the former Track 1 page's commands to the new
  `docs/track1-by-hand.md`. Page names are unchanged, so existing links still work. Processing
  the bundled TE library on a first run takes seconds, not the several minutes the README said.
- The tutorial's Step 0 checks that each image is published before downloading it, and explains
  a failed download in plain words (not published, no internet on this node, a full disk). Its
  container commands clear `LD_PRELOAD`, so clusters that preload a usage tracker (XALT) no
  longer print `ERROR: ld.so ...` lines. When it builds the image, the build's long output goes
  only to `work/logs/00.log`.
- The tutorial's Step 1 also downloads the full results Step 10 compares your runs with, so
  Steps 0 and 1 on a login node cover every download. Without those results (not published
  yet, or no internet), Step 10 scores your own search and says why, instead of failing.
- `PrinTE.sh`: a failing step shows its last error lines on the terminal (not only in
  `pipeline.error`), a run out of memory says so and how to resume, and `Warning:` lines reach
  the terminal. One-line errors, before any work, for: an unwritable folder; `--fasta` and
  `--bed` swapped; `-P` + `-itp` + `-ftp` of 100% or more; `-F` with `-ir`/`-dr`/`-br`;
  burn-in options with `-f`/`-b`; a rate far too high for its units; and misplaced values
  (`-F 1e-9 1e-9`, `--opt=value`, `-o`, a bare file name). A failed start check leaves the
  folder's earlier logs alone, and a folder holds one run at a time (`.printe.lock`).
- Input checks with plain messages: a protein FASTA given as `-c`; CDS that do not fit the
  genome; library superfamilies the ratios do not name (e.g. Dfam's `LTR/Ty3`); start-BED rows
  of unknown superfamilies or LTR-RTs without `~LTRlen`; `printe-benchmark -r` outside 0-1,
  calls on sequences the answer key does not name, and `track`/`browser` lines;
  `printe-track1` with swapped sizes, an undated tree or one ancestor tip; and a mistyped
  `python -m printe.paths` name. `printe-benchmark` and `printe-track1` read gzipped input.
- `printe-benchmark -print unique-bed` and `unique-input` write the records alone, ready to save
  (a loadable BED for `unique-bed`), and the summary to stderr.
- The grid: the local launcher runs at most `--threads` runs at a time; on SLURM each run's
  memory is sized from the genome unless `--slurm-mem` is given, and `init` prints what each
  run requests; `run_loop` harvests and purges the last round it launched; `next` fits its
  model on at most 4 threads under SLURM; `--help` answers at once; `init` checks the solo-LTR
  and length-bias ranges; `printe-score` defaults `--exp-tsv-name` to what `discover_ltr.sh`
  writes; and harvest, next and printe-score say what is wrong in plain words.
- Nextflow older than 23.10 is refused rather than warned about, and the `test` profile asks
  for 1 hour per task.

### Fixed

- Tutorial: `SPECIES` and `ANCESTOR` set from the shell for one run (`SPECIES="..." bash
  run_all.sh`) reach the steps. They were dropped, and the steps ran on the defaults.
- `python -m printe.grid.contour_plot -h` printed a garbled `--report_on_filtered` line.
- Docs: a 5.4-million-year branch is `--ge 5400000` at one generation per year, not at 100
  years; the by-hand burn-in command gives `-P`; `printe-grid purge` was never a command.
- Letters in a TE library that are not DNA (the bundled library has a few `x`) become N when
  inserted. They used to reach the genome as `X`, where genometools, which LTR_peel runs,
  refuses the chunk that holds one, so LTR_peel skipped those regions.
- The length bias (`-k`) told TEs apart by length only when the genome had few short
  fragments; see Results change.
- macOS: `ltr_mutator` builds with the conda environment's compiler and OpenMP
  (`llvm-openmp`), so a Mac without Homebrew runs evolution; Homebrew's libomp is used only
  outside the environment. (Before, the first evolution run stopped with "libomp not found".)
- The Arabidopsis tutorial checks first that it is on Linux with Apptainer (or Singularity)
  and the standard tools it uses, and stops with what to do, changing nothing, if not.
  `APPTAINER=/path/to/apptainer` names one off your `PATH`.
- An interrupted run (Ctrl-C, a closed terminal, a scheduler's time limit) says on the
  terminal and in both logs how to pick up: the same command with `--continue`, or, if the
  burn-in had not finished, the same command again.
- `--continue` in a folder without a run says so, instead of asking for `--fasta`/`--bed`.
- A missing `-ge`/`-st` prints one line saying what to give, not the whole help; `-sz`
  refuses a value with a space in it (`"100 Mb"`) before any work.
- `printe-grid init` finds `PrinTE.sh` itself (the one `printe` runs); `--printe-script` is
  optional. Its options have help text.
- `printe -h` and the short menu suggest `-P 20` for 135 Mb, not `-P 25`, which asked for more
  genes than the bundled CDS holds.
- The docs use `gzip -dc`, not `zcat`, which fails on macOS.
- `--continue` keeps the run's settings: the library (`-i`/`-cl`), ratios (`-r`), rates,
  mutation and deletion settings are kept in `printe_state.tsv` (`option` lines), and an
  option left out takes the run's value, not PrinTE's default (a resumed custom run fell back
  to the bundled library and ratios, and a fixed-rate run to variable rates). Options given
  change the steps that follow and are kept; the log lists both.
- `--continue` resumes this run, not another: `printe_state.tsv` records the last completed
  generation (`last_gen`), and later `gen*_final` files (a step cut off, or another run's left
  in the folder) are overwritten as the steps reach them and left out of post-processing and
  `printe-grid purge`. It trusted the largest `gen*_final` file, so a killed run in a reused
  folder resumed as the other run, or said it had nothing to do. A step cut off is redone
  whatever it left; a state that names missing files, or a burn-in that never finished, stops
  the run with what to do.
- An option missing its value (`-t --continue`, or `-sz` last) stops the run before anything is
  read or written; it took the next word as the value and could run as a fresh run, deleting
  the state of the run in the folder. Every value is checked before the logs open (`-t`, `-cn`,
  `-m`, the rates, `-sr`, `-k`, `-md`, `-pgs`, `-sz`, ...), so a bad `-sz` or `-md` no longer
  fails after work started or skips LTR-RT dating with exit 0. An unknown option prints one
  line instead of the whole help.
- Deletions remove exactly the TE (they left its last base). Solo-LTRs form only from intact
  LTR-RTs at least twice their LTR length (a shorter one duplicated DNA), and also from LTR-RTs
  nested in genes, as the Methods describe. Deleting a nested TE rejoins its host with its tags
  kept (its pieces looked intact).
- Whole Helitrons (TSD `NA`) and same-named copies are no longer paired as pieces of one
  element, nor pieces across chromosomes; they were marked `_FRAG` and left the library.
- Genes get the full step's mutation (the gene test read the wrong column).
- Chromatin bias: the near-gene windows move with the genes as insertions shift them (far fewer
  insertions fell near genes than asked), and the chromosome of an insertion follows them.
- The burn-in follows the ratios weights whatever the TE lengths, shrinking the backbone to make
  room (long TEs were replaced by other draws). Unknown-TIR TSDs span 2-10 bp (they were 2 or
  10), and an unreachable target is reported.
- Random draws: deletions are chosen genome-wide at any thread count, each step's library is
  resampled with its own seed (not 42), chromosomes with the same letter sum (chr11, chr20) no
  longer share insertion positions, and step seeds no longer repeat.
- Phase 2 insertions are uppercase, like the burn-in's, and IUPAC codes are complemented on the
  minus strand; a library header with a description keeps its `~LTRlen`; three-level classes
  such as `DNA/DTC/CACTA` owe cut-and-paste debt like their superfamily.
- `--postproc` dates only intact LTR-RTs, and `all_LTR_density.pdf` converts p-distance to time
  as d/(2μ) generations (d/μ made every age twice too old).
- The driver: an earlier run's files no longer steer a fresh run; a corrupt gzipped input stops
  it; a gzipped `--bed` gets its `new_TE` TEs' partial mutation; paths with spaces work; the
  `printe` launcher runs the Python it was installed with; a hard breach of the size bounds
  logs `Stopping at generation N`, and a crash of that check stops the run with its reason in
  `pipeline.error` (it was ignored); `-v`/`-h` work anywhere on the command line; a failed
  import of the package gives the README's from-source install (it suggested
  `pip install printe`, which does not work).
- `gff_to_bed` converts the GFF's 1-based starts to the BED's 0-based ones (each feature lost its
  first base), writes element IDs when the GFF names identify elements, and stops on a bad
  strand or start with the file and line.
- `ltr_mutator` reports BED rows past the end of their sequence, and labels `gen<N>_mut.txt`
  `Mutations / site` (it wrote `Mutions`). `python -m printe.paths <name>` says in one line,
  not a traceback, where it looked for a missing file, and suggests `make fetch-data` only for
  `ltr-db.fa.gz`, the one file it downloads.
- `printe-grid`: a size is never read from an unfinished run; a hard-breach stop is harvested at
  the size it reached; `--slurm-time` takes SLURM's formats (minutes, MM:SS, HH:MM:SS, D-HH,
  D-HH:MM, D-HH:MM:SS) and refuses others, such as `48h`, which ran as 24 h; account and QOS
  are set only when unambiguous; an array the cluster cannot take at once goes in chunks; a
  count of 1 and repeated combinations are accepted; state files are written atomically;
  `next` with too few runs says how many it needs; the contour plot's best 5% leaves out
  unscored runs, and an axis with one value no longer stops it.
- The Nextflow sweep scores every annotated run in one SCORE task, into the
  `composite_matrix.tsv` that CONTOUR draws, and publishes every sampled generation.
- `scripts/discover_ltr.sh` annotates only runs whose `pipeline.log` says they completed, says
  why it skips the others, takes a relative `PROTEINS` path, with the image too, and stops
  when there is no `insertion_rates_*` folder.
- `R/LTR_phylo.R` runs; `ancestral_reconstruction_ltr_age.R` stops on an unknown option and on
  `--abrev` names that map two tips to one.
- Utilities: `merge_ltr_parts` and `TE_lib_stitcher` take a part marker (`_LTR`, `-I`, ...) only
  as a suffix, and never write two records of one name: a whole record wins over parts that
  would join into its name, else the first record, and each one left out gets a warning.
  `TE_lib_stitcher` warns once about markers it passes through because they are not suffixes.
  `fasta_to_RepeatMasker`'s alias rows parse; `plot_indel` reads the PAF's reference columns;
  `calc_variable_per_bp_rate` divides a step's insertions by its starting genome and its
  deletions by that genome after the insertions (it divided both by the final genome).
- `make fetch-data` checks the sha256 of the asset it downloads, `make clean` removes only build
  output and caches, and `make apptainer` builds this version; the bioconda recipe ships the
  reference libraries and R scripts and tests a burn-in.
- `printe-score` reads the age column by name: `--pdist-col` takes a name or a 1-based number,
  and the default `auto` uses `p_dist` (LTR_peel), else `raw_d` (synLTR, whose tables score as
  in 1.0.3), or column 7 without a header; other headers need `--pdist-col`, and text or values
  outside 0-1 are refused. It, the search launcher and `run_loop` no longer fail with an
  ImportError; `run_loop` counts only its own workers; a malformed or empty `.fai` stops
  scoring and harvest with its name.
- The tree plot of `ancestral_reconstruction_gs.R` is colored by the ancestral sizes in its
  table, not by sizes phytools estimated again on the raw bp scale.
- The Nextflow pipeline runs under the strict syntax of current Nextflow (CI failed on 26.10.6).
  Tested on Nextflow 23.10.1, 24.04.4 and 26.10.6.
- Each step's library is resampled by length within each superfamily, toward that
  superfamily's lengths in the original library. It was resampled over all classes at once,
  which pushed LTR-RTs shorter, the opposite of its purpose: in the benchmarking guide's run,
  LTR-RTs of 5 kb or more fell from 64% of the insertion library to 16% in 30,000 generations.
- A burn-in whose library matches no ratios row stops and says how to rename, rather than
  drawing from the whole library.
- `discover_ltr.sh` says "stopped early" for a run that stopped early and was purged.

### Removed

- `kmer-jellyfish` from `environment.yml`; the Nextflow `AGGREGATE` step; `cutpaste_debt.tsv`,
  now one `gen<N>_cutpaste_debt.tsv` per step; and the `new_TE` flag of column 7, replaced by
  element IDs (a BED that has it still gets its flagged TEs' partial mutation).

### Upgrade notes

- Do not mix 1.0.3 and 1.0.4 runs, Composite scores or `printe-benchmark` numbers in one
  comparison. `--dist-metric wasserstein` still works, on the new scale.
- Column 7 of PrinTE's BEDs is the element ID (`cut -f1-6` gives six columns), and
  `gen<N>_mut.txt` says `Mutations` where 1.0.3 wrote `Mutions`.
- A `--bed` whose rows overlap is refused: write an element with another inside it as pieces on
  either side. Convert TEgenomeSimulator GFFs again, with `--lib`: earlier BEDs start 1 bp late.
- `--max_size`/`--min_size` with an M or G suffix mean decimal units (1G = 1e9 bp).
- Log parsers: a hard breach of the size bounds logs
  `Empirical PI lower bound not computed (hard breach); the observed size exceeds maximum (M bp).`
  (or `upper bound ... is below minimum (m bp).`), where 1.0.3 printed the projection as the
  bound. The `Confidently above/below target (hard breach)` line after it is unchanged and is
  followed by a new `Observed genome size at iteration I: ...` line.
- Extending a 1.0.3 folder with `--continue` counts N0 from `burnin.bed` or your `--bed`,
  writes `printe_state.tsv`, and gives the folder's last TEs their partial mutation.
- An `ltr_mutator` you chose must come from this version: `make ltr-mutator MUTATOR=<path>`.
- Update an environment with `mamba env update -n PrinTE -f environment.yml --prune`.
- The default `-k` is 1 (was 10), and `-k` measures each TE against the 95th-percentile length
  of the run's TE library, so a k fitted with 1.0.3 does not mean the same here. Pass `-k 10`
  for 1.0.3's default strength, on the new scale.
- `printe-benchmark -print unique-bed`/`unique-input` no longer prefix lines with `bed: `/`in: `,
  and print the summary on stderr. `printe-grid harvest --run-dir` writes `training_data.tsv`
  in that folder.

### Results change for existing seeds

These move the outputs of a run with a given seed (genome, BED, library, logs):

- every Phase 2 output: new step seeds, one random stream per purpose, step and chromosome, and
  no dependence on `--threads`;
- births, mutation timing (LTR-RT ages about one step older), the gene test, chromatin bias
  (other than 1), and deletions (exact intervals, the solo-LTR rule, rejoined hosts);
- exact classification: whole Helitrons and same-named copies stay intact and in the library;
- Phase 2 insertions are uppercase, so the genome of every run with the bundled library, which
  has lowercase bases, differs in letter case, and IUPAC codes are complemented correctly;
- the library: resampled with each step's seed, the last one used by `--continue`, and a
  member-less superfamily's weight shared among the others (1.0.3 drew from the whole library);
- the burn-in's TEs (its backbone is unchanged), `ratios_ltr_only.tsv`, and M or G size bounds;
- the grid: every round picks other runs, round 0 included (with seed 7, 42 of the 100 of the
  `docs/grid-search.md` example differ), the Nextflow sweep simulates per-bp rates, and every
  Composite changes;
- the per-step library resampling, now within each superfamily, from a run's second step on;
- which TEs each deletion picks, for any `-k` other than 0: the length bias is measured against
  the library's 95th-percentile length (1.0.3 used that of every TE row in the genome, which
  short fragments pulled down to a few hundred bp), and the default `-k` is 1, not 10, at which
  long elements took nearly every deletion;
- post-processing dates only intact LTR-RTs, on a corrected time axis;
- `printe-benchmark`, `gff_to_bed`, the counts of the plots, `stats_report` and
  `plot_bed_fa_density`, `calc_variable_per_bp_rate`, `merge_ltr_parts`, `TE_lib_stitcher`,
  `plot_indel`, and the contour plot's best 5%.

## [1.0.3] - 2026-09-29

1.0.1 and 1.0.2 were tagged without changelog entries or version bumps; their changes are
listed here.

### Changed

- Post-processing is off by default. Pass `--postproc` (`-pp`) to date LTR-RTs and make the
  plots and reports. `--no_postproc` still works and is now the default.
- `--birth_rate` defaults to 1e-8 instead of 1e-3.
- One environment: the R stack moved from `environment-r.yml`, now removed, into
  `environment.yml`. Most users need the R scripts, and `ancestral_reconstruction_ltr_age.R`
  calls PrinTE's Python anyway. Update an existing env with
  `mamba env update -n PrinTE -f environment.yml --prune`.
- Nothing is written to `~/.cache` any more. `make fetch-data` downloads `ltr-db.fa.gz` into
  `data/`, Kmer2LTR is cloned into the PrinTE directory, and `ltr_mutator` is built into its
  `bin/`. `PRINTE_CACHE`, when set, holds `bin/` and `Kmer2LTR/` instead.
- The container carries Kmer2LTR and the R scripts (`/opt/printe/R`), so post-processing
  needs no network and clones nothing at runtime.
- Kmer2LTR is fetched when a run starts rather than when post-processing begins, so a missing
  network or an unwritable directory fails at once instead of after the simulation. Runs
  started together, such as a job array or a sweep, share one clone.
- A Kmer2LTR that fails, or a clone at another commit than the pinned one, now prints a
  warning instead of passing silently.

### Fixed

- On a fresh setup, post-processing dated no LTR-RTs yet exited 0: it cloned Kmer2LTR's
  `main` branch, a rewrite without the `Kmer2LTR.py` that PrinTE runs. Kmer2LTR is now
  pinned to a commit on its `legacy` branch.
- `ltr_dens.py` misread Kmer2LTR's 16-column output: pandas made the four surplus columns
  the index and shifted every name four places, so `all_LTR_density.pdf` plotted LTR
  coordinates in place of divergences. It now reads the first 12 columns by position.
- `ltr_mutator` built through `make` always landed in PrinTE's own `bin/`, even when
  `PRINTE_MUTATOR_DIR` said to put it elsewhere, so the run could not find it.
- An `ltr_mutator` that no longer runs, such as one built on a machine with another C library,
  is rebuilt; `make` used to call it up to date and the run failed at the first generation.
- `--version` reports the release; 1.0.1 and 1.0.2 still printed `PrinTE 1.0.0`.

### Added

- `manuscript_figures/`: the paper's seven figures and the scripts that drew them.

### Upgrading from 1.0.0

PrinTE no longer looks in `~/.cache/printe`, so what 1.0.0 put there is ignored:

- `ltr-db.fa.gz`: move it into `data/`, or point `PRINTE_DATA` at its directory.
- A Kmer2LTR clone: to keep using it, `export PRINTE_CACHE=~/.cache/printe`. If it is a clone
  of `main`, PrinTE says so and prints the `git checkout` that fixes it.
- A read-only install that relied on the cache fallback now stops at startup until
  `PRINTE_CACHE` names a writable directory.

Otherwise `rm -r ~/.cache/printe`.

## [1.0.0] - 2026-08-25

First packaged release. The simulator itself is unchanged: the burn-in and generation loop
produce byte-identical output to the pre-packaging code for the same seed.

### Added

- Installable package: `pip install -e .` from a clone puts `printe`, `printe-grid`,
  `printe-score` and `printe-benchmark` on PATH. Not on PyPI or bioconda yet; the recipe
  is in `conda/`.
- Container images at `ghcr.io/cwb14/printe`, built and pushed on tag. Apptainer
  definition in `containers/` for clusters without a Docker daemon.
- Nextflow pipeline (`main.nf`) with `--mode simulate` and `--mode sweep`, and profiles for
  conda, Docker, Singularity, local, Slurm, and AWS Batch.
- Test suite: unit tests plus end-to-end runs on small fixtures in `tests/data/`.
- GitHub Actions running lint, tests on Linux and macOS, a container build, and the
  Nextflow test profile.
- `Makefile` carrying the `ltr_mutator` build recipes for both platforms.
- `--version` on `PrinTE.sh`.
- `--title` / bare `--title` on the plotting scripts.
- `docs/`, including a troubleshooting page and AWS Batch deployment notes.

### Changed

- `env.yml` is now `environment.yml`, and it gained `scikit-learn` and `minimap2`, which
  the grid search and `plot_indel.py` import but which were never declared. The optional R
  stack moved to `environment-r.yml`.
- `bin/`, `util/`, and `grid/` moved into an importable `printe` package under `src/`.
  `bash PrinTE.sh` works exactly as before from a clone.
- `ratios.tsv` and `ratios_ltr_only.tsv` moved to `src/printe/data/`.
- The R scripts moved to `R/`.
- `ltr_mutator` is compiled on first use instead of being shipped as a binary. The
  prebuilt Linux binary did not load on RHEL 8.
- Kmer2LTR is cloned into `~/.cache/printe/` rather than into the installation directory,
  so PrinTE works from a read-only install.
- Figures no longer carry titles by default, since journals strip them. Pass `--title` to
  restore the old text.
- `plot_category_bar.py`, `plot_superfamily_count.py`, and `genome_plot.py` accept input
  and output paths instead of hardcoding them. Defaults match the previous behavior.

### Fixed

- `data/fasta_to_RepeatMasker.py` did not parse at all. An example alias file had been
  pasted into the header without comment markers, so the file raised `SyntaxError` on
  import while the README told people to run it.
- Starting from `--fasta`/`--bed` failed on the first generation, because the insertion
  step was always passed `-bf burnin.stat` even when no burn-in had run. This broke the
  documented Track 2 workflow. TE birth is now skipped in that case, with a note in the
  log.
- `build_composite_matrix.py` defaulted `--compare-script` to `compare_genomes2.py`, which
  has never existed in the repository.
- `TE_lib_stitcher.py` contained two complete programs concatenated into one file, so it
  ran both and always exited non-zero. Split into `TE_lib_stitcher.py` and
  `merge_ltr_parts.py`. Note that the former pairs on the first `LTR` or `I` anywhere in a
  header, so it silently skips names containing an I; prefer `merge_ltr_parts.py`.
- Thirteen plotting scripts imported `matplotlib.pyplot` without selecting a non-interactive
  backend, which fails on a headless node.
- `genome_plot.py` executed its whole body on import.
- A malformed weight in `ratios.tsv` silently disabled that TE family for the entire run.
  It now warns on stderr; the fallback value is unchanged.
- The container could not be run as a command. `printe` was the Docker `CMD`, and
  arguments replace the CMD, so `./printe.sif --version` or `docker run printe --version`
  dropped `printe` and tried to exec `--version`. It is part of the `ENTRYPOINT` now, so
  the image works as `./printe.sif <options>`.
- `plot_pipeline_report.R` reported saving a different filename than it wrote.

### Removed

- Five superseded modules that nothing referenced: the serial ancestors of the three
  simulator steps, `intact_LTR_extractor.py`, and `ltr_mutator_random_gen.cpp`.
- `grid/run_array.sh` and `grid/generate_params.sh`, which were hardcoded to a filesystem
  that no longer exists and were superseded by `guided_search.py`.
- `util/plot_TE.py`, `util/plot_benchmark_metrics.py`, `util/plot_divergence5.R`, and
  `util/pipeline_report_rate.py`.
- `grid/gridsearch.py`. Fixed-grid sampling is now the Nextflow sweep; `guided_search.py`
  remains the active-learning front end and is what the published analysis used.
- `data/ltr-db.fa.gz` moved to a release asset; `make fetch-data` retrieves it.
