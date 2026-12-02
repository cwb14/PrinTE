# The run folder

What a run writes, how `--continue` resumes or extends it, and how a run starts from your
own genome instead of a burn-in.

[Back to the README](../README.md)

---

### What a run writes

Every sampled generation N leaves its genome and annotation, `gen<N>_final.fasta` and
`gen<N>_final.bed`, and the last one also its TE library, `gen<N>_final.lib`; the
[simulator page](simulator.md#outputs) describes these and the BED's columns. Beside them:

- **`gen<N>_mut.txt`** - the mutation report of step N's whole-genome mutation (mutations
  introduced, and the substitution distance accumulated since the starting genome).
- **`gen<N>_newte.txt`** - the mutation report of the TEs inserted in step N: each one's
  window of the step in generations, its pieces, bases and mutations.
- **`gen<N>_cutpaste_debt.tsv`** - the cut-and-paste elements step N excised, which the next
  step re-inserts. Every step's file stays, so `--continue` can repay the last one.
- **`printe_state.tsv`** - what `--continue` reads back, one `key<TAB>value` per line:
  `format`, `version` (the PrinTE that started the run), `master_seed`, `step`, `birth_N0`
  (N0, see `--birth_rate`), `start_fasta` and `start_bed` (the starting genome's files), when
  the starting FASTA could be measured `start_bp` (its size, the anchor of the size bounds'
  early stop), `last_gen` (the last completed generation, updated after every step),
  `library` (checksums of the TE library and of `lib_clean.fa`), and one
  `option` line per setting the run keeps, `option<TAB>--name<TAB>value`
  ([Resuming](#resuming-and-extending-a-run)).
- **`burnin.stat`** - composition of the burn-in (bp, % genes, % intact/fragmented TE), with
  the requested composition beside what was reached.
- **`pipeline.report`** - insertions (nested/non-nested) and deletions per generation.
- **`pipeline.log` / `pipeline.error`** - full run log and error log. `pipeline.log` opens with
  the run's provenance (version, command, input paths, seed and step seeds) and holds every
  step's command and output; the terminal shows only each phase, each generation and the
  result, unless you add `--verbose`. On success
  `pipeline.error` holds only banners, warnings and notes (such as ltr_mutator's "Requested N
  threads, but only M available"), so **if a run dies, read `pipeline.error` for the error.**
- **Summary tables** (every run, unless `--no_postproc`) - `stat_overall.tsv`, `stat_intact.tsv`
  and `stat_frag.tsv`: counts of intact and fragmented genes, intact TEs, solo-LTRs and TE
  fragments in the starting genome and at every step, overall and by superfamily. The
  terminal shows the first and last columns of `stat_overall.tsv` when the run ends.
- **Summary plots** (every run, unless `--no_postproc`) - `genome_size_plot.pdf` (genome size
  over time), `percent_TE.pdf` and `percent_TE_pies.pdf` (TE fraction over time),
  `solo_intact.pdf` (solo-LTRs against intact LTR-RTs), `stat_intact_plot.pdf` and
  `stat_frag_plot.pdf` (counts by superfamily) and `grouped_line_plot.pdf` (counts by category).
- **LTR-RT age plot** (with `--postproc`) - `all_LTR_density.pdf`, the LTR-RT age distribution
  across generations. A generation without intact LTR-RTs is not dated (the log says so).
  The plot shows only the generations this run dated (dating tables an earlier run left in
  the folder are ignored, never deleted), and is not drawn when nothing was dated.
- **LTR-RT ages** (with `--postproc`) - `burnin_LTR.tsv` and `gen<N>_final_LTR.tsv`, one row
  per intact LTR-RT, no header: an ID (named in the matching `_LTR.fasta.key.tsv`), LTR
  length, aligned length, substitutions, transitions and transversions, then the divergence
  and age in generations by three models (raw, JC69, K2P).
- **`lib.txt`** - the age of each LTR-RT in the TE library, from library processing.
- **`lib_clean.fa`** - the TE library as processed, which new TEs are copied from.
  `--continue` uses it again as long as it and the library are unchanged, and `-cl` hands it
  to another run.

If a generation's TE library comes out empty (no intact TE left), the log says `Library for
generation N is empty` and the run goes on: born TEs still come from the original library.
Count born (horizontally acquired) TEs with:

```bash
grep 'Number of born TEs to insert' pipeline.log
```

A fresh run in a folder that holds an earlier run removes that run's state files (gene
weights, cut-and-paste debt, mutation reports, `printe_state.tsv`), warns about its
`gen*_final` files, which the new run's `--continue` and post-processing ignore, and refuses
an input file that it would overwrite or delete, or whose name holds a tab or a newline. A
mistyped command line never gets this far: every option and value is checked first, and an
option missing its value (`-t --continue`) stops the run before any file is touched. Gzipped inputs are decompressed into a `printe_tmp.*` folder
that is removed when the run ends.

### Resuming and extending a run

`--continue` resumes the run in the working directory from its last completed generation.
With a larger `--generation_end` (and new rates, if you like) it extends a finished run. Left
alone, it gives the same genome as an uninterrupted run to the same generation: it inserts
from the last generation's library, repays the last step's cut-and-paste debt, and reuses N0,
the starting files and the run's settings.

- Give the run's own `--seed` and `--step`. PrinTE checks them against `printe_state.tsv`, as
  numbers (`007` is 7), and stops if they differ. It also remembers the starting genome, its
  size and N0, so `--fasta`/`--bed` need not be given again; given, they must be the files the
  run started from.
- **Options you leave out keep the run's values**: the library (`-i`/`-cl`), the ratios
  (`-r`), `--ex_LTR`, the mutation settings (`-m`, `-TsTv`), the rates (`-F`, `-ir`, `-dr`,
  `-br`, `-cpr`), and the deletion, selection and chromatin settings (`-sr`, `-k`, `-sc`,
  `-sf`, `-cbi`, `-cbd`, `-cb`, `-pb`, `-dg`). An option you give changes the steps that follow
  and is kept for the next `--continue`; `pipeline.log` lists the settings kept and those
  changed. Giving `-i` or `-cl` replaces the library; giving `-ir`, `-dr` or `-br` without
  `-F` turns a fixed-rate run to variable rates. `-dg` and `--ex_LTR` cannot be turned off on a
  resume. The bundled library and ratios are kept as "bundled" (an empty value in
  `printe_state.tsv`), so a newer PrinTE resumes with its own copies. Not kept: `-t`, the size bounds, `--keep_temps` and the post-processing
  options.
- **Only the run's own generations count.** `printe_state.tsv` names the last completed
  generation. `gen*_final` files past it or off the run's step (a step that was cut off, or
  another run's left in the folder) are named in the log; the steps that reach them overwrite
  them, and post-processing and `python -m printe.grid.purge_intermediates` leave them out.
- A `--generation_end` equal to the last completed generation leaves no step to run. Without
  `--postproc`, PrinTE says there is nothing to do, in one line, and exits, leaving the folder
  untouched; if the run has no summary yet (it ran with `--no_postproc`), it writes the summary
  first (logged as `summary only`). With `--postproc`, it runs only the post-processing (logged
  as `post-processing only`). Either way no step runs, the simulated files stay as they are, and
  the run keeps the status its log gave it. A completed run stays completed; one that stopped early stays stopped early,
  its stop lines logged again; one whose log never recorded its end, as it was interrupted
  after its last step, stays unfinished, with a warning. To post-process a run that stopped
  early, give `--generation_end` its last generation. A `--generation_end` below the last
  completed generation is refused.
- Both logs are appended under a `=== Resumed at ... ===` banner, and `pipeline.report` keeps
  every generation.
- A step that was cut off is redone, whatever part of its files it had written; what a step
  cut off after its library left behind is removed, with a log line. If `printe_state.tsv`
  names a generation whose files are gone (purged or deleted), or a burn-in that never
  finished, PrinTE stops and says to start the run again without `--continue`.
- A folder written by an earlier PrinTE can be extended too. The TEs its last step inserted
  first get their partial mutation, over at most this run's `--step`, and the cut-and-paste
  debt it left is repaid in the first resumed step. Extended, a folder without
  `printe_state.tsv` gets one: N0 is counted again from `burnin.bed` or the `--bed` you pass.
  Such a folder keeps no settings, so give the run's `-i`/`-cl`, `-r` and rates again (a
  warning says so); its last generation is its largest `gen<N>_final`, and if that step wrote
  only part of its files, PrinTE stops and says which to delete first.
- A folder published by the [Nextflow pipeline](nextflow.md) holds only the final generation
  and the logs, without `printe_state.tsv` or the debt files: it can be extended like an
  earlier PrinTE's, with every setting given again, but not exactly as one run.

### Starting from your own genome

`--fasta genome.fasta --bed genome.bed` starts from your genome instead of a burn-in. The
[simulator page](simulator.md#starting-from-your-own-genome) lists what the BED's columns must hold; your
FASTA and BED may be gzipped.

**Checks.** Before any work, PrinTE reads the BED strictly and checks it against the FASTA:
every row well formed, on a sequence of the FASTA and within its length, and no two rows
overlapping; the FASTA needs at least one sequence, each with a name of its own. The first
problem stops the run with `Error: <your file>:<line>: ...` (a gzipped file that cannot be
decompressed, with one line naming it). PrinTE's annotation cannot hold overlapping rows, so an
element with another inside it is written as pieces on either side: a TE inside a gene, for
one, is a row for the gene's first piece, the TE's row, and a row for the gene's second piece.

**Which rows are one element.** Give every row an element ID in a seventh column, the same for
the pieces of one element (`e0.5`, say): that is exact. Without it, PrinTE links the pieces by
their names, as earlier versions wrote them: a gene's pieces share its name, and the pieces of
a TE that another split carry `;CUT_BY:<the TE inside>`, while that TE carries
`;NESTED_IN:<its host>`. This linking is approximate. On BEDs that PrinTE wrote, with the
element IDs removed, it grouped every element of a variable-rate test run correctly, but in a
fixed-rate run with many deletions it grouped 1.7% of the elements wrongly and read 0.35% of
the rows, pieces of split elements, as whole intact TEs.

**Generation 0.** Your files are never changed. PrinTE writes the BED as generation 0 of the
new run (`gen0_start.bed`, removed after the first step unless `--keep_temps`): every element
is numbered `e0.<K>`, so IDs from an earlier run never collide with this run's steps.
Post-processing counts your genome as generation 0 as well, whatever its file name; one named
like another run's output, `gen100_final.bed` say, is labeled `start_gen100_final` in its plots
and tables. A BED written by an earlier PrinTE, whose newest TEs carry a bare `new_TE` in
column 7, also gets their partial mutation first (report `gen0_newte.txt`). Births count N0
from the TEs of your genome.

---
