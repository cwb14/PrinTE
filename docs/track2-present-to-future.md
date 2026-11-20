## Track 2 - Present → future

Take a replica of a present-day genome and scan for the parameter regimes
that keep it stable over a short horizon.

[Back to the README](../README.md)

---

**Goal:** take a real present-day genome and project it forward. There is no future genome to
compare against, so instead of fitting, you **scan for stability**: under which PrinTE parameters
does a faithful replica of the genome stay roughly unchanged (in size, TE content, and age
distribution) over a short horizon (~1 My)?

**1. Build a digital replica** of your genome by running
[TEgenomeSimulator](https://github.com/Plant-Food-Research-Open/TEgenomeSimulator) yourself. It
emits a genome FASTA (`TEgenomeSimulator.fa`) and a TE GFF3 (`TEgenomeSimulator.gff`). Unlike
Track 1, TEgenomeSimulator, not PrinTE, creates the burn-in here.

**2. Convert it to PrinTE format** and (optionally) confirm it loads. The converter needs
PrinTE's processed copy of the TE library you gave TEgenomeSimulator (`lib_clean.fa`), so make
that first:

```bash
# Processes my_TE.lib and writes lib_clean.fa (plus a 1 Mb burn-in you can delete).
printe --burnin_only -sz 1Mb -cn 1 -P 4 -itp 10 -i my_TE.lib
python -m printe.util.gff_to_bed TEgenomeSimulator.gff TEgenomeSimulator.bed --lib lib_clean.fa
# Sanity check: one short evolve step should run cleanly.
printe -f TEgenomeSimulator.fa -b TEgenomeSimulator.bed -cl lib_clean.fa -ge 100000 -st 100000 -t 20
```

`gff_to_bed` turns the GFF's 1-based closed coordinates into BED's 0-based half-open ones,
gives the pieces of each TE one element ID when the GFF names identify elements, and copies
each LTR-RT family's `~LTRlen` from `--lib`. Without `--lib` it warns: the imported LTR-RTs
would never transpose or leave solo-LTRs. A record of only an LTR or only the internal region
(its name ends, before the `#`, in a part marker such as `_LTR` or `_INT`, as in
`TE_00000004_INT#LTR/Copia`) is not a whole LTR-RT: it is marked `_FRAG` and gets no
`~LTRlen`, and the converter warns once with the number of such records. A record whose
strand is not + or -, or whose start is not between 1 and its end, stops the conversion with
the file and line, and nothing is written.

**3. Scan for the stability regime.** Use the same [grid search](grid-search.md),
but with the **replica genome as the reference**, a **tight size band** around the current size,
and a **short horizon**. For example, with a current genome of ~180,000,000 bp:

```bash
# the bundled ratios file, wherever PrinTE was installed
RATIOS=$(python -m printe.paths ratios.tsv)

python -m printe.grid.guided_search init --samples 100 --seed 7 \
    --ins-start 1e-10 --ins-end 1e-13 --del-start 1e-10 --del-end 1e-13 \
    --sr-start 5 --sr-end 95 --sr-step 10 --k-start 0 --k-end 10 --k-step 2 \
    --printe-script ./PrinTE.sh --ge 1000000 --st 100000 --mut 1.3e-8 --tstv 2.0 \
    --mxgs 181800000 --mngs 178200000 \
    --bed TEgenomeSimulator.bed --fasta TEgenomeSimulator.fa \
    --clean-lib lib_clean.fa --ratios "$RATIOS" --threads 64
```

By default `init` lets runs go past the band before stopping them early: PrinTE stops a run only
once it is confidently outside the band widened by 10% on each side (`--stop-margin 0.10`), here
about 160-200 Mb rather than 178.2-181.8 Mb. Whether a run held steady is still judged on the
tight band. Add `--stop-margin 0` to stop runs at the tight band itself, which saves compute but
can stop runs that would have ended inside it, as early projections overshoot (see the
[grid search](grid-search.md)).

A run **"held steady"** if its genome size and TE content stayed inside your tolerance band over
the horizon. The grid runs skip post-processing, so they draw no plots; the lightest-weight
read-out is each run's `genome_size_trajectory.tsv`, its genome size in bp after every step
(flat = stable). For a single number, annotate the runs and the replica as in the grid search
and score each run against the replica with `printe-score` (low Composite = stayed close to
the start). Because there is no ground truth, treat Track 2 as **hypothesis generation** about
genome stability - report *which rate regimes maintain the genome* and which let it expand or
erode, not a single historical rate.

---
