# Benchmark a TE annotation tool

PrinTE knows exactly where it put every TE, so a simulated genome is an answer key for any TE
annotation tool. Simulate a genome, run your tool on it, and score its calls.

[Back to the README](../README.md)

---

**You get** your tool's precision (the share of its calls that are real), recall (the share of
the real elements it found) and F1 (the two in one number), and lists of the elements it
missed and the calls it made up.

**You need** PrinTE ([install](install.md)) and your tool. PrinTE ships with a TE library and
genes, so you supply nothing else.

**Runs on** a Mac or Linux; a laptop is enough to simulate and score. Your tool runs wherever
it normally does: LTR_peel, EDTA and LTR_retriever, for example, need Linux.

**Time and compute:** under a minute and under 1 GB of memory to simulate a 100 Mb genome on a
laptop, plus your tool's own run time. LTR_peel, for one, took 2.5 min with 8 threads and
8.5 GB of memory on a 40 Mb genome made as in step 1, and 31 min with 16 threads on the
tutorial's 45 Mb ancestor, which is 30% TE fragments.

> Fitting your clade's TE rates? The [Ancestor → present](track1-past-to-present.md) guide
> already benchmarks LTR_peel on your own simulated ancestor (tutorial Step 7). This page is for
> testing any tool, on any genome you design.

| Step | What you do | Time |
|---|---|---|
| [1](#1-simulate-a-genome) | simulate a genome whose TEs you know | under a minute |
| [2](#2-run-your-tool) | run your tool on it | your tool's run time |
| [3](#3-turn-the-calls-into-a-list) | turn your tool's output into a list of calls | seconds |
| [4](#4-score-the-calls) | score the calls against the truth | seconds |

## 1. Simulate a genome

```bash
printe --burnin_only -sz 100Mb -cn 1 -P 4 -itp 10
```

This writes `burnin.fasta`, the genome to annotate, and `burnin.bed`, the answer key: one line
per gene and TE, with its exact position. This genome is 100 Mb on one chromosome, 4% genes and
10% intact TEs (1,317 of them intact LTR-RTs), laid side by side with none inside another. It
took 16 s on a laptop.

**Make it look like your genome.** Match its size (`-sz`), number of chromosomes (`-cn`), % genes
(`-P`), % intact TEs (`-itp`) and % TE fragments (`-ftp`), and draw the TEs from your own
species' library (`-i my_TE.lib`; [Annotating LTR-RTs](ltr-annotation.md) builds one from your
genome). Every option: [Run your own simulation](simulator.md).

**Make it harder.** A fresh genome has no TE inside another and no solo-LTRs. To test your tool
on those, evolve it. This inserts about 1,000 TEs and deletes about 1,000 every 10,000
generations, for 30,000 generations:

```bash
printe -f burnin.fasta -b burnin.bed -cl lib_clean.fa -F 1e-9,1e-9 -ge 30000 -st 10000
```

It took 28 s and left 669 intact LTR-RTs, about 2,300 solo-LTRs and 378 TEs nested in genes
or other TEs. Annotate `gen30000_final.fasta` and use `gen30000_final.bed` as the answer key. `-F`
sets the insertion and deletion rates per bp per generation; raise them, or `-ge`, for a more
crowded genome. On this genome, trust recall more than precision: see
[Reading the score](#reading-the-score).

## 2. Run your tool

Run your tool on `burnin.fasta` (or `gen30000_final.fasta`) exactly as you run it on real
genomes. For LTR_peel, the tool we use (Linux with Apptainer; on a cluster, run it as a batch
job with 8 cores and 16 GB of memory, see [On a cluster](install.md#on-a-cluster)):

```bash
apptainer pull ltr_peel.sif docker://ghcr.io/cwb14/ltr_peel:sha-fa36482    # once; a few minutes
cp "$(python -m printe.paths TAIR10.pep.fa.gz)" .                         # proteins, so genes are not called
./ltr_peel.sif --genome burnin.fasta --proteins TAIR10.pep.fa.gz \
    --max-rounds 1 --no-plots --threads 8 --out_prefix burnin
```

With PrinTE's container, copy the proteins out of the image instead:
`apptainer exec printe.sif cat "$(apptainer exec printe.sif python -m printe.paths TAIR10.pep.fa.gz)" > TAIR10.pep.fa.gz`.
LTR_peel writes `burnin_depth0_clean_ltr.tsv`, which step 4 reads as it is
([more on LTR_peel](ltr-annotation.md)).

## 3. Turn the calls into a list

`printe-benchmark` reads a **PASS list**: one call per line, whose first column is
`chrom:start..end` (or `chrom:start-end`), counted from 1 with both ends included. Other
columns, and lines starting with `#`, are ignored. LTR_peel's table is one already: skip to
step 4. From other formats:

```bash
# From a GFF3 of whole, structurally intact elements: for EDTA, its *.EDTA.intact.gff3,
# not the whole-genome *.EDTA.TEanno.gff3, which also lists fragments and solo-LTRs.
# Change the pattern to the feature type your tool gives whole elements.
awk -F'\t' '$3 ~ /LTR_retrotransposon$/ {print $1 ":" $4 ".." $5}' my_tool.gff3 > calls.pass

# From a BED, which counts from 0: add 1 to each start.
awk -F'\t' '!/^#/ {print $1 ":" $2+1 ".." $3}' my_tool.bed > calls.pass
```

`printe-benchmark` also reads SCN files: 12 or more columns, with start and end in the first
two and the sequence name last, counted from 1.

## 4. Score the calls

```bash
printe-benchmark -pass_scn calls.pass -bed burnin.bed --printe-intact -r 0.9
# LTR_peel's table is the list itself:
printe-benchmark -pass_scn burnin_depth0_clean_ltr.tsv -bed burnin.bed --printe-intact -r 0.9
```

With the container, put `./printe.sif` in front: `./printe.sif printe-benchmark ...`. For
LTR_peel on the tutorial's simulated ancestor
([Step 7](../examples/arabidopsis/README.md#step-7-check-ltr_peel-on-the-simulated-ancestor)),
it printed the following; on this page's genome the counts differ (it has 1,317 intact
LTR-RTs):

```text
Subset BED via --printe-intact: 1393 intact LTR-RT entries
Overlapping entries: 1319 (1319 unique)        [TP: 1319 predicted-side / 1319 truth-side]
Entries unique to SCN/PASS file: 10        [FP]
Entries unique to BED file: 74        [FN]

Precision = 0.9925   (TP_pred 1319 / predictions 1329)
Recall    = 0.9469   (TP_truth 1319 / truths 1393)   [= sensitivity]
F1        = 0.9691
FDR       = 0.0075   (1 - precision)
```

## Reading the score

- **Precision** = real calls / all calls. 0.9925 means fewer than 1 call in 100 is false (FP);
  FDR is 1 − precision.
- **Recall** = true elements found / all true elements. 0.9469 means about 5 in 100 were missed
  (FN).
- **F1** = 2 × precision × recall / (precision + recall), high only when both are.
- **`-r 0.9`**: a call is a hit when it and a true element each cover at least 90% of the
  other. Lower it (`-r 0.5`) to forgive imprecise ends; `-r 0`, the default, counts any overlap
  of 1 bp or more. A call is credited to the true element it overlaps best.
- **`--printe-intact`** scores against the intact LTR-RTs only, so a tool that looks for whole
  LTR-RTs is not blamed for skipping genes, fragments and solo-LTRs. It counts only LTR-RTs in
  one piece: one that another TE has split in two is left out of the answer key, so a call on it
  scores as false. A fresh genome has no split elements; on an evolved one, precision reads low
  for a tool that finds them, so check its false calls (below) before you judge it.
- **Rule of thumb:** an F1 of about 0.9 or more at `-r 0.9` makes a tool you can build on.
  Below that, look at what it misses and makes up, and improve the annotation before you
  interpret any result that rests on it.

**See the mistakes.** Add `-print unique-bed` to list the true LTR-RTs your tool missed, or
`-print unique-input` to list its false calls (add `| cut -f1` to see only where they are). Load them into a genome browser next to
`burnin.fasta` and `burnin.bed` to see what tripped it up.

## Other TE classes

`--printe-intact` keeps the intact LTR-RTs. To score a tool for another class, give
`printe-benchmark` an answer key of just that class instead. In a fresh genome, where no TE
sits inside another, one `grep` is enough. For a Helitron finder:

```bash
grep '#DNA/Helitron' burnin.bed > truth_helitron.bed
printe-benchmark -pass_scn calls.pass -bed truth_helitron.bed -r 0.9
```

The class names are those of the TE library's headers, listed in `ratios.tsv`
([Bundled files](simulator.md#bundled-files)). Score other classes on a fresh genome
(step 1): in an evolved one, a TE line also names the TE it sits in (`...;NESTED_IN:...`), so
this `grep` catches TEs nested inside the class as well.
