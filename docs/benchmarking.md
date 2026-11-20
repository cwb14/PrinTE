## Benchmark your TE annotations first

How to measure your TE-annotation pipeline against a genome whose
TE positions are known exactly. Do this once before either track.

[Back to the README](../README.md)

---

PrinTE simulates from TE annotations, so **the forward framework assumes high-quality
annotations**. Conveniently, PrinTE is also the tool to *test* that assumption because it knows the
exact location of every TE it places, so a simulated genome is a ground-truth benchmark for any
annotation pipeline. **Do this once before either track.**

1. **Build a genome** whose TE landscape mimics your real one. `--burnin_only` writes
   `burnin.fasta` (genome) and `burnin.bed` (the ground truth) to the current directory:

   ```bash
   printe --burnin_only -sz 100Mb -cn 1 -P 4 -itp 10
   ```

2. **Annotate the LTR-RTs** in `burnin.fasta`. We recommend [LTR_peel](ltr-annotation.md):
   with `--out_prefix burnin` it writes `burnin_depth0_clean_ltr.tsv`, whose first column,
   `seq_id`, is `chrom:start-end#class/superfamily/clade` (1-based, both ends included).
   `printe-benchmark` reads that as a PASS list and converts it to the BED's 0-based half-open
   coordinates. Any LTR finder works as long as you hand `printe-benchmark` a PASS or SCN file
   (a PASS line starts `chrom:start..end` or `chrom:start-end`; an SCN line has 12 or more
   whitespace-separated columns with start and end in columns 1-2 and the sequence name last;
   both 1-based closed). Use the **same pipeline on your real genomes** in Track 1/2.

3. **Compare predictions to the truth** with `printe-benchmark` (also
   `python -m printe.util.bedtools`):

   ```bash
   printe-benchmark \
       -pass_scn burnin_depth0_clean_ltr.tsv \
       -bed burnin.bed --printe-intact \
       -r 0.9
   ```

   `--printe-intact` subsets the truth BED to intact LTR-RTs so false negatives stay meaningful;
   `-r 0.9` requires reciprocal 90% overlap (each call and the true element cover ≥90% of the
   other - lower it, e.g. `-r 0.5`, for looser positional agreement). The default `-r 0`
   counts a call that overlaps a true element by at least 1 bp. A call is credited to the true
   element it overlaps best. Example output (your numbers will differ):

   ```text
   Subset BED via --printe-intact: 412 intact LTR-RT entries
   Overlapping entries: 389 (388 unique)        [TP: 389 predicted-side / 388 truth-side]
   Entries unique to SCN/PASS file: 14        [FP]
   Entries unique to BED file: 24        [FN]

   Precision = 0.9653   (TP_pred 389 / predictions 403)
   Recall    = 0.9417   (TP_truth 388 / truths 412)   [= sensitivity]
   F1        = 0.9534
   FDR       = 0.0347   (1 - precision)
   ```

As a rule of thumb, **recall and F1 ≥ 0.90** at `-r 0.9` indicate a pipeline you can trust;
below ~0.8, fix the annotation (or simplify the simulation target) before interpreting any
evolutionary result.

---
