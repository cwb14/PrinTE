# Annotating LTR-RTs and building a species-specific library

Annotating LTR-RTs in a genome, and building a species-specific LTR-RT
library so simulated insertions resemble your own elements.

**Runs on** Linux with [Apptainer](https://apptainer.org) (LTR_peel's container image).

[Back to the README](../README.md)

---

Two LTR-RT operations recur in PrinTE: **annotating** LTR-RTs in a genome (to benchmark your
calls and to score simulations), and **building a species-specific LTR-RT library** so that
simulated insertions resemble the real elements of your genome. The companion tool
[LTR_peel](https://github.com/cwb14/LTR_peel) does the annotation, and the Kmer2LTR tool inside
the LTR_peel image builds the library and dates the LTRs.

Get LTR_peel as a container image (1.1 GB; the download takes a few minutes and shows little
progress):

```bash
apptainer pull ltr_peel.sif docker://ghcr.io/cwb14/ltr_peel:sha-d6516d4
```

**Annotate LTR-RTs in a genome** (real or simulated). `--max-rounds 1` does a single, non-nested
pass, the right setting for PrinTE. `--proteins` is a protein FASTA from a relative, which keeps
genes from being called as elements (the bundled `data/TAIR10.pep.fa.gz` works for most plant
genomes). LTR_peel's defaults drop candidates made mostly of low-complexity sequence and
re-check where each element ends. It needs about 9 GB of memory; on a cluster, run it as a
batch job ([On a cluster](install.md#on-a-cluster)):

```bash
./ltr_peel.sif --genome mygenome.fa --proteins data/TAIR10.pep.fa.gz \
    --max-rounds 1 --no-plots \
    --threads 64 --out_prefix mygenome
```

`data/TAIR10.pep.fa.gz` is in your PrinTE clone. With the PrinTE container instead, copy it out
of the image first:
`apptainer exec printe.sif cat "$(apptainer exec printe.sif python -m printe.paths TAIR10.pep.fa.gz)" > TAIR10.pep.fa.gz`.

(If you installed LTR_peel instead of pulling the image, use the same flags with `ltr_peel` in
place of `./ltr_peel.sif`. Apptainer only sees the current directory and `$HOME`; for files
elsewhere add `-B /path`, e.g. `apptainer exec -B /data ltr_peel.sif ltr_peel ...`.)

Two of its outputs matter here (with `--out_prefix mygenome`):

- **`mygenome_depth0_clean_ltr.tsv`** - the LTR-RT table. Its first line is a `#`-prefixed
  header. **`seq_id` is `chrom:start-end#class/superfamily/clade` (the locus 1-based, both ends
  included) and the LTR-LTR p-distance (the age proxy) is in the column named `p_dist`.**
  PrinTE reads that column by name (`--pdist-col p_dist`), not by position. Pass the table to
  `printe-benchmark -pass_scn` for [benchmarking](benchmarking.md) and to the grid scorer (as
  `--ref-tsv` and the per-simulation `--exp-tsv-name`).
- **`mygenome_depth0_clean_ltr.fa`** - a FASTA of the (unnested) LTR-RT sequences, with
  RepeatMasker-style headers `>chrom:start-end#LTR/superfamily/clade`.

**Build a species-specific library** from that FASTA. Kmer2LTR with `--perfect-ltr-rt 5p`
rebuilds each element with two *identical* LTRs (as at the moment of insertion) and appends the
`~LTRlen:<N>` tag PrinTE needs. `5p` (use the 5′ LTR) is the natural choice. Kmer2LTR is run from
inside the LTR_peel image:

```bash
apptainer exec ltr_peel.sif env PYTHONPATH=/opt/ltr_peel/tools/Kmer2LTR/src \
    python -m kmer2ltr mygenome_depth0_clean_ltr.fa -o mygenome_k2l.tsv \
    --perfect-ltr-rt 5p -t 16
# -> mygenome_k2l.perfect_5p.fa
```

Elements that cannot be rebuilt with identical LTRs are dropped, so the library can be slightly
smaller than the input. Feed the result to PrinTE as a ready-made library: its headers already
use the `name#class/superfamily~LTRlen:<N>` convention, so PrinTE uses them as-is (skips library
processing):

```bash
printe ... --clean_lib mygenome_k2l.perfect_5p.fa
```

**Why this matters biologically:** the simulation now inserts the *actual* LTR-RTs of your species
(their real sequences, length distribution, and superfamily mix) so the simulated TE landscape,
and the genome-size trajectory it drives, reflect your genome's own elements rather than a generic
library. (`--perfect-ltr-rt` **requires** a mode such as `5p`. Kmer2LTR only appends
`~LTRlen:N`; the `#class/superfamily` comes from LTR_peel's headers, so the chain works because
LTR_peel emits RepeatMasker-style names.)

---
