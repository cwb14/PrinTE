## Annotating LTR-RTs and building a species-specific library

Annotating LTR-RTs in a genome, and building a species-specific LTR-RT
library so simulated insertions resemble your own elements.

[Back to the README](../README.md)

---

Two LTR-RT operations recur in PrinTE: **annotating** LTR-RTs in a genome (to benchmark your
calls and to score simulations), and **building a species-specific LTR-RT library** so that
simulated insertions resemble the real elements of your genome. The companion tool
[LTRquest](https://github.com/cwb14/LTRquest) does the annotation, and the Kmer2LTR tool inside
the LTRquest image builds the library and dates the LTRs.

Get LTRquest as a container image:

```bash
apptainer pull ltrquest.sif docker://ghcr.io/cwb14/ltrquest:sha-88f960c
```

**Annotate LTR-RTs in a genome** (real or simulated). `--max-rounds 1` does a single, non-nested
pass, the right setting for PrinTE. `--proteins` is a protein FASTA from a relative, which keeps
genes from being called as elements (the bundled `data/TAIR10.pep.fa.gz` works for most plant
genomes). LTRquest's defaults drop candidates made mostly of low-complexity sequence and
re-check where each element ends:

```bash
./ltrquest.sif --genome mygenome.fa --proteins data/TAIR10.pep.fa.gz \
    --max-rounds 1 --no-plots \
    --threads 64 --out_prefix mygenome
```

(If you installed LTRquest instead of pulling the image, use the same flags with `ltrquest` in
place of `./ltrquest.sif`. Apptainer only sees the current directory and `$HOME`; for files
elsewhere add `-B /path`, e.g. `apptainer exec -B /data ltrquest.sif ltrquest ...`.)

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
inside the LTRquest image:

```bash
apptainer exec ltrquest.sif env PYTHONPATH=/opt/ltrquest/tools/Kmer2LTR/src \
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
`~LTRlen:N`; the `#class/superfamily` comes from LTRquest's headers, so the chain works because
LTRquest emits RepeatMasker-style names.)

---
