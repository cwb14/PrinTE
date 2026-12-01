# Preparing a custom TE library

Assembling a TE library by hand, and the helpers that normalize headers and
sequence characters.

[Back to the README](../README.md)

---

PrinTE ships with a curated maize/rice/Arabidopsis library
(`maize_rice_arab_curated_TE.lib.gz`, the default `--TE_lib`) and, as a release asset,
an LTR-RT exemplar database (`ltr-db.fa.gz` - fetch it with `make fetch-data`).
For LTR-RT studies, the best library is usually a **species-specific** one built from your own
genome - see [Annotating LTR-RTs](ltr-annotation.md).
To assemble a library by hand instead, a few helpers are provided:

- **`python -m printe.util.merge_ltr_parts -i parts.fa -o merged.fa`** - reassemble LTR-RTs
  split into LTR and internal entries. A part is a name ending in `_LTR` or `-LTR` (the LTR) or
  `_I`, `-I`, `_INT` or `-INT` (the internal region), and the two parts of an element share the
  name before that ending. An internal that pairs with several LTRs gives one element per LTR;
  unpaired parts pass through, and the messages go to stderr. No name is written twice: a
  whole record wins over parts that would merge into its name, else the first record of a
  name, and each record left out gets a warning.
- **`python -m printe.util.fasta_to_RepeatMasker`** - normalize heterogeneous headers into
  `>name#class/superfamily` form.
- **`python -m printe.util.fix_non_ATGC`** - replace non-ACGT characters with `T` so downstream
  k-mer/alignment steps don't choke (streams large files; writes to stdout):

  ```bash
  gzip -dc custom.lib.gz | python -m printe.util.fix_non_ATGC - > my_TE.lib
  ```

Provide the result via `--TE_lib my_TE.lib` (PrinTE processes it and writes a cleaned
`lib_clean.fa` you can reuse) or, if already cleaned/pre-processed, via `--clean_lib lib_clean.fa`
to skip library processing.

---
