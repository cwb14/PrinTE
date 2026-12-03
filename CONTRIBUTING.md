# Contributing to PrinTE

Thanks for your interest. Bug reports and pull requests are both welcome.

## Reporting a bug

Open an issue using the bug template. The single most useful thing you can include is the
tail of `pipeline.error` from the failed run: on success that file holds only banners,
warnings and notes, so an error message or a traceback in it is the real failure. A mistake on
the command line is printed on the terminal instead, before any log is written.

## Setting up a development environment

```bash
git clone https://github.com/cwb14/PrinTE.git && cd PrinTE
mamba env create -f environment.yml && conda activate PrinTE
pip install -e '.[dev]'
pre-commit install
make ltr-mutator
```

Then:

```bash
make lint        # ruff + shellcheck, both blocking in CI
make test-fast   # unit tests, seconds
make test        # adds the end-to-end runs, a few minutes
```

## Tests

Fixtures live in `tests/data/` and are tiny synthetic files - a 21-sequence TE library, 100
CDS, two small GFFs and a few Track 1 tables. Keep them that way: no real genomes, and nothing
that makes the suite take longer than a coffee. `tests/data/README.md` records how each was
made so they can be rebuilt.

Tests that invoke the pipeline are marked `slow`. `make test-fast` skips them, CI runs both
on Linux and only the fast ones on macOS.

## Changing simulation behavior

**A green test suite is not sufficient.** The tests check that outputs are well formed, not
that they are scientifically correct. If your change touches the simulator, include a
before-and-after comparison on a fixed seed in the pull request:

```bash
# on main, then on your branch, in separate directories
printe -sz 80kb -cn 2 -P 10 -pb 3000 -itp 12 -ftp 5 -cl tests/data/tiny_TE.lib \
       -c tests/data/tiny_cds.fa -r tests/data/tiny_ratios.tsv \
       -ir 3e-2 -dr 3e-3 -br 2e-3 -m 1e-5 -ge 200 -st 100 -t 4 -s 7
md5sum gen200_final.fasta gen200_final.bed
```

These are the end-to-end tests' settings: on the tiny fixtures, every step mutates, inserts,
gives birth and deletes. The output does not depend on `-t`.

If the hashes change, say so and explain why. If they should not have changed, that is a
bug in the change.

## Releasing

The docs pin exact versions (the container image, the tutorial's git tag, its results
file), so they work only once the release exists. A user whose first command fails rarely
comes back, so check before and after:

0. Test the new version on a server before tagging. Its image is not published yet, so
   `make apptainer` builds it from the checkout (no Docker, no root), and the tutorial's
   Step 0 does the same by itself.
1. `make check-release` lists every image, tag and release file the docs name. Before
   tagging, only the new version's own may be missing.
2. Push the tag `vX.Y.Z`. The Release workflow runs the full test suite, then pushes
   that version's image to `ghcr.io/cwb14/printe`.
3. Attach the release files the docs name (e.g. `full_results.tar.gz` for the tutorial's
   Step 10) to the GitHub release.
4. `make check-release` again: everything must be found.

When a release changes what the Arabidopsis tutorial's steps give, run the tutorial again
and rebuild the results its page shows (`examples/arabidopsis/expected/`, the narrowed
ranges in `config.sh`, and `full_results.tar.gz`) rather than explain the difference on the
page. `python scripts/tutorial_results.py --help` lists the runs to make and the commands.

## Design notes

Two decisions that look like oversights but are not. Please do not "fix" them without
raising an issue first.

**`PrinTE.sh` does not use `set -e`.** It handles errors explicitly with `if [ $? -ne 0 ]`
after each step, which lets it print a useful message naming the step that failed. Under
`set -e` the shell would exit before those handlers ran, and the failure would become
silent. Two shellcheck rules are disabled at the top of the file: SC2181, which flags that
idiom, and SC2207, whose suggested `mapfile` needs bash 4 while macOS ships bash 3.2.

**`ltr_mutator` is compiled on first use, not shipped.** A prebuilt binary in the
repository breaks the moment someone's libc differs, which is exactly what happened before
1.0.0. `ensure_mutator` in `PrinTE.sh` builds PrinTE's own copy if it is missing, will not
load, or reports another interface version than the one `PrinTE.sh` drives
(`ltr_mutator -version`); a binary the user chose (`PRINTE_MUTATOR`, or one elsewhere on
`PATH`) is never overwritten, and the run stops instead. The `Makefile` carries the Linux and
macOS recipes.

## Style

`ruff` with `E,F,I,B,UP` is the whole style guide; run `make lint`. Beyond that, match the
file you are editing rather than any external convention. The codebase does not use
`logging`, does not annotate types everywhere, and keeps domain acronyms capitalized in
module names (`TE_exciser.py`). That is deliberate and consistent.
