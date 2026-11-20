# Bioconda recipe

Submitting this is a pull request against
[bioconda-recipes](https://github.com/bioconda/bioconda-recipes), adding these files
under `recipes/printe/`.

The recipe compiles `ltr_mutator` at build time, installs the package and `PrinTE.sh`, and
copies `data/` and `R/` to `$PREFIX/share/printe`; activating the environment points
`PRINTE_DATA` at those libraries. It does not install R: the R scripts need R and their
packages (`r-ape`, `r-phytools`, `r-optparse`, `r-ggplot2`, `r-dplyr`, `r-tidyr`, `r-stringr`,
`r-viridis`, `bioconductor-ggtree`, as in `environment.yml`) installed separately. Its test
checks that `ltr_mutator -version` prints `ltr_mutator api 3` and runs a tiny burn-in on the
test fixtures.

Before opening that PR, fill in the `sha256` for the release tarball. Tag the release
first, then:

```bash
curl -sL https://github.com/cwb14/PrinTE/archive/refs/tags/v1.0.4.tar.gz | sha256sum
```

The placeholder in `meta.yaml` is all zeros, so a stale value fails loudly rather than
building the wrong source.

To try the recipe locally before submitting:

```bash
mamba install -c conda-forge conda-build
conda render conda/      # checks that the recipe parses
conda build conda/       # needs the tagged tarball and its sha256
```

Before the tag exists, copy `conda/` to a new folder at the top of your checkout, replace the
`url:` and `sha256:` lines under `source:` with `path: ..`, and build that copy.
