"""Locate the reference libraries and config tables that ship with PrinTE.

Data files are looked for in $PRINTE_DATA, then in the repo's data/ directory next to
the package, which is also where 'make fetch-data' puts ltr-db.fa.gz, then in
<prefix>/share/printe/data, where the conda package puts them (so its python finds
them also when the environment is not activated). A pip install carries the code but
not the multi-MB libraries, so point PRINTE_DATA at a copy of data/ there; the
container sets it for you.
"""

import os
import sys
from pathlib import Path

_PKG = Path(__file__).resolve().parent


def _candidates(name, subdir):
    env = os.environ.get("PRINTE_DATA")
    if env:
        yield Path(env) / name
    # src/printe/ -> src/ -> repo root
    yield _PKG.parent.parent / subdir / name
    yield Path(sys.prefix) / "share" / "printe" / subdir / name


def _resolve(name, subdir):
    tried = []
    for c in _candidates(name, subdir):
        if c.is_file():
            return c
        tried.append(str(c))
    fix = ("Run 'make fetch-data', or set PRINTE_DATA to the directory holding it."
           if name in FETCHED else "Set PRINTE_DATA to the directory holding it.")
    raise FileNotFoundError(
        "could not find {!r}. Looked in:\n  {}\n{}".format(name, "\n  ".join(tried), fix)
    )


def data_file(name):
    """Path to a bundled reference library, e.g. maize_rice_arab_curated_TE.lib.gz."""
    return _resolve(name, "data")


def config_file(name):
    """Path to a bundled config table, e.g. ratios.tsv.

    These are small enough to ship inside the wheel, so the packaged copy wins.
    """
    local = _PKG / "data" / name
    if local.is_file():
        return local
    return _resolve(name, "data")


# Everything that ships with PrinTE, so `python -m printe.paths` can list it.
CONFIG_FILES = ("ratios.tsv", "ratios_ltr_only.tsv")
DATA_FILES = (
    "maize_rice_arab_curated_TE.lib.gz",
    "maize_rice_arab_curated_TE.lib.alignments.gz",
    "TAIR10.cds.fa.gz",
    "TAIR10.pep.fa.gz",
    "athrep.updated.fasta_062024.ltr.full.gz",
    "rice7.0.0.liban.ltr.full.gz",
    "maizeTE02052020.ltr.full.gz",
    "ltr-db.fa.gz",
)
# The files 'make fetch-data' downloads; the others ship with a clone and the container.
FETCHED = ("ltr-db.fa.gz",)


def find(name):
    """Resolve a bundled file whether it is a config table or a reference library."""
    return config_file(name) if name in CONFIG_FILES else data_file(name)


def main(argv=None):
    """Print where a bundled file is (or, with no name, where each one is)."""
    argv = sys.argv[1:] if argv is None else argv
    if argv:
        name = argv[0]
        try:
            print(find(name))
        except FileNotFoundError as e:
            if name not in CONFIG_FILES + DATA_FILES:
                sys.exit(f"Error: {name!r} is not a file PrinTE bundles; check the spelling. "
                         f"The bundled files are: {', '.join(CONFIG_FILES + DATA_FILES)}.")
            sys.exit("Error: " + " ".join(str(e).split()))
    else:
        for name in CONFIG_FILES + DATA_FILES:
            try:
                print(f"{name:38s} {find(name)}")
            except FileNotFoundError:
                hint = "make fetch-data" if name in FETCHED else "use a clone or the container"
                print(f"{name:38s} not found  ({hint})")


if __name__ == "__main__":
    main()
