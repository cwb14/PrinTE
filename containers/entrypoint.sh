#!/bin/bash
# What the image runs: printe with the given options, or, when the first argument is a
# shell, env, the absolute path of a program, or one of PrinTE's own commands (printe,
# printe-benchmark, printe-grid, ..., python, Rscript), that command as given. Nextflow's
# docker and AWS Batch executors start each task as `bash ...` or `/bin/bash ...` on the
# image's own entrypoint, and with Fusion as `/usr/bin/fusion bash ...`, while
# `docker run <image> --version` and `./printe.sif --version` run printe, and
# `./printe.sif printe-benchmark ...` runs that tool, as the guides say.
case "${1-}" in
  bash | sh | env | printe | printe-* | python | python3 | Rscript)
    exec "$@" ;;
  /*)
    if [ -f "$1" ] && [ -x "$1" ]; then
      exec "$@"
    fi ;;
esac
exec printe "$@"
