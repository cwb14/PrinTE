#!/bin/bash
# What the image runs: printe with the given options, or, when the first argument is a
# shell, env, or the absolute path of a program, that command as given. Nextflow's docker
# and AWS Batch executors start each task as `bash ...` or `/bin/bash ...` on the image's
# own entrypoint, and with Fusion as `/usr/bin/fusion bash ...`, while
# `docker run <image> --version` and `./printe.sif --version` run printe.
case "${1-}" in
  bash | sh | env)
    exec "$@" ;;
  /*)
    if [ -f "$1" ] && [ -x "$1" ]; then
      exec "$@"
    fi ;;
esac
exec printe "$@"
