#!/usr/bin/env bash
# Run the tutorial's steps in order; a step whose results already exist is skipped.
#   bash run_all.sh                       all steps, 00 to 10
#   bash run_all.sh --from 03 --until 07  only steps 03 to 07
# Each step logs to work/logs/<step>.log. It takes hours, so start it where it
# survives logging out, e.g.  nohup bash run_all.sh > run_all.log 2>&1 &
set -euo pipefail
cd "$(dirname "$0")"

from=0 until=10
while (( $# )); do
  case $1 in
    --from|--until)
      if ! [[ ${2:-} =~ ^[0-9]+$ ]]; then echo "$1 takes a step number from 00 to 10" >&2; exit 1; fi
      if [[ $1 == --from ]]; then from=$2; else until=$2; fi
      shift 2 ;;
    -h|--help) sed -n '2,6p' "$0"; exit 0 ;;
    *) echo "unknown option '$1'; use --from NN --until NN (steps 00 to 10)" >&2; exit 1 ;;
  esac
done

# shellcheck source=config.sh
source config.sh
check_platform

for script in steps/[0-9][0-9]_*.sh; do
  step=$(basename "$script"); step=${step%%_*}
  (( 10#$step < 10#$from || 10#$step > 10#$until )) && continue
  # The two list settings are passed on by hand: bash does not hand arrays to the steps.
  if ! SPECIES="${SPECIES[*]}" ANCESTOR="${ANCESTOR[*]}" bash "$script"; then
    echo "step $step failed; see work/logs/$step.log" >&2
    exit 1
  fi
done
