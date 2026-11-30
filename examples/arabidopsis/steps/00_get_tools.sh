#!/usr/bin/env bash
# Step 0: download the two container images that hold every tool (PrinTE with R
# and samtools; LTR_peel), then print their versions.
set -euo pipefail
source "$(dirname "$0")/../config.sh"
check_platform
start_step 00 "get the tools"

# Each image is pulled once (about 1 GB each); an image that is already here is kept.
pulled=0
if [[ ! -s $PRINTE_SIF ]]; then
  $APPTAINER pull --force "$PRINTE_SIF.tmp" "docker://$PRINTE_IMAGE"
  mv "$PRINTE_SIF.tmp" "$PRINTE_SIF"
  pulled=1
fi
if [[ ! -s $LTR_PEEL_SIF ]]; then
  $APPTAINER pull --force "$LTR_PEEL_SIF.tmp" "docker://$LTR_PEEL_IMAGE"
  mv "$LTR_PEEL_SIF.tmp" "$LTR_PEEL_SIF"
  pulled=1
fi

$PRINTE printe --version
echo "LTR_peel commit: $($APPTAINER inspect --labels "$LTR_PEEL_SIF" | awk '/image.revision/ {print $2}')"
if (( pulled )); then end_step; else echo "== step 00: already done (both images are here)"; fi
