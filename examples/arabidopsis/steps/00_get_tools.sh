#!/usr/bin/env bash
# Step 0: download the two container images that hold every tool (PrinTE with R
# and samtools; LTRquest), then print their versions.
set -euo pipefail
source "$(dirname "$0")/../config.sh"
start_step 00 "get the tools"

# Each image is pulled once (about 1 GB each); an image that is already here is kept.
pulled=0
if [[ ! -s $PRINTE_SIF ]]; then
  apptainer pull --force "$PRINTE_SIF.tmp" "docker://$PRINTE_IMAGE"
  mv "$PRINTE_SIF.tmp" "$PRINTE_SIF"
  pulled=1
fi
if [[ ! -s $LTRQUEST_SIF ]]; then
  apptainer pull --force "$LTRQUEST_SIF.tmp" "docker://$LTRQUEST_IMAGE"
  mv "$LTRQUEST_SIF.tmp" "$LTRQUEST_SIF"
  pulled=1
fi

$PRINTE printe --version
echo "LTRquest commit: $(apptainer inspect --labels "$LTRQUEST_SIF" | awk '/image.revision/ {print $2}')"
if (( pulled )); then end_step; else echo "== step 00: already done (both images are here)"; fi
