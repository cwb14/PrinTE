#!/usr/bin/env bash
# Step 0: download the two container images that hold every tool (PrinTE with R
# and samtools; LTR_peel), then print their versions.
set -euo pipefail
source "$(dirname "$0")/../config.sh"
check_platform
start_step 00 "get the tools"

# The PrinTE checkout this tutorial sits in, if it does: when PrinTE's image for this
# version is not published yet, the step builds it from that checkout's code instead.
REPO=$(cd "$EXAMPLE_DIR/../.." && pwd -P)
OUT=$(mktemp)
trap 'rm -f "$OUT"' EXIT

# published IMAGE: 0 if ghcr.io holds IMAGE, 1 if ghcr.io says it does not, 2 if that
# could not be checked (no network, or an image from another registry).
published() {
  local repo=${1#ghcr.io/} token code
  [[ $1 == ghcr.io/*:* ]] || return 2
  token=$(curl -fsS --max-time 30 "https://ghcr.io/token?scope=repository:${repo%:*}:pull" 2> /dev/null |
          sed -n 's/.*"token":"\([^"]*\)".*/\1/p') || return 2
  [[ -n $token ]] || return 2
  code=$(curl -sS -o /dev/null -w '%{http_code}' --max-time 30 -I -H "Authorization: Bearer $token" \
         -H 'Accept: application/vnd.oci.image.index.v1+json, application/vnd.oci.image.manifest.v1+json, application/vnd.docker.distribution.manifest.list.v2+json, application/vnd.docker.distribution.manifest.v2+json' \
         "https://ghcr.io/v2/${repo%:*}/manifests/${repo##*:}" 2> /dev/null) || return 2
  case $code in 200) return 0 ;; 404) return 1 ;; *) return 2 ;; esac
}

# logged CMD...: run CMD, showing its output and keeping a copy in $OUT; return its status.
logged() {
  local rc
  set +e
  "$@" 2>&1 | tee "$OUT"
  rc=${PIPESTATUS[0]}
  set -e
  return "$rc"
}

# quietly CMD...: like logged, but the output goes only to $OUT and this step's log. A build
# prints over a thousand lines, with warnings that are normal on clusters ('nodev' on /tmp,
# pip run as root), which would bury anything that matters.
quietly() {
  local rc
  set +e
  "$@" 2>&1 | tee "$OUT" >> "$WORK/logs/$STEP.log"
  rc=${PIPESTATUS[0]}
  set -e
  return "$rc"
}

# explain WHAT REACHABLE: say in plain words why WHAT ("downloading <image>" or "building
# <image>") failed, and stop. REACHABLE is published's status for that image.
explain() {
  local lines
  if grep -qiE 'quota|no space left' "$OUT"; then
    lines=("The disk filled up while $1. Apptainer keeps downloads in ~/.apptainer/cache and" \
           "builds in /tmp, both small on many clusters. Point them at a folder with a few GB" \
           "free, then rerun:" \
           "    export APPTAINER_CACHEDIR=/big/folder/cache APPTAINER_TMPDIR=/big/folder/tmp")
  elif (( $2 == 2 )); then
    lines=("This computer could not reach ghcr.io, where the images are kept. On many clusters" \
           "only the login nodes have internet access: run this step there" \
           "(bash run_all.sh --until 00), then the rest wherever you like.")
  else
    lines=("Apptainer stopped while $1; its message is above. Rerun to try again. If it" \
           "fails the same way, open an issue at https://github.com/cwb14/PrinTE/issues and" \
           "paste work/logs/00.log.")
  fi
  printf '%s\n' "" "${lines[@]}" "Nothing else was changed." >&2
  exit 1
}

# The two ways to get an image into $sif.tmp: download $image, or build PrinTE's image from
# this checkout (FLAGS: --ignore-subuid, which a host that lists you in /etc/subuid but
# lacks newuidmap needs).
pull() {
  $APPTAINER pull --force "$sif.tmp" "docker://$image"
}
build() {
  (cd "$REPO" && LD_PRELOAD='' $APPTAINER build --fakeroot "$@" --force "$sif.tmp" containers/printe.def)
}

# get SIF IMAGE: put IMAGE in SIF, unless SIF is already there. Kept under a temporary
# name until it is complete.
get() {
  local sif=$1 image=$2 version rc
  [[ -s $sif ]] && return 0
  pulled=1
  rc=0; published "$image" || rc=$?
  if (( rc != 1 )); then
    logged pull || explain "downloading $image" "$rc"
  elif [[ $image == "$PRINTE_IMAGE" && -f $REPO/containers/printe.def ]] &&
       version=$(sed -n 's/^__version__ = "\(.*\)"/\1/p' "$REPO/src/printe/__init__.py" 2> /dev/null) &&
       [[ $image == *:"$version" ]]; then
    printf '%s\n' "PrinTE $version has no published image yet, so this step builds one from the code" \
      "in $REPO instead: about 20 minutes and 3 GB of disk, once." \
      "Its output goes to work/logs/00.log (to watch it: tail -f work/logs/00.log)."
    quietly build || { grep -q newuidmap "$OUT" && quietly build --ignore-subuid; } ||
      { echo "The end of the build's output:"; tail -n 30 "$OUT"
        explain "building PrinTE's image from $REPO/containers/printe.def" 0; }
  else
    printf '%s\n' >&2 "" \
      "The image $image is not published, so it cannot be downloaded. This is not a" \
      "problem with your computer or with Apptainer. Nothing was changed." \
      "- If you have this image as a .sif file, point to it:  PRINTE_SIF=/path/to/printe.sif bash run_all.sh" \
      "  (or LTR_PEEL_SIF=... for LTR_peel's)." \
      "- To build PrinTE's image yourself, run 'make apptainer' in a PrinTE checkout of the same version." \
      "- Otherwise open an issue at https://github.com/cwb14/PrinTE/issues."
    exit 1
  fi
  mv "$sif.tmp" "$sif"
}

pulled=0
get "$PRINTE_SIF" "$PRINTE_IMAGE"
get "$LTR_PEEL_SIF" "$LTR_PEEL_IMAGE"

$PRINTE printe --version
echo "LTR_peel commit: $($APPTAINER inspect --labels "$LTR_PEEL_SIF" | awk '/image.revision/ {print $2}')"
if (( pulled )); then end_step; else echo "== step 00: already done (both images are here)"; fi
