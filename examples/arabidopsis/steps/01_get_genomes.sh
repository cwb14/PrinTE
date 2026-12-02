#!/usr/bin/env bash
# Step 1: download each species' chromosomes from NCBI into work/genomes/<tip>.fa
# and check every record against the checksum in data/accessions.tsv.
set -euo pipefail
source "$(dirname "$0")/../config.sh"
start_step 01 "get the genomes"
mkdir -p genomes && cd genomes

# Checksum (md5) of one record's sequence, upper-cased and without line breaks, so
# it does not depend on line length or on lower-case (soft-masked) repeats.
seq_md5() {
  awk -v id="$2" '/^>/ {keep = (substr($1, 2) == id); next} keep' "$1" | tr -d '\n' | tr a-z A-Z | md5sum | cut -c 1-32
}

new=0
for tip in "${SPECIES[@]}"; do
  accessions=$(awk -F'\t' -v sp="$tip" '$1 == sp {print $2}' "$ACCESSIONS")
  if [[ -z $accessions ]]; then
    if [[ ! -s $tip.fa ]]; then
      echo "ERROR: $tip has no accession in $ACCESSIONS and there is no work/genomes/$tip.fa. Put your own genome there." >&2
      exit 1
    fi
    echo "$tip: using your own work/genomes/$tip.fa (not in $ACCESSIONS, so not checked)"
  else
    if [[ ! -s $tip.fa ]]; then
      echo "$tip: downloading" $accessions
      for acc in $accessions; do
        echo ">$acc"
        curl -sSf --retry 3 "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=$acc&rettype=fasta&retmode=text" | grep -v '^>' || true
        sleep 0.4    # NCBI allows 3 requests per second
      done > "$tip.fa.tmp"
      rm -f "$tip.fa.fai"
      mv "$tip.fa.tmp" "$tip.fa"
      new=1
    fi
    while read -r acc md5; do
      if [[ $(seq_md5 "$tip.fa" "$acc") != "$md5" ]]; then
        rm -f "$tip.fa" "$tip.fa.fai"
        echo "ERROR: $tip record $acc does not match its checksum: download incomplete; rerun step 1" >&2
        exit 1
      fi
    done < <(awk -F'\t' -v sp="$tip" '$1 == sp {print $2, $3}' "$ACCESSIONS")
  fi
  if [[ ! -s $tip.fa.fai ]]; then
    $PRINTE samtools faidx "$tip.fa" --fai-idx "$tip.fa.fai.tmp"
    mv "$tip.fa.fai.tmp" "$tip.fa.fai"
    new=1
  fi
  awk -v sp="$tip" '{n++; bp += $2} END {printf "%s\t%d record(s)\t%.2f Mb\n", sp, n, bp / 1e6}' "$tip.fa.fai"
done

# Our full results for Step 10 too, so that a cluster job can run Steps 2 to 10 without internet
rc=0
get_full_results || rc=$?
case $rc in
  2) echo "Our full results for Step 10 are not published for this version yet. Step 10 will score your own runs alone." ;;
  3) echo "Could not download our full results for Step 10 (no internet here?). Step 10 will try again." ;;
  4) echo "Our full results for Step 10 failed their checksum and were deleted. Step 10 will download them again." ;;
esac

if (( new )); then end_step; else echo "== step 01: already done (every checksum matches)"; fi
