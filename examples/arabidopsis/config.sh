# shellcheck shell=bash disable=SC2034
# (This file is sourced; the settings it defines are used by the scripts that source it.)
# Settings for the Arabidopsis tutorial. This is the only file you edit to run
# the tutorial on your own species. Every value can also be set for one run from
# the shell, e.g.  THREADS=32 bash run_all.sh
# A changed setting reaches only steps that have not run yet: to redo a step, delete
# the work/ folders it and the later steps wrote (or all of work/).

# The folder holding this file. Every result goes into its work/ subfolder.
EXAMPLE_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd -P)
WORK=$EXAMPLE_DIR/work

# ---- Species ------------------------------------------------------------------
# Tip labels of the dated tree. Each is also a genome file name: <tip>.fa
# shellcheck disable=SC2206  # the space-separated setting is split into words on purpose
SPECIES=(${SPECIES[*]:-Atha Aare Ahal Alyr Chis})
# shellcheck disable=SC2206  # split on purpose, as above
ANCESTOR=(${ANCESTOR[*]:-Chis Atha})  # the simulation starts at the common ancestor of these two tips
TARGET=${TARGET:-Chis}                # and evolves it toward this present-day species
# Input files; give full paths (the steps run inside work/)
TREE=${TREE:-$EXAMPLE_DIR/data/arab_At4.time.nwk}       # dated tree, branch lengths in millions of years
ACCESSIONS=${ACCESSIONS:-$EXAMPLE_DIR/data/accessions.tsv}  # NCBI records per species, with checksums
# Proteins of a related species, so LTR_peel can recognize LTR retrotransposon
# (LTR-RT) genes. Default: A. thaliana's, which step 3 copies out of the PrinTE image.
PROTEINS=${PROTEINS:-$WORK/ltr/TAIR10.pep.fa.gz}

# ---- Biology ------------------------------------------------------------------
GEN_TIME=${GEN_TIME:-1}               # years per generation
MUT_RATE=${MUT_RATE:-7e-9}            # substitutions per bp per generation
TSTV=${TSTV:-2.0}                     # transition/transversion ratio

# ---- The ancestor genome (burn-in) --------------------------------------------
CDS_PERCENT=${CDS_PERCENT:-20}        # % of the ancestor genome made of genes (coding sequence)
FRAG_PERCENT=${FRAG_PERCENT:-30}      # % made of TE fragments
FILLER=${FILLER:-MITE/DTA}            # TE superfamily (class/superfamily) that supplies those fragments

# ---- The search for TE insertion and deletion rates ---------------------------
SIZE_TOL=${SIZE_TOL:-0.02}            # a run is on target if its final genome is within 2% of TARGET's size
N_RUNS=${N_RUNS:-10}                  # evolving runs per round (with FULL=1, round 0 has at least 30)
N_REANNOTATE=${N_REANNOTATE:-2}       # finished runs whose LTR-RTs step 9 finds again
ST=${ST:-445000}                      # generations between saved genomes (snapshots); step 8 adjusts it
                                      # slightly so the branch is a whole number of snapshots
FULL=${FULL:-0}                       # 0: tutorial ranges, one round. 1: wide ranges, rounds until 200 runs are on target
# Ranges searched. Rates: insertions or deletions per bp per generation, from upper
# to lower. Solo-LTR % (share of deleted LTR-RTs that leave one LTR behind) and
# length bias (how much faster long TEs are deleted): start, end, step.
FULL_INS=${FULL_INS:-"1e-9 1e-17"}
FULL_DEL=${FULL_DEL:-"1e-9 1e-17"}
FULL_SR=${FULL_SR:-"5 95 5"}
FULL_K=${FULL_K:-"0 10 1"}
# Scoring weights, in this order: LTR-RT count, LTR-RT bp, age distribution, genome size.
# A run's Composite is the weighted sum of its distances from TARGET; lower is closer.
ALPHAS=${ALPHAS:-"0 0 10 1"}
# Narrowed ranges for the tutorial run: the region holding the 20 best fits of our full
# search, widened by 0.25 decades (rates) or one step (solo-LTR %, length bias).
DEMO_INS=${DEMO_INS:-"2.6e-11 7.4e-12"}
DEMO_DEL=${DEMO_DEL:-"3.7e-11 1e-17"}
DEMO_SR=${DEMO_SR:-"10 95 5"}
DEMO_K=${DEMO_K:-"0 10 1"}

# ---- Computer -----------------------------------------------------------------
THREADS=${THREADS:-16}
SEED=${SEED:-7}                       # random seed: the same seed gives the same simulated genomes

# ---- Software: two container images -------------------------------------------
PRINTE_IMAGE=ghcr.io/cwb14/printe:1.0.4
LTR_PEEL_IMAGE=ghcr.io/cwb14/ltr_peel:sha-fa36482
PRINTE_SIF=${PRINTE_SIF:-$EXAMPLE_DIR/printe.sif}
LTR_PEEL_SIF=${LTR_PEEL_SIF:-$EXAMPLE_DIR/ltr_peel.sif}
# Apptainer lets a container see only your home folder and the current folder.
# BINDS adds this tutorial's folder; add every folder that holds your own input
# files, comma-separated, e.g. BINDS=$EXAMPLE_DIR,/data/genomes
BINDS=${BINDS:-$EXAMPLE_DIR}
PRINTE="apptainer exec -B $BINDS $PRINTE_SIF"
LTR_PEEL="apptainer exec -B $BINDS $LTR_PEEL_SIF"
KMER2LTR="apptainer exec -B $BINDS $LTR_PEEL_SIF env PYTHONPATH=/opt/ltr_peel/tools/Kmer2LTR/src python -m kmer2ltr"

# ---- Used by the step scripts; no need to edit --------------------------------
for path in "$EXAMPLE_DIR" "$BINDS" "$PRINTE_SIF" "$LTR_PEEL_SIF"; do
  if [[ $path == *" "* ]]; then
    echo "ERROR: '$path' contains a space; the tutorial folder, BINDS and the images need paths without spaces" >&2
    exit 1
  fi
done

# fit_snapshots GE ST: make the GE generations a whole number of snapshots of about ST
# generations each: n = round(GE / ST) (at least 1), then ST = round(GE / n) and
# GE = n x ST. Prints "n ST GE".
fit_snapshots() {
  awk -v ge="$1" -v st="$2" 'BEGIN {n = int(ge / st + 0.5); if (n < 1) n = 1; st = int(ge / n + 0.5); printf "%.0f %.0f %.0f\n", n, st, n * st}'
}

# start_step NN "what it does" [OUTPUT...]: go to work/, log everything to
# work/logs/NN.log, print the start line, and stop with "already done" when every
# OUTPUT (a path under work/) exists.
start_step() {
  STEP=$1
  local what=$2 f
  shift 2
  mkdir -p "$WORK/logs"
  cd "$WORK" || exit 1
  exec > >(tee -a "logs/$STEP.log") 2>&1
  echo "== step $STEP: $what ($(date '+%F %T'))"
  if (( $# )); then
    for f in "$@"; do [[ -s $f ]] || return 0; done
    echo "== step $STEP: already done"
    exit 0
  fi
}

# end_step: print the done line with the time the step took.
end_step() {
  echo "== step $STEP done in $((SECONDS / 60)) min"
}
