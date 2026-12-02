#!/bin/bash
# shellcheck disable=SC2181  # `if [ $? -ne 0 ]` after each step is this script's error
                            # idiom; it lets each failure name the step that produced it.
# shellcheck disable=SC2207  # the suggested `mapfile` is bash 4+; macOS ships bash 3.2.
###############################################################################
# PrinTE.sh
#
# Forward, per-generation simulator of transposable-element genome evolution.
#
# Phase 1 (burn-in) builds a synthetic starting genome seeded with genes and TEs.
# It is skipped when the user supplies --fasta/--bed, or resumes with --continue.
#
# Phase 2 loops over generations: mutate the genome -> insert TEs -> mutate the new TEs
# for the part of the step after their insertion -> excise -> rebuild the TE library,
# writing gen<N>_final.{fasta,bed,lib} for every sampled generation.
# Post-processing then dates the LTR-RTs and draws the summary figures.
#
# The per-step work lives in the printe Python package under src/, invoked here as
# 'python -m printe.<module>'. src/ is put on PYTHONPATH below so this runs from
# a plain clone as well as from an installed package.
#
# Run with -h for the full option list.
###############################################################################

# --- Determine directories ---
TOOL_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" &>/dev/null && pwd)"

# Run the bundled package whether or not PrinTE has been pip-installed. The :+ guard
# keeps an unset PYTHONPATH from turning into a leading colon, which would put the
# working directory on the import path.
PYTHONPATH="${TOOL_DIR}/src${PYTHONPATH:+:${PYTHONPATH}}"
export PYTHONPATH

# Ask Python where the package landed rather than guessing from this script's location:
# in a checkout that is <repo>/src/printe, but an install puts the script in
# <prefix>/share/printe and the package in site-packages. The data files and the
# ltr_mutator source travel with the package either way.
PKG_DIR="$(python -c 'import printe, pathlib; print(pathlib.Path(printe.__file__).parent)' 2>/dev/null)"
if [[ -z "$PKG_DIR" ]]; then
  echo "Error: cannot import the printe package. Run this script in place in a clone of PrinTE," >&2
  echo "       or install PrinTE as the README says, e.g. from source:" >&2
  echo "         git clone https://github.com/cwb14/PrinTE.git && cd PrinTE" >&2
  echo "         mamba env create -f environment.yml && conda activate PrinTE && pip install -e ." >&2
  exit 1
fi

# ltr_mutator is compiled on first use rather than shipped; see Makefile. A conda or
# container install already put it on PATH, so look there before building anything.
# Whatever PrinTE builds or downloads goes in its own directory, or under $PRINTE_CACHE
# when that is set, e.g. for a read-only install.
if [[ -n "${PRINTE_MUTATOR_DIR:-}" ]]; then
  BIN_DIR="${PRINTE_MUTATOR_DIR}"
else
  BIN_DIR="${PRINTE_CACHE:-${TOOL_DIR}}/bin"
fi

# Kmer2LTR dates the LTR-RTs in post-processing. PrinTE runs the original Kmer2LTR.py,
# kept on Kmer2LTR's legacy branch; its main branch is a rewrite with a different
# command line and output. The Dockerfile reads this line to build the same commit in.
KMER2LTR_REF=bf617bdb9a3c8a21a37ca81624ac56d8faacaffb
KMER2LTR_DIR="${PRINTE_CACHE:-${TOOL_DIR}}/Kmer2LTR"

# --- Check the OS is one we build for ---
OS="$(uname)"

# Genome size in bases (headers and newlines excluded), portable across Linux/macOS.
fasta_bases() { grep -v '^>' "$1" | tr -d '\n\r' | wc -c | tr -d ' '; }
case "$OS" in
  Darwin|Linux)
    ;;
  *)
    echo "Error: Unsupported OS '$OS'. Only macOS (Darwin) or Linux are supported." >&2
    exit 1
    ;;
esac
# Where the mutator comes from: a binary the user chose (PRINTE_MUTATOR, or ltr_mutator on
# PATH, e.g. from a conda package), else PrinTE's own build, the only one it rebuilds.
# PrinTE's own build is known by where it is, bin/ of this checkout or BIN_DIR, also when
# PATH leads to it: Nextflow puts a pipeline's bin/ on PATH.
mutator_source=""
mutator_on_path="$(command -v ltr_mutator 2>/dev/null)"
if [[ -n "${PRINTE_MUTATOR:-}" ]]; then
  mutator_exec="${PRINTE_MUTATOR}"
  mutator_source="PRINTE_MUTATOR"
elif [[ -n "$mutator_on_path" && "$mutator_on_path" -ef "${TOOL_DIR}/bin/ltr_mutator" ]]; then
  mutator_exec="${TOOL_DIR}/bin/ltr_mutator"
elif [[ -n "$mutator_on_path" && "$mutator_on_path" -ef "${BIN_DIR}/ltr_mutator" ]]; then
  mutator_exec="${BIN_DIR}/ltr_mutator"
elif [[ -n "$mutator_on_path" ]]; then
  mutator_exec="$mutator_on_path"
  mutator_source="PATH"
else
  mutator_exec="${BIN_DIR}/ltr_mutator"
fi

# --- Make sure ltr_mutator is built and runnable; build it if not ---
# The binary is compiled on first use rather than shipped, so a clone works on any
# libc without carrying a platform-specific blob. Called once after LOG/ERR exist.
# The interface this script drives; a binary built from another version of the source
# reports another one. PrinTE's own build is then rebuilt; a binary the user chose is
# never overwritten, and the run stops instead.
MUTATOR_API="ltr_mutator api 3"
ensure_mutator() {
  local bin="${mutator_exec}"
  local src="${PKG_DIR}/cpp/ltr_mutator.cpp"

  # Probe it. Anything that fails before main() runs - a missing file, a wrong ELF
  # class, a GLIBC mismatch - shows up either as a loader message or as exit 126/127.
  local probe_out probe_exit api problem=""
  probe_out=$( "$bin" </dev/null 2>&1 )
  probe_exit=$?

  if echo "$probe_out" | grep -qiE \
       'not found|cannot execute|exec format|no such file|illegal instruction|GLIBC|version.*required'; then
    problem="does not run here"
  elif [[ $probe_exit -eq 126 || $probe_exit -eq 127 ]]; then
    problem="does not run here"  # not executable, or not there at all
  else
    api="$("$bin" -version 2>/dev/null </dev/null | head -n 1)"
    if [[ "$api" == "$MUTATOR_API" ]]; then
      echo "Mutator binary OK: ${bin}" | detail
      return 0
    fi
    problem="reports '${api:-no version}'"
  fi

  if [[ -n "$mutator_source" ]]; then
    local fix="unset PRINTE_MUTATOR to let PrinTE build its own"
    [[ "$mutator_source" == PATH ]] && fix="set PRINTE_MUTATOR to an ltr_mutator that does"
    echo "Error: the ltr_mutator from ${mutator_source} (${bin}) ${problem}, and PrinTE needs one" \
         "that reports '${MUTATOR_API}': rebuild it (make ltr-mutator MUTATOR=${bin}), or ${fix}." \
      | tee -a "$ERR"
    exit 1
  fi
  if [[ "$problem" == reports* ]]; then
    echo "Mutator at ${bin} ${problem}, not '${MUTATOR_API}'; rebuilding it." | tee -a "$LOG"
  fi

  echo "Building ltr_mutator from ${src}" | tee -a "$LOG"
  if [[ ! -f "$src" ]]; then
    echo "Error: Source file '${src}' not found. Cannot build ltr_mutator." | tee -a "$ERR"
    exit 1
  fi
  local bin_dir fix
  bin_dir="$(dirname "$bin")"
  if ! mkdir -p "$bin_dir" 2>/dev/null || [[ ! -w "$bin_dir" ]]; then
    # PRINTE_CACHE only helps when it is what chose this location.
    fix="set PRINTE_MUTATOR to a working ltr_mutator"
    [[ "$bin" == "${BIN_DIR}/ltr_mutator" && -z "${PRINTE_MUTATOR_DIR:-}" ]] &&
      fix+=", or PRINTE_CACHE to a writable directory"
    echo "Error: no working ltr_mutator at ${bin}, and ${bin_dir} is not writable to build" \
         "one there; ${fix}." | tee -a "$ERR"
    exit 1
  fi

  # Prefer the Makefile so the compiler flags live in exactly one place. It runs in
  # TOOL_DIR, so name the target by its absolute path. -B because the binary just failed
  # its probe: one built on a machine with another C library still looks up to date.
  # make splits a target at spaces and gives other characters special meanings, so a
  # target path with anything else in it is compiled directly instead.
  local target make_safe='^[A-Za-z0-9._/+,@~-]+$'
  target="$(cd "$bin_dir" && pwd)/$(basename "$bin")"
  if [[ "$target" =~ $make_safe ]] && command -v make &>/dev/null && [[ -f "${TOOL_DIR}/Makefile" ]]; then
    if make -B -C "${TOOL_DIR}" ltr-mutator MUTATOR="$target" >> "$LOG" 2>> "$ERR"; then
      check_built_mutator "$bin"
      echo "Build succeeded." | detail
      return 0
    fi
    echo "make failed; falling back to a direct compile." | detail
  fi

  # The compiler writes a temporary file, renamed into place once complete, as the
  # Makefile does, so a run sharing this binary never executes a half-written one.
  local cxx tmp_bin="${bin}.tmp$$"
  local -a build_cmd
  if [[ "$OS" == "Darwin" ]]; then
    # macOS compilers have no OpenMP library of their own: use the conda environment's,
    # else Homebrew's libomp, as the Makefile does.
    cxx="${CXX:-clang++}"
    local omp=""
    local -a omp_lib
    if [[ -n "${CONDA_PREFIX:-}" && -f "${CONDA_PREFIX}/include/omp.h" ]]; then
      omp="$CONDA_PREFIX"
    else
      omp="$(brew --prefix libomp 2>/dev/null)"
    fi
    if [[ -z "$omp" || ! -f "${omp}/include/omp.h" ]]; then
      echo "Error: building ltr_mutator needs OpenMP (libomp), and none was found. Run PrinTE" \
           "inside its conda environment (conda activate PrinTE), which includes it, or" \
           "install it with Homebrew: brew install libomp." | tee -a "$ERR"
      exit 1
    fi
    if [[ -f "${omp}/lib/libomp.a" ]]; then
      omp_lib=("${omp}/lib/libomp.a")
    else
      omp_lib=("-L${omp}/lib" -lomp "-Wl,-rpath,${omp}/lib")
    fi
    build_cmd=("$cxx" -std=c++17 -O3 -Xpreprocessor -fopenmp "-I${omp}/include" "$src" -o "$tmp_bin" "${omp_lib[@]}")
  else
    cxx="${CXX:-g++}"
    if ! command -v "$cxx" &>/dev/null; then
      echo "Error: '${cxx}' is not on PATH. Install a C++ compiler, e.g. 'mamba install cxx-compiler'." | tee -a "$ERR"
      exit 1
    fi
    build_cmd=("$cxx" -std=c++17 -O3 -fopenmp "$src" -o "$tmp_bin")
  fi

  echo "Running: $(printf '%q ' "${build_cmd[@]}")" | detail
  if "${build_cmd[@]}" >> "$LOG" 2>> "$ERR" && mv -f "$tmp_bin" "$bin"; then
    check_built_mutator "$bin"
    echo "Build succeeded." | detail
  else
    rm -f "$tmp_bin"
    echo "Error: Building ltr_mutator failed. See ${ERR} for details." | tee -a "$ERR"
    exit 1
  fi
}

# A freshly built mutator must report the interface this script drives.
check_built_mutator() {
  local api
  api="$("$1" -version 2>/dev/null </dev/null | head -n 1)"
  if [[ "$api" != "$MUTATOR_API" ]]; then
    echo "Error: the ltr_mutator built from ${PKG_DIR}/cpp/ltr_mutator.cpp reports" \
         "'${api:-no version}', not '${MUTATOR_API}'; PrinTE.sh and its package come from" \
         "different versions of PrinTE." | tee -a "$ERR"
    exit 1
  fi
}

# --- Make sure the pinned Kmer2LTR is present; clone it if not ---
# Called before the simulation starts, so a missing network or an unwritable directory
# fails at once instead of after the whole run.
ensure_kmer2ltr() {
  if [[ ! -d "${KMER2LTR_DIR}" ]]; then
    if ! command -v git &>/dev/null; then
      echo "Error: PrinTE needs git to fetch Kmer2LTR into ${KMER2LTR_DIR}, and git is not" \
           "on PATH. Install it, or drop --postproc." | tee -a "$ERR"
      exit 1
    fi
    echo "Cloning Kmer2LTR into ${KMER2LTR_DIR}" | tee -a "$LOG"
    # Clone beside the target and rename it into place, so a run started alongside this
    # one never sees a half-made clone. os.rename refuses to replace a finished copy, so
    # if another run gets there first, its copy is kept and this one is dropped.
    local tmp=""
    if ! { mkdir -p "$(dirname "${KMER2LTR_DIR}")" &&
           tmp="$(mktemp -d "${KMER2LTR_DIR}.XXXXXX")" &&
           GIT_TERMINAL_PROMPT=0 git clone --quiet https://github.com/cwb14/Kmer2LTR.git "$tmp" &&
           git -C "$tmp" checkout --quiet "${KMER2LTR_REF}"; } >> "$LOG" 2>> "$ERR"; then
      [[ -n "$tmp" ]] && rm -rf "$tmp"
      echo "Error: could not clone Kmer2LTR into ${KMER2LTR_DIR}. That needs network access" \
           "and a writable directory: set PRINTE_CACHE to another one, or drop" \
           "--postproc." | tee -a "$ERR"
      exit 1
    fi
    python -c 'import os, sys; os.rename(sys.argv[1], sys.argv[2])' "$tmp" "${KMER2LTR_DIR}" \
      2>/dev/null || rm -rf "$tmp"
  fi
  if [[ ! -f "${KMER2LTR_DIR}/Kmer2LTR.py" ]]; then
    echo "Error: ${KMER2LTR_DIR} is not the Kmer2LTR that PrinTE runs (no Kmer2LTR.py)." \
         "Switch it with 'git -C ${KMER2LTR_DIR} checkout ${KMER2LTR_REF}', or delete it and" \
         "PrinTE will clone that version." | tee -a "$ERR"
    exit 1
  fi
  # An older clone can lack flags PrinTE passes. Only a clone can say what it is: the copy
  # built into the container has no .git, and asking git elsewhere would find PrinTE's own
  # repo. PrinTE's clone at an earlier commit of the same branch, with no local edits, moves
  # to KMER2LTR_REF (a fast-forward); any other mismatch is pointed out.
  kmer2ltr_head=""
  [[ -e "${KMER2LTR_DIR}/.git" ]] && kmer2ltr_head="$(git -C "${KMER2LTR_DIR}" rev-parse HEAD 2>/dev/null)"
  if [[ -n "$kmer2ltr_head" && "$kmer2ltr_head" != "${KMER2LTR_REF}" ]] &&
     git -C "${KMER2LTR_DIR}" diff --quiet HEAD 2>/dev/null &&
     { git -C "${KMER2LTR_DIR}" cat-file -e "${KMER2LTR_REF}^{commit}" 2>/dev/null ||
       GIT_TERMINAL_PROMPT=0 git -C "${KMER2LTR_DIR}" fetch --quiet origin legacy >> "$LOG" 2>&1; } &&
     git -C "${KMER2LTR_DIR}" merge-base --is-ancestor "$kmer2ltr_head" "${KMER2LTR_REF}" 2>/dev/null &&
     git -C "${KMER2LTR_DIR}" checkout --quiet "${KMER2LTR_REF}" >> "$LOG" 2>&1; then
    echo "Kmer2LTR in ${KMER2LTR_DIR} moved from ${kmer2ltr_head:0:7} to ${KMER2LTR_REF:0:7}" >> "$LOG"
    kmer2ltr_head="${KMER2LTR_REF}"
  fi
  if [[ -n "$kmer2ltr_head" && "$kmer2ltr_head" != "${KMER2LTR_REF}" ]]; then
    echo "Warning: ${KMER2LTR_DIR} is at ${kmer2ltr_head:0:7}, not ${KMER2LTR_REF:0:7}, the Kmer2LTR" \
         "PrinTE is tested with. If LTR-RTs go undated, run: git -C ${KMER2LTR_DIR} fetch" \
         "origin legacy && git -C ${KMER2LTR_DIR} checkout ${KMER2LTR_REF}" | tee -a "$ERR"
  fi
}

# --- The run's private temporary folder: decompressed inputs, captured step output ---
# Made in the working directory on first use and removed on exit, as is the folder's lock.
run_tmp=""
LOCK=".printe.lock"
lock_taken=0
cleanup() {
  if [[ -n "$run_tmp" ]]; then
    rm -rf "$run_tmp"
  fi
  if [[ "$lock_taken" -eq 1 ]]; then
    rm -rf "$LOCK"
  fi
}
trap cleanup EXIT

# --- One run at a time in a folder ---
# Two runs in one folder (a job submitted twice) would overwrite each other's files. A run
# holds the folder by making the folder $LOCK, which mkdir does in one step, with the PID and
# host of its run in it; cleanup removes it, also after an interrupt. A lock whose run is gone
# from this host (one killed outright) is taken over; a run on another host cannot be seen
# from here, so its lock is named for the user to remove.
pid_alive() {
  # kill -0 fails for another user's process too; /proc or ps tell the two apart
  kill -0 "$1" 2>/dev/null || [[ -d "/proc/$1" ]] || ps -p "$1" >/dev/null 2>&1
}
# slurm_job_gone ID: true when Slurm says job ID is no longer queued or running. False when
# there is no squeue or it cannot answer (then the lock is kept, to be safe).
slurm_job_gone() {
  local out
  command -v squeue > /dev/null 2>&1 || return 1
  out="$(squeue -h -j "$1" -o %i 2>&1)"
  [[ -z "$out" || "$out" == *"Invalid job id"* ]]
}

take_lock() {
  local pid="" host="" job="" here_host attempt
  here_host="$(uname -n)"
  for attempt in 1 2; do
    if mkdir "$LOCK" 2>/dev/null; then
      lock_taken=1
      echo "$$ ${here_host} ${SLURM_JOB_ID:-}" > "${LOCK}/owner"
      return 0
    fi
    [[ -d "$LOCK" ]] ||
      die "cannot write in $(pwd); PrinTE writes into the folder you run it from. Run it from a folder of your own, e.g. mkdir my_run && cd my_run."
    # The owner file is missing only for a moment, while the run that made the lock writes it.
    read -r pid host job 2>/dev/null < "${LOCK}/owner"
    # A lock is stale when its run is gone: its PID is dead on this computer, or the Slurm
    # job that made it has ended (a job killed outright, or requeued on another node).
    if [[ "$attempt" -eq 1 && "$pid" =~ ^[0-9]+$ ]] &&
       { { [[ "$host" == "$here_host" ]] && ! pid_alive "$pid"; } ||
         { [[ -n "$job" ]] && { [[ "$job" == "${SLURM_JOB_ID:-}" && "$host" != "$here_host" ]] ||
                                 slurm_job_gone "$job"; }; }; }; then
      rm -rf "$LOCK"
      continue
    fi
    break
  done
  if [[ -z "$pid" ]]; then
    die "another PrinTE run is starting in this folder; wait for it or use another folder."
  elif [[ "$host" != "$here_host" ]]; then
    die "another PrinTE run (PID ${pid}, host ${host}) is using this folder; wait for it or use another folder. If that run is gone (its computer went down), delete ${LOCK} in this folder and start again."
  fi
  die "another PrinTE run (PID ${pid}, host ${host}) is using this folder; wait for it or use another folder."
}

make_run_tmp() {
  [[ -n "$run_tmp" ]] && return 0
  local dir
  if ! dir="$(mktemp -d "./printe_tmp.XXXXXX")"; then
    echo "Error: cannot create a temporary folder in $(pwd)." | tee -a "$ERR"
    exit 1
  fi
  run_tmp="$(cd "$dir" && pwd)"
}

# Sets $decompressed to a plain copy of the file in $1 when it is gzipped, else to $1.
# The copy goes in the run's temporary folder, so it never replaces a file of the
# user's, and it is removed on exit.
decompress_if_gz() {
  local file="$1" dir
  decompressed="$file"
  [[ "$file" == *.gz ]] || return 0
  make_run_tmp
  if ! dir="$(mktemp -d "${run_tmp}/input.XXXXXX")"; then
    echo "Error: cannot create a temporary folder in ${run_tmp}." | tee -a "$ERR"
    exit 1
  fi
  decompressed="${dir}/$(basename "$file" .gz)"
  echo "Decompressing ${file} to ${decompressed}" | detail
  if ! gunzip -c "$file" > "$decompressed"; then
    echo "Error decompressing ${file}" | tee -a "$ERR"
    exit 1
  fi
}

# --- What the terminal shows ---
# A milestone (each phase, each generation, how the run ended) goes to the terminal and
# the log:  echo ... | tee -a "$LOG". A detail (each step's command, files removed, counts
# and bookkeeping) goes to the log, and to the terminal only with --verbose:
# echo ... | detail. Warnings and errors always reach the terminal.
verbose=0
detail() { if [[ "$verbose" -eq 1 ]]; then tee -a "$LOG"; else cat >> "$LOG"; fi; }

# --- One step of the run, and what it tells the terminal ---
# run_step WHAT CMD [OUT [OK]] runs the command string CMD, as its "Running:" line shows it,
# with eval. Its output is appended to OUT (default: pipeline.log) and its error output to
# pipeline.error, as it runs. The lock keeps other runs out of this folder, so what the logs
# gain meanwhile is the step's own, read back from where they ended before it. A step that
# succeeds (exit 0, or a status in the list OK) shows its "Warning:" lines on the terminal.
# One that fails adds "Error running WHAT (exit N)" to pipeline.error, and shows that line on
# the terminal with the last lines the step wrote to explain itself (its error output, or its
# output when it wrote no error), or, when it ran out of memory, what to do about that.
# Returns the step's exit status.
size_of() { if [[ -f "$1" ]]; then wc -c < "$1" | tr -d ' '; else echo 0; fi; }

# The stamp of the processed TE library: checksums of the library as given (TE_lib) and of
# lib_clean.fa, and whether --ex_LTR was on. A run keeps it in its state once the library is
# processed; --continue makes lib_clean.fa again unless the stamp still holds. Empty when
# either file cannot be read.
library_stamp_now() {
  python - "$TE_lib" lib_clean.fa "$ex_ltr" <<'PY' 2>/dev/null
import hashlib
import sys

def checksum(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()

print(f"{checksum(sys.argv[1])} ex_LTR={sys.argv[3]} {checksum(sys.argv[2])}")
PY
}

# The last 5 lines of file $1 that are not blank, from byte $2 on.
last_words() { tail -c "+$(( $2 + 1 ))" "$1" 2>/dev/null | grep -v '^[[:space:]]*$' | tail -n 5; }

# The "Warning:" lines in $1 that the terminal has not shown yet in this run, at most 5 at a
# time: a step that warns about each of many rows would push everything else off the screen.
warned=""
show_warnings() {
  local line shown=0 more=0
  while IFS= read -r line; do
    [[ "$line" == Warning:* ]] || continue
    [[ $'\n'"$warned" == *$'\n'"$line"$'\n'* ]] && continue
    if (( shown < 5 )); then
      echo "$line" >&2
      warned+="${line}"$'\n'
      shown=$(( shown + 1 ))
    else
      more=$(( more + 1 ))
    fi
  done <<< "$1"
  if (( more > 0 )); then
    echo "(${more} more warnings in ${ERR})" >&2
  fi
}

# How to pick a run up after it stopped here, for the interrupt and out-of-memory messages.
resume_how() {
  if [[ "$burnin_only" -eq 1 || "$postproc_only" -eq 1 ]]; then
    echo "run the same command again"
  elif [[ -z "${birth_N0:-}" ]]; then
    echo "run the same command again, without --continue (the starting genome was not finished)"
  else
    echo "run the same command again with --continue added; finished generations are kept"
  fi
}

# Succeeds when a step that exited with status $1 ran out of memory, as its error output in
# file $2 from byte $3 on shows: killed outright (137, the kernel's out-of-memory killer, or
# a scheduler enforcing a memory limit), or an allocation that failed (Python's MemoryError,
# numpy's _ArrayMemoryError, C++'s bad_alloc, OpenBLAS's "Memory allocation", ENOMEM).
out_of_memory() {
  [[ "$1" -eq 137 ]] ||
    tail -c "+$(( $3 + 1 ))" "$2" 2>/dev/null |
      grep -qE 'MemoryError|bad_alloc|Memory allocation|Cannot allocate memory'
}
memory_advice() {
  echo "PrinTE needs about 4 times the genome's size in memory" \
       "(docs/troubleshooting.md#how-much-memory-do-i-need). Give it more memory, or fewer" \
       "threads (-t), then $(resume_how)."
}

run_step() {
  local what="$1" cmd="$2" out="${3:-$LOG}" ok="${4:-}" err_at out_at rc said
  err_at="$(size_of "$ERR")"
  out_at="$(size_of "$out")"
  eval "$cmd" >> "$out" 2>> "$ERR"
  rc=$?
  if [[ $rc -eq 0 || " $ok " == *" $rc "* ]]; then
    show_warnings "$(tail -c "+$(( err_at + 1 ))" "$ERR" | grep '^Warning:')"
    return "$rc"
  fi
  if out_of_memory "$rc" "$ERR" "$err_at"; then
    said="$(echo "Error running ${what} (exit ${rc}): it ran out of memory."; memory_advice)"
    echo "$said" >> "$ERR"
    printf '%s\n(full details: %s)\n' "$said" "$ERR" >&2
    return "$rc"
  fi
  said="$(last_words "$ERR" "$err_at")"
  [[ -n "$said" ]] || said="$(last_words "$out" "$out_at")"
  echo "Error running ${what} (exit ${rc})" >> "$ERR"
  {
    if [[ -n "$said" ]]; then
      echo "Error running ${what} (exit ${rc}):"
      sed 's/^/  /' <<< "$said"
    else
      echo "Error running ${what} (exit ${rc}); it gave no reason."
    fi
    echo "(full details: ${ERR})"
  } >&2
  return "$rc"
}

# Quote one word for a command string that is logged and then run with eval.
q() { printf '%q' "$1"; }

printe_version() { python -c 'import printe; print(printe.__version__)' 2>/dev/null || echo unknown; }

# A command-line error, reported before the logs are touched or any work starts.
die() {
  echo "Error: $*" >&2
  exit 1
}

# Whole numbers are read in decimal: drop leading zeros so bash never takes 010 for octal.
strip_zeros() {
  local v="${1#"${1%%[!0]*}"}"
  echo "${v:-0}"
}

# Option $2 sets variable $1 to the word after it ($3). A missing or empty value, or an option
# in its place (-t --continue), stops the run here, before anything is read or written. A
# value may start with a dash when a number follows it (-1, -5M), which the value checks
# then judge. Records the variable in $given, the options typed on this command line, and
# the option and value in $taken, with the number of words left after them ($taken_left).
taken=""
taken_left=-1
take() {
  if [[ $# -lt 3 || -z "$3" ]]; then
    die "$2 needs a value."
  fi
  if [[ "$3" =~ ^--?[A-Za-z] ]]; then
    if is_option "$3"; then
      die "$2 needs a value, not the option '$3'."
    fi
    die "$2 needs a value, not '$3', which reads as an option; give a file whose name starts with a dash as ./$3."
  fi
  printf -v "$1" '%s' "$3"
  given+="$1 "
  taken="$2 $3"
  taken_left=$(( $# - 3 ))
}

# Succeeds when $1 is one of PrinTE's options, as the help lists them.
is_option() { print_help | grep -qF -e " $1," -e " $1 "; }

# A word on the command line ($1, followed by the rest of it) that is no option of PrinTE's,
# explained for the ways other tools are told the same thing.
unknown_option() {
  local word="$1"
  case "$word" in
    -o|-out|-outdir|--out|--outdir|--output|--output_dir|--output-dir|--out_dir|--prefix)
      die "PrinTE has no ${word}: PrinTE writes into the folder it runs from. Make a folder and run printe from it: mkdir ${2:-my_run} && cd ${2:-my_run}." ;;
  esac
  if [[ "$word" == -*=* ]] && is_option "${word%%=*}"; then
    die "write ${word%%=*} ${word#*=}, with a space between the option and its value, not ${word}."
  fi
  if [[ "$word" != -* ]]; then
    if [[ "$taken" == "-F "* || "$taken" == "--fix "* ]] && [[ "${taken#* }" != *,?* && "$word" =~ ^[0-9.] &&
          "$taken_left" -eq $# ]]; then
      die "-F takes one value, the insertion and deletion rates joined by a comma: -F ${fix%,},${word} (got '${taken} ${word}')."
    fi
    if [[ "$word" =~ \.(fa|fasta|fna|fas|bed)(\.gz)?$ ]]; then
      die "'${word}' is not an option: give the genome with -f and its annotation with -b, e.g. printe -f genome.fa -b genome.bed -ge 20000 -st 10000 (printe -h lists every option)"
    fi
    if [[ "$taken_left" -eq $# ]]; then
      die "'${word}' follows ${taken}, but each option takes one value (printe -h lists every option)"
    fi
    die "'${word}' is not an option; options start with a dash (printe -h lists every option)"
  fi
  die "Unknown option: ${word} (printe -h lists every option)"
}

# Stops unless the value of variable $1, option $2, is of kind $3: count (a whole number,
# 0 or more), positive (a whole number above 0), real (a number, 0 or more), positive_real
# (a number above 0), number (any sign) or percent (a number from 0 to 100). Numbers may
# use e or E (1.3e-8); whole numbers lose their leading zeros, so bash never reads them as
# octal. A value kept from the run state says so.
check_value() {
  local var="$1" opt="$2" kind="$3" v="${!1}" what ok=1 from=""
  local num='^([0-9]+\.?[0-9]*|\.[0-9]+)([eE][-+]?[0-9]+)?$'
  local signed='^[-+]?([0-9]+\.?[0-9]*|\.[0-9]+)([eE][-+]?[0-9]+)?$'
  case "$kind" in
    count)         what="a whole number, 0 or more"
                   [[ "$v" =~ ^[0-9]{1,18}$ ]] || ok=0 ;;
    positive)      what="a whole number above 0"
                   [[ "$v" =~ ^[0-9]{1,18}$ && ! "$v" =~ ^0+$ ]] || ok=0 ;;
    real)          what="a number, 0 or more, such as 1e-8"
                   [[ "$v" =~ $num ]] || ok=0 ;;
    positive_real) what="a number above 0, such as 1.3e-8"
                   [[ "$v" =~ $num ]] && awk -v x="$v" 'BEGIN { exit !(x + 0 > 0) }' || ok=0 ;;
    number)        what="a number"
                   [[ "$v" =~ $signed ]] || ok=0 ;;
    percent)       what="a number from 0 to 100"
                   [[ "$v" =~ $num ]] && awk -v x="$v" 'BEGIN { exit !(x + 0 <= 100) }' || ok=0 ;;
  esac
  if [[ "$ok" -eq 0 ]]; then
    [[ " $inherited " == *" $var "* ]] && from=" (kept from ${STATE}; pass ${opt} to change it)"
    die "${opt} must be ${what} (got '${v}')${from}."
  fi
  if [[ "$kind" == count || "$kind" == positive ]]; then
    printf -v "$var" '%s' "$(strip_zeros "$v")"
  fi
}

# Prints the positive whole number in $1 without leading zeros; fails for anything else.
positive_int() {
  [[ "$1" =~ ^[0-9]{1,18}$ ]] || return 1
  local v
  v="$(strip_zeros "$1")"
  [[ "$v" != 0 ]] || return 1
  echo "$v"
}

# A genome-size bound in bp: plain bp, a decimal, or a k/kb, M/Mb or G/Gb suffix in
# either case, where 1G = 1e9 bp as for --size. Prints nothing for anything else.
size_bp() {
  python - "$1" <<'PY'
import re
import sys
from decimal import ROUND_HALF_UP, Decimal

m = re.fullmatch(r"(\d+(?:\.\d*)?|\.\d+)([kmg]b?)?", sys.argv[1], re.IGNORECASE)
if m:
    unit = {"": 1, "k": 10**3, "m": 10**6, "g": 10**9}[(m.group(2) or "")[:1].lower()]
    print(int((Decimal(m.group(1)) * unit).to_integral_value(ROUND_HALF_UP)))
PY
}

# Check the input files a run reads. Each must exist (a FASTA named name.fa may exist only
# as name.fa.gz, which is then decompressed), and none may resolve to a file this run writes
# or deletes in the working folder.
# Arguments: whether -cl was given, whether the burn-in runs, whether this is a fresh
# run, --step (0 without Phase 2), --generation_end, the first generation this run
# writes, then option/path pairs. Prints "path<TAB>absolute path" per input, in order.
check_inputs() {
  python - "$@" <<'PY'
import os
import re
import sys

clean_lib_given, burnin_runs, fresh = (a == "1" for a in sys.argv[1:4])
step, last, first = (int(a) for a in sys.argv[4:7])
phase2 = step > 0
pairs = sys.argv[7:]
here = os.path.realpath(".")
FASTA_INPUTS = ("--cds", "--TE_lib", "--clean_lib", "--fasta")  # the inputs PrinTE decompresses


def written(name):
    """True when this run writes or deletes ./name."""
    if name in ("pipeline.log", "pipeline.error"):
        return True
    if name in ("gene_selection.tsv", "cutpaste_debt.tsv", "napkin_estimate.tsv", "napkin_check.tsv"):
        return fresh or phase2  # a fresh run removes them, Phase 2 rewrites them
    if name in ("pipeline.report", "genome_size_trajectory.tsv", "printe_state.tsv"):
        return phase2
    if name in ("lib.txt", "lib_clean.fa"):
        return not clean_lib_given  # built from --TE_lib
    if name == "lib.fa":
        return not clean_lib_given or phase2  # built from --TE_lib, removed by Phase 2
    if name.startswith("backbone."):
        return burnin_runs or phase2  # built by the burn-in, removed by Phase 2
    if name.startswith("burnin."):
        return burnin_runs
    m = re.match(r"gen(\d+)_(final|mut|nest|newte|cutpaste_debt|start)\.", name)
    if m:
        if fresh and name.endswith(("_mut.txt", "_newte.txt", "_cutpaste_debt.tsv")):
            return True  # a fresh run removes them
        n = int(m.group(1))
        # the step before the first one written has its .lib removed (generation 0: a start
        # from --fasta/--bed writes gen0_start.bed, and gen0_newte.* for its flagged new TEs)
        return phase2 and n % step == 0 and first - step <= n <= last
    return False


links = [e.path for e in os.scandir(here) if e.is_symlink() and written(e.name)]
ok = True
for opt, path in zip(pairs[::2], pairs[1::2]):
    if "\t" in path or "\n" in path:
        print(f"Error: {opt} {path!r}: PrinTE cannot use a file name with a tab or a newline in "
              "it. Rename the file.", file=sys.stderr)
        ok = False
        continue
    if (opt in FASTA_INPUTS and not os.path.isfile(path) and not path.endswith(".gz")
            and os.path.isfile(path + ".gz")):
        path += ".gz"
    if not os.path.isfile(path):
        print(f"Error: {opt} {path}: no such file.", file=sys.stderr)
        ok = False
        continue
    real = os.path.realpath(path)
    named = os.path.join(os.path.realpath(os.path.dirname(os.path.abspath(path))),
                         os.path.basename(path))
    hits = [p for p in (named, real) if os.path.dirname(p) == here and written(os.path.basename(p))]
    hits += [p for p in links if os.path.realpath(p) == real]
    if hits:
        print(f"Error: {opt} {path}: PrinTE writes or deletes {os.path.basename(hits[0])} in "
              "this folder during the run. Copy the file to another name or folder and pass "
              "that instead.", file=sys.stderr)
        ok = False
        continue
    print(f"{path}\t{real}")
sys.exit(0 if ok else 1)
PY
}

# --- Help message function ---
print_usage() {
  cat <<EOF
PrinTE - a forward, per-generation simulator of transposable-element (TE) genome evolution.

Usage:
  printe [options]

Common workflows:
  # Build a burn-in genome only (synthetic genome + TEs), then stop:
  printe --burnin_only -sz 100Mb -cn 1 -P 4 -itp 10

  # Forward-evolve for 30,000 generations, sampling every 10,000:
  printe -sz 135Mb -cn 5 -P 20 -itp 21 -ir 1e-6 -dr 4e-6 -ge 30000 -st 10000 -t 8

  # Start from your own genome instead of a burn-in:
  printe -f genome.fasta -b genome.bed -i my_TE.lib -F 1e-9,1e-9 -ge 20000 -st 10000

  # Resume / extend a finished run (optionally with new rates):
  printe -ge 50000 -st 10000 -F 7e-11,1e-11 --continue

Most-used options:
  -sz -cn -P -itp     burn-in genome size / chromosomes / % CDS / % intact-TE
  -ge -st             total generations / generations per step   (required to evolve)
  -ir -dr   |   -F    variable rates (see -h)   OR   fixed per-bp rates (insertion,deletion)
  -m -TsTv -sr -k     DNA mutation rate / Ts:Tv / solo-LTR % / length-bias
  -f -b               start from an existing FASTA + BED (skip burn-in)
  --burnin_only       stop after the burn-in genome
  --continue          resume or extend the run here; options left out keep the run's values
  -t                  threads

Run 'printe -h' for the full option list.
EOF
}

print_help() {
  cat <<EOF
PrinTE - a forward, per-generation simulator of transposable-element (TE) genome evolution.
It builds (or imports) a starting genome, then repeatedly mutates the DNA, inserts new TEs,
and excises old ones, writing a genome FASTA + annotation BED + TE library per sampled generation.

Usage:
  printe [options]

Pipeline:  TE-library prep -> [Phase 1: burn-in genome] -> [Phase 2: generation loop] -> post-processing.
Phase 1 is skipped when you supply --fasta/--bed or --continue.

----------------------- EVOLUTION (Phase 2; required unless --burnin_only) -----------------------
  -ge,  --generation_end N     Total generations to simulate (must be a multiple of --step).
  -st,  --step N               Generations per loop. e.g. -ge 30000 -st 10000 samples 10k,20k,30k.

-------------------------------- BURN-IN GENOME (Phase 1) ----------------------------------------
  -sz,  --size SIZE            Genome size with a kb/Mb/Gb suffix (default: 400Mb).
  -cn,  --chr_number N         Number of chromosomes (default: 4). Work is parallel per chromosome.
  -c,   --cds FILE             CDS FASTA used as 'genes' (default: data/TAIR10.cds.fa.gz, 19,621 seqs).
  -P,   --cds_percent FLOAT    Target % of genome that is CDS        (mutually exclusive with -N).
  -N,   --cds_num N            Number of CDS to insert               (mutually exclusive with -P).
  -itp, --intact_TE_percent F  Target % genome as INTACT TE bp       (default: 20; excl. -itn).
  -itn, --intact_TE_num N      Number of INTACT TE insertions        (excl. -itp).
  -ftp, --frag_TE_percent F    Target % genome as FRAGMENTED TE bp   (default: 0; excl. -ftn).
  -ftn, --frag_TE_num N        Number of FRAGMENTED TE insertions    (excl. -ftp).
  -i,   --TE_lib FILE          TE library FASTA, RepeatMasker headers (default: data/maize_rice_arab_curated_TE.lib.gz).
  -cl,  --clean_lib FILE       Pre-cleaned TE library; skips library processing (alternative to -i).
  -r,   --TE_ratio FILE        Per-superfamily insertion weights (default: ratios.tsv).
  -tk,  --TE_mut_k FLOAT       Burn-in TE age-decay slope (default: 10; larger -> TEs look younger).
  -tmx, --TE_mut_Mmax FLOAT    Max burn-in TE divergence % (default: 20; use 0 to disable TE aging).
  -mb,  --mutation_bins FILE   Explicit TE age distribution (3-col bins); overrides -tk/-tmx.
  -bo,  --burnin_only          Build the burn-in genome and exit (no Phase 2; -ge/-st not needed).

------------------------------ TE RATES (choose Variable OR Fixed) -------------------------------
  Variable -- the expected events per generation scale with the evolving genome:
  -ir,  --insert_rate RATE     Insertions per generation per intact copy-and-paste TE (default: 1e-8).
  -dr,  --delete_rate RATE     Deletions per generation per unit of disrupted-gene weight (default: 1e-7).
  -br,  --birth_rate RATE      Births per generation per TE of the starting genome, copied from the
                               original library (default: 1e-8).
  -cpr, --cutpaste_reinsertion F  Expected re-insertions per cut-and-paste excision (default: 1.0
                               = conserve copy number; <1 net loss, >1 net amplification).
  Fixed -- constant per-base rates:
  -F,   --fix INS,DEL          Fixed insertion,deletion per bp per generation, e.g. -F 5e-9,1e-8.
  -dg,  --disable_genes        Forbid TE insertion into genes (Fixed mode only).

------------------ SELECTION, CHROMATIN & SOLO-LTR DYNAMICS (mostly Variable mode) ---------------
  -sc,  --sigma FLOAT          Spread of per-gene selective constraint (log-normal; default: 1.0).
  -sf,  --sel_coeff FLOAT      Bias deletion toward more deleterious insertions (default: 0 = off).
  -cbi, --chromatin_bias_insert F  Euchromatin (near-gene) insertion bias (default: 1.0).
  -cbd, --chromatin_bias_delete F  Euchromatin (near-gene) deletion  bias (default: 1.0).
  -cb,  --chromatin_buffer N       bp around genes treated as euchromatin (default: 10000).
  -pb,  --promoter-boundary N      bp up/downstream of genes where a TE overlap disrupts a gene (default: 0).
  -sr,  --solo_rate FLOAT      % chance an excised intact LTR-RT leaves a solo-LTR (default: 95).
  -k,   --k FLOAT              Length-bias slope for deletion; longer TEs lost faster, against the
                               library's 95th-percentile length (default: 1; 0 = off).

----------------------------------- INPUT / RESUME ----------------------------------------------
  -f,   --fasta FILE           Start-genome FASTA (skip burn-in; requires --bed).
  -b,   --bed FILE             Start-annotation BED (skip burn-in; requires --fasta).
  -x,   --continue             Resume or extend the run in the working directory from its last
                               completed generation. Give its -s and -st; the options you leave
                               out keep the run's values (library, ratios, rates; printe_state.tsv).

----------------------------------- DNA MUTATION ------------------------------------------------
  -m,   --mutation_rate RATE   Substitution rate per bp per generation (default: 1.3e-8).
  -TsTv,--TsTv FLOAT           Transition/transversion ratio (default: 1.0).

------------------------- GENOME-SIZE BOUNDS (optional early stop, Phase 2) ----------------------
  -mxgs,--max_size SIZE        Stop early once the projected size is confidently ABOVE SIZE (e.g. 1G).
  -mngs,--min_size SIZE        Stop early once the projected size is confidently BELOW SIZE (e.g. 100M).
                               SIZE is in bp, or takes a k, M or G suffix (1G = 1e9 bp), e.g. 1.5G.

------------------------------- OUTPUT / POST-PROCESSING -----------------------------------------
  -md,  --model {raw,K2P,JC69} Substitution model for LTR-RT dating (default: K2P).
  -pgs, --pergen_select N      How many generations get per-gen LTR-RT dating (default: 2 = first + last).
  -ex,  --ex_LTR               Drop library LTR-RTs that lack a detectable LTR.
                               A run ends with summary tables and plots (stat_*.tsv, *.pdf).
  -pp,  --postproc             Also date the LTR-RTs with Kmer2LTR and plot their ages (slow).
  -np,  --no_postproc          Stop after the final genome, with no tables or plots.
  -kt,  --keep_temps           Keep per-generation intermediate files.

--------------------------------------- GENERAL -------------------------------------------------
  -s,   --seed N               Random seed (default: 42).
  -t,   --threads N            Threads (default: 4).
        --verbose              Show every step's command on the terminal, as pipeline.log does.
  -h,   --help                 Show this help and exit.
  -v,   --version              Print the version and exit.

Examples:
  # Burn-in only: 100 Mb, 1 chromosome, 4% CDS, 10% intact TE
  printe --burnin_only -sz 100Mb -cn 1 -P 4 -itp 10

  # Variable-rate forward simulation
  printe -sz 135Mb -cn 5 -P 20 -itp 21 -ir 1.1e-6 -dr 4e-6 -br 1e-7 -m 7e-9 -ge 40000 -st 10000 -t 8

  # Fixed-rate run, then extend it with new rates via --continue
  printe -sz 113Mb -cn 20 -P 20 -itn 6000 -F 3e-11,5e-11 -ge 300000 -st 100000 -t 10
  printe -ge 400000 -st 100000 -F 7e-11,1e-11 --continue
EOF
}

#—-----------------------------------------
# No arguments -> concise usage. -h/--help or -v/--version anywhere -> help or version.
if [[ $# -eq 0 ]]; then
  print_usage
  exit 0
fi
#—-----------------------------------------

# The logs. They are written only once the command line checks out, so a typo or a
# late -h never touches the logs of a run already in this folder.
LOG="pipeline.log"
ERR="pipeline.error"

# The command line as typed. Only the words that need it are quoted, so it reads as typed
# and can be pasted back into a shell.
command_line="$(python -c 'import shlex, sys; print(shlex.join(sys.argv[1:]))' "$0" "$@")"

# --- Parse command-line options ---
# Initialize flags and parameters with defaults.
cont_flag=0
keep_temps=0
burnin_only=0
no_postproc=1  # 0: date the LTR-RTs too (--postproc)
no_summary=0   # 1: no summary tables and plots either (--no_postproc)
euch_bias_insert=1.0
euch_bias_excise=1.0
euch_buffer=10000
model="K2P"
ex_ltr=0
disable_genes=0
clean_lib_arg=""
# Burn-in TE aging, selection and mutation defaults:
TE_mut_k=10
TE_mut_Mmax=20
sel_coeff=0
TsTv=1.0
promoter_boundary=0
mutation_bins=""
given=" "  # the variables of the options typed on this command line (take)

while [[ $# -gt 0 ]]; do
  key="$1"
  case $key in
    -c|--cds)
      take cds "$@"; shift 2;;
    -N|--cds_num)
      take cds_num "$@"; shift 2;;
    -P|--cds_percent)
      take cds_percent "$@"; shift 2;;
    -cn|--chr_number)
      take chr_number "$@"; shift 2;;
    -sz|--size)
      take size "$@"; shift 2;;
    -s|--seed)
      take seed "$@"; shift 2;;
    -i|--TE_lib)
      take TE_lib "$@"; shift 2;;
    -cl|--clean_lib)
      take clean_lib_arg "$@"; shift 2;;
    -m|--mutation_rate)
      take mutation_rate "$@"; shift 2;;
    -r|--TE_ratio)
      take TE_ratio "$@"; shift 2;;
    -itn|--intact_TE_num)
      take intact_TE_num "$@"; shift 2;;
    -itp|--intact_TE_percent)
      take intact_TE_percent "$@"; shift 2;;
    -ftn|--frag_TE_num)
      take frag_TE_num "$@"; shift 2;;
    -ftp|--frag_TE_percent)
      take frag_TE_percent "$@"; shift 2;;
    -st|--st|--step)
      take step "$@"; shift 2;;
    -ge|--generation_end)
      take generation_end "$@"; shift 2;;
    -t|--threads)
      take threads "$@"; shift 2;;
    -ir|--insert_rate)
      take insert_rate "$@"; shift 2;;
    -br|--birth_rate)
      take birth_rate "$@"; shift 2;;
    -dr|--delete_rate)
      take delete_rate "$@"; shift 2;;
    -sr|--solo_rate)
      take solo_rate "$@"; shift 2;;
    -cpr|--cutpaste_reinsertion)
      take cutpaste_reinsertion "$@"; shift 2;;
    -TsTv|--TsTv|-TiTv|--TiTv)  # -TiTv: as the paper writes it
      take TsTv "$@"; shift 2;;
    -k|--k)
      take k "$@"; shift 2;;
    -F|--fix)
      take fix "$@"; shift 2;;
    -b|--bed)
      take input_bed "$@"; shift 2;;
    -f|--fasta)
      take input_fasta "$@"; shift 2;;
    -x|--continue)
      cont_flag=1
      shift;;
    --keep_temps|-kt)
      keep_temps=1
      shift;;
    -cbi|--chromatin_bias_insert)
      take euch_bias_insert "$@"; shift 2;;
    -cb|--chromatin_buffer)
      take euch_buffer "$@"; shift 2;;
    -cbd|--chromatin_bias_delete)
      take euch_bias_excise "$@"; shift 2;;
    -sc|--sigma)
      take sigma "$@"; shift 2;;
    -tk|--tk|--TE_mut_k)
      take TE_mut_k "$@"; shift 2;;
    -tmx|--tmx|--TE_mut_Mmax)
      take TE_mut_Mmax "$@"; shift 2;;
    -mb|--mutation_bins)
      take mutation_bins "$@"; shift 2;;
    -bo|--burnin_only)
      burnin_only=1
      shift;;
    -ex|--ex_LTR)
      ex_ltr=1; given+="ex_ltr "
      shift;;
    -pp|--postproc)
      no_postproc=0; no_summary=0
      shift;;
    -np|--no_postproc)
      no_postproc=1; no_summary=1
      shift;;
    -dg|--disable_genes)
      disable_genes=1; given+="disable_genes "
      shift;;
    -mxgs|--mxgs|--max_size)
      take max_size "$@"; shift 2;;
    -mngs|--mngs|--min_size)
      take min_size "$@"; shift 2;;
    -sf|--sel_coeff)
      take sel_coeff "$@"; shift 2;;
    -pgs|--pergen_select)
      take pergen_select "$@"; shift 2;;
    -pb|--promoter-boundary)
      take promoter_boundary "$@"; shift 2;;
    -md|--model)
      take model "$@"; shift 2;;
    -h|--help|--h|-help)
      print_help
      exit 0;;
    -v|--version)
      echo "PrinTE $(printe_version)"
      exit 0;;
    --verbose)
      verbose=1
      shift;;
    *)
      unknown_option "$@";;
  esac
done

# --- The folder: PrinTE writes into it, one run at a time ---
# Checked before anything is read from it or written to it.
if [[ ! -w . ]]; then
  die "cannot write in $(pwd); PrinTE writes into the folder you run it from. Run it from a folder of your own, e.g. mkdir my_run && cd my_run."
fi
for log in "$LOG" "$ERR"; do
  if [[ -e "$log" && ! -w "$log" ]]; then
    die "cannot write ${log} in $(pwd), which PrinTE writes its log to; make it writable, or run PrinTE from another folder."
  fi
done
take_lock
# Until the logs are open (on_interrupt, below), an interrupt just ends the run, and cleanup
# removes the lock.
trap 'exit 130' INT TERM HUP

# --- The run's state: what --continue keeps as the run started ---
# A run that steps writes printe_state.tsv (write_state, below): the base seed, the step, N0
# (the TEs of the starting genome, which --birth_rate scales), the starting genome's files,
# its last completed generation, and the settings of KEPT_OPTIONS. --continue reads it
# before anything else: the seed and step must be the run's, each kept setting not typed
# again is the run's, and generations past the last completed one are not the run's.
STATE="printe_state.tsv"
STATE_FORMAT=1
# The settings a step reads, as variable:option. Paths are kept as typed, relative to the
# run folder like start_fasta; an empty --TE_lib or --TE_ratio is the bundled file.
KEPT_OPTIONS="TE_lib:--TE_lib clean_lib_arg:--clean_lib TE_ratio:--TE_ratio ex_ltr:--ex_LTR
  mutation_rate:--mutation_rate TsTv:--TsTv solo_rate:--solo_rate k:--k sigma:--sigma
  insert_rate:--insert_rate delete_rate:--delete_rate birth_rate:--birth_rate fix:--fix
  cutpaste_reinsertion:--cutpaste_reinsertion euch_bias_insert:--chromatin_bias_insert
  euch_bias_excise:--chromatin_bias_delete euch_buffer:--chromatin_buffer
  sel_coeff:--sel_coeff promoter_boundary:--promoter-boundary disable_genes:--disable_genes"
state_seed="" state_step="" state_n0="" state_fasta="" state_bed="" state_bp=""
state_last_gen="" state_version="" state_unknown="" state_library=""
for pair in $KEPT_OPTIONS; do
  unset "state_has_${pair%%:*}" "state_opt_${pair%%:*}"
done
read_state() {
  local key value name val pair var format=""
  while IFS=$'\t' read -r key value || [[ -n "$key" ]]; do
    case "$key" in
      format) format="$value" ;;
      version) state_version="$value" ;;
      master_seed) state_seed="$value" ;;
      step) state_step="$value" ;;
      birth_N0) state_n0="$value" ;;
      start_fasta) state_fasta="$value" ;;
      start_bed) state_bed="$value" ;;
      start_bp) state_bp="$value" ;;
      last_gen) state_last_gen="$value" ;;
      library) state_library="$value" ;;
      option)
        IFS=$'\t' read -r name val <<< "$value"
        var=""
        for pair in $KEPT_OPTIONS; do
          [[ "${pair#*:}" == "$name" ]] && var="${pair%%:*}"
        done
        if [[ -z "$var" ]]; then
          state_unknown+="${name} "
        else
          printf -v "state_opt_${var}" '%s' "$val"
          printf -v "state_has_${var}" '%s' 1
        fi ;;
    esac
  done < "$1"
  [[ "$format" == "$STATE_FORMAT" && "$state_seed" =~ ^[0-9]+$ && "$state_step" =~ ^[0-9]+$ &&
     ( -z "$state_n0" || "$state_n0" =~ ^[0-9]+$ ) && -n "$state_fasta" && -n "$state_bed" &&
     ( -z "$state_bp" || "$state_bp" =~ ^[0-9]+$ ) &&
     ( -z "$state_last_gen" || "$state_last_gen" =~ ^[0-9]+$ ) ]] || return 1
  # whole numbers are compared as numbers: a seed written 007 is seed 7
  state_seed="$(strip_zeros "$state_seed")"
  state_step="$(strip_zeros "$state_step")"
  [[ -z "$state_last_gen" ]] || state_last_gen="$(strip_zeros "$state_last_gen")"
}
if [[ "$burnin_only" -eq 0 && -e "$STATE" && ! -f "$STATE" ]]; then
  die "${STATE} is not a regular file; move it away, as PrinTE keeps its run state there."
fi
# inherited: the variables --continue took from the state. kept_note and changed_note are
# logged once the logs open.
inherited=" "
kept_note=""
changed_note=""
state_kept=0
if [[ "$cont_flag" -eq 1 && -f "$STATE" ]]; then
  read_state "$STATE" ||
    die "--continue: ${STATE} is not a run state this PrinTE can read (format ${STATE_FORMAT}: master_seed, step, start_fasta, start_bed; optionally birth_N0, start_bp, last_gen and option lines)."
  [[ -z "$state_unknown" ]] ||
    die "--continue: ${STATE} keeps settings this PrinTE does not know (${state_unknown% }); a newer PrinTE wrote it."
  # Typing -i or -cl sets the library anew; typing a variable rate without -F leaves the
  # run's fixed rates for variable ones.
  lib_typed=0
  rate_typed=0
  [[ "$given" == *" TE_lib "* || "$given" == *" clean_lib_arg "* ]] && lib_typed=1
  for var in insert_rate delete_rate birth_rate; do
    [[ "$given" == *" $var "* ]] && rate_typed=1
  done
  [[ "$given" == *" fix "* ]] && rate_typed=0
  for pair in $KEPT_OPTIONS; do
    var="${pair%%:*}"
    opt="${pair#*:}"
    has="state_has_${var}"
    [[ "${!has}" == 1 ]] || continue
    state_kept=1
    kept="state_opt_${var}"
    kept="${!kept}"
    if [[ "$given" == *" $var "* ]]; then
      [[ "${!var}" == "$kept" ]] || changed_note+=" ${opt} ${!var} (was ${kept:-unset});"
    elif [[ "$lib_typed" -eq 1 && ( "$var" == TE_lib || "$var" == clean_lib_arg ) ]]; then
      :
    elif [[ "$rate_typed" -eq 1 && "$var" == fix ]]; then
      [[ -z "$kept" ]] || changed_note+=" --fix unset (was ${kept}): variable rates;"
    else
      printf -v "$var" '%s' "$kept"
      inherited+="$var "
      [[ -z "$kept" ]] || kept_note+=" ${opt} ${kept}"
    fi
  done
fi

# --- Set default values for options not provided ---
# Bundled defaults resolve through printe.paths ($PRINTE_DATA, the checkout's data/, or
# <prefix>/share/printe/data of an installed package); the || keeps a plain clone working
# if the import fails.
cds="${cds:-$(python -m printe.paths TAIR10.cds.fa.gz 2>/dev/null || echo "${TOOL_DIR}/data/TAIR10.cds.fa.gz")}"
chr_number="${chr_number:-4}"
size="${size:-400Mb}"
seed_note=""
if [[ -z "${seed+set}" ]]; then
  seed=42
  seed_note=" (default)"
fi
# The library and ratios as given (empty: the bundled file), which printe_state.tsv keeps;
# TE_lib itself later becomes the copy a run decompresses.
TE_lib_given="$TE_lib"
TE_ratio_given="$TE_ratio"
TE_lib="${TE_lib:-$(python -m printe.paths maize_rice_arab_curated_TE.lib.gz 2>/dev/null || echo "${TOOL_DIR}/data/maize_rice_arab_curated_TE.lib.gz")}"
mutation_rate="${mutation_rate:-1.3e-8}"
TE_ratio="${TE_ratio:-${PKG_DIR}/data/ratios.tsv}"
threads="${threads:-4}"
insert_rate="${insert_rate:-1e-8}"
birth_rate="${birth_rate:-1e-8}"
delete_rate="${delete_rate:-1e-7}"
solo_rate="${solo_rate:-95}"
cutpaste_reinsertion="${cutpaste_reinsertion:-1.0}"
k="${k:-1}"
sigma="${sigma:-1.0}"
max_size="${max_size:-}" # If not set, remains empty
min_size="${min_size:-}" # If not set, remains empty
TsTv="${TsTv:-1.0}"
pergen_select="${pergen_select:-2}"   # how many evenly spaced generations to select (incl. burnin and max)
if [[ -z "$intact_TE_num" && -z "$intact_TE_percent" ]]; then
  intact_TE_percent=20
fi
if [[ -z "$frag_TE_num" && -z "$frag_TE_percent" ]]; then
  frag_TE_percent=0
fi

###############################################################################
# Check the command line and the working folder. Every check runs before the logs
# are written and before any work starts.
###############################################################################

# --- Validate mutually exclusive CDS options ---
if [[ -n "$cds_num" && -n "$cds_percent" ]]; then
  die "Provide either --cds_num (or -N) or --cds_percent (or -P), not both."
fi

# --- Validate mutually exclusive TE insertion options (burn-in) ---
if [[ -n "$intact_TE_num" && -n "$intact_TE_percent" ]]; then
  die "Provide either --intact_TE_num or --intact_TE_percent, not both."
fi
if [[ -n "$frag_TE_num" && -n "$frag_TE_percent" ]]; then
  die "Provide either --frag_TE_num or --frag_TE_percent, not both."
fi

if [[ "$burnin_only" -eq 1 ]]; then
  if [[ -n "$input_fasta" || -n "$input_bed" ]]; then
    die "--burnin_only builds a new burn-in genome, so it cannot be combined with --fasta/--bed."
  fi
  if [[ "$cont_flag" -eq 1 ]]; then
    die "--burnin_only builds a new burn-in genome, so it cannot be combined with --continue."
  fi
fi

# --- The base seed: a whole number, read in decimal (042 is 42), below 2^64 ---
if [[ ! "$seed" =~ ^[0-9]+$ ]]; then
  die "--seed (-s) must be a non-negative whole number, e.g. -s 42 (got '${seed}')."
fi
seed="$(strip_zeros "$seed")"
# ltr_mutator takes the seed as an unsigned 64-bit number.
python -c 'import sys; sys.exit(int(sys.argv[1]) >= 2**64)' "$seed" ||
  die "--seed (-s) must be below 2^64 = 18446744073709551616, as ltr_mutator takes it as an unsigned 64-bit number (got '${seed}')."

# --- Validate required parameters (if not running burn-in only) ---
if [[ "$cont_flag" -eq 1 && ! -f "$STATE" && ! -f burnin.fasta ]] && ! compgen -G 'gen*_final.fasta' > /dev/null; then
  die "--continue: there is no PrinTE run in this folder ($(pwd)). Run it from the folder of the run you want to extend, or leave out --continue to start a new run."
fi
iterations=0
if [[ "$burnin_only" -eq 0 ]]; then
  if [[ -z "$step" || -z "$generation_end" ]] && [[ "$cont_flag" -eq 1 ]]; then
    # the run's own step, seed and next generation, when its state says them
    example=""
    if [[ -n "$state_step" ]]; then
      example=" This run steps by ${state_step}, so for example: printe -ge $(( ${state_last_gen:-0} + state_step )) -st ${state_step}"
      [[ "$state_seed" == 42 ]] || example+=" -s ${state_seed}"
      example+=" --continue"
    fi
    die "--continue needs the generation to run to and the run's step: printe -ge <new last generation> -st <the run's step> --continue.${example}"
  fi
  if [[ -z "$step" || -z "$generation_end" ]]; then
    echo "Error: give -ge (the last generation) and -st (generations per step) to evolve the" \
         "genome, or --burnin_only to stop after building it. printe -h lists every option." >&2
    exit 1
  fi
  ge_value="$(positive_int "$generation_end")" ||
    die "--generation_end (-ge) must be a positive whole number of generations, e.g. -ge 300 (got '${generation_end}')."
  st_value="$(positive_int "$step")" ||
    die "--step (-st) must be a positive whole number of generations, e.g. -st 100 (got '${step}')."
  generation_end="$ge_value"
  step="$st_value"

  # Ensure generation_end is an exact multiple of step.
  if (( generation_end % step != 0 )); then
    die "generation_end must be an exact multiple of step (-ge ${generation_end}, -st ${step})."
  fi
  iterations=$(( generation_end / step ))
fi

# --- Fixed per-bp rates: -F INS,DEL ---
extra_fix_in=""
extra_fix_ex=""
if [[ -n "$fix" ]]; then
  rate_re='^([0-9]+\.?[0-9]*|\.[0-9]+)([eE][-+]?[0-9]+)?$'
  IFS=',' read -r fix_in fix_ex <<< "$fix"
  if [[ "$fix" != *,* || ! "$fix_in" =~ $rate_re || ! "$fix_ex" =~ $rate_re ]]; then
    die "--fix (-F) takes two rates per bp per generation, insertion,deletion, e.g. -F 5e-9,1e-8 (got '${fix}')."
  fi
  extra_fix_in="--fix_in ${fix_in}"
  extra_fix_ex="--fix_ex ${fix_ex}"
fi
# A run uses fixed rates (-F) or variable ones (-ir, -dr, -br), and -F would silently win.
variable_typed=""
for pair in insert_rate:-ir delete_rate:-dr birth_rate:-br; do
  [[ "$given" == *" ${pair%%:*} "* ]] && variable_typed+=" ${pair#*:}"
done
if [[ "$given" == *" fix "* && -n "$variable_typed" ]]; then
  die "-F (fixed rates per bp) and${variable_typed} (variable rates) do not go together: a run uses one kind of rate, so give -F or -ir/-dr/-br, not both (printe -h lists every option)"
fi

# --- Genome-size bounds for the optional early stop, in bp ---
max_bp=""
min_bp=""
if [[ -n "$max_size" ]]; then
  max_bp="$(size_bp "$max_size")"
  [[ -n "$max_bp" && "$max_bp" != 0 ]] || die "--max_size (-mxgs) must be a genome size above 0 in bp, optionally with a k, M or G suffix (1G = 1e9 bp), e.g. 800M or 1.5G (got '${max_size}')."
fi
if [[ -n "$min_size" ]]; then
  # 0 is allowed: no genome is smaller, so that bound never stops a run.
  min_bp="$(size_bp "$min_size")"
  [[ -n "$min_bp" ]] || die "--min_size (-mngs) must be a genome size in bp, optionally with a k, M or G suffix (1G = 1e9 bp), e.g. 800M or 1.5G (got '${min_size}')."
fi
# If both are set, make sure the interval makes sense.
if [[ -n "$min_bp" && -n "$max_bp" ]] && (( min_bp > max_bp )); then
  die "--min_size (${min_bp} bp) cannot be greater than --max_size (${max_bp} bp)."
fi

# --- Check for BED and FASTA input consistency ---
if [[ -n "$input_bed" || -n "$input_fasta" ]]; then
  if [[ -z "$input_bed" || -z "$input_fasta" ]]; then
    die "--fasta (-f) and --bed (-b) go together: give the starting genome with -f and its annotation with -b, or neither to build a burn-in genome (printe -h lists every option)"
  fi
  skip_burnin=1
else
  skip_burnin=0
fi

# If --continue is provided, force skip burn-in.
if [[ "$cont_flag" -eq 1 ]]; then
  skip_burnin=1
fi

# --- Every other value, checked before the logs or any file are touched ---
check_value threads "--threads (-t)" positive
check_value chr_number "--chr_number (-cn)" positive
check_value pergen_select "--pergen_select (-pgs)" positive
check_value euch_buffer "--chromatin_buffer (-cb)" count
check_value promoter_boundary "--promoter-boundary (-pb)" count
[[ -z "$cds_num" ]] || check_value cds_num "--cds_num (-N)" count
[[ -z "$intact_TE_num" ]] || check_value intact_TE_num "--intact_TE_num (-itn)" count
[[ -z "$frag_TE_num" ]] || check_value frag_TE_num "--frag_TE_num (-ftn)" count
check_value mutation_rate "--mutation_rate (-m)" positive_real
check_value insert_rate "--insert_rate (-ir)" real
check_value delete_rate "--delete_rate (-dr)" real
check_value birth_rate "--birth_rate (-br)" real
check_value cutpaste_reinsertion "--cutpaste_reinsertion (-cpr)" real
check_value TsTv "--TsTv (-TsTv)" real
check_value sigma "--sigma (-sc)" real
check_value euch_bias_insert "--chromatin_bias_insert (-cbi)" real
check_value euch_bias_excise "--chromatin_bias_delete (-cbd)" real
check_value TE_mut_Mmax "--TE_mut_Mmax (-tmx)" real
check_value k "--k (-k)" number
check_value sel_coeff "--sel_coeff (-sf)" number
check_value TE_mut_k "--TE_mut_k (-tk)" number
check_value solo_rate "--solo_rate (-sr)" percent
[[ -z "$cds_percent" ]] || check_value cds_percent "--cds_percent (-P)" percent
[[ -z "$intact_TE_percent" ]] || check_value intact_TE_percent "--intact_TE_percent (-itp)" percent
[[ -z "$frag_TE_percent" ]] || check_value frag_TE_percent "--frag_TE_percent (-ftp)" percent
# The burn-in's genes (-P), intact TEs (-itp) and fragmented TEs (-ftp) are shares of its
# genome, and the rest is the sequence between them, so they add up to less than 100. Counts
# (-N, -itn, -ftn, or all the CDS when neither -P nor -N is given) are not shares.
if [[ "$skip_burnin" -eq 0 ]]; then
  shares=""
  share_sum=0
  for pair in cds_percent:-P intact_TE_percent:-itp frag_TE_percent:-ftp; do
    var="${pair%%:*}"
    [[ -n "${!var}" ]] || continue
    shares+="${shares:+ + }${pair#*:} ${!var}"
    [[ "$given" == *" $var "* ]] || shares+=" (the default)"
    share_sum="$(awk -v a="$share_sum" -v b="${!var}" 'BEGIN { print a + b }')"
  done
  if awk -v s="$share_sum" 'BEGIN { exit !(s >= 100) }'; then
    die "the burn-in genome cannot be ${shares} = ${share_sum}% genes and TEs: these shares must add up to less than 100, as the rest of the genome is the sequence between genes and TEs. Lower them (printe -h lists every option)"
  fi
fi
case "$model" in
  raw|K2P|JC69) ;;
  *) die "--model (-md) must be raw, K2P or JC69, as written (got '${model}')." ;;
esac
# The burn-in's size, read as synthetic_genome reads it, so a bad one stops here, not after
# the TE library is processed.
if [[ "$skip_burnin" -eq 0 ]]; then
  size_problem="$(python - "$size" 2>&1 <<'PY'
import sys

from printe.synthetic_genome import parse_size

try:
    if any(c.isspace() for c in sys.argv[1]):
        raise ValueError("no spaces inside the value: write 100Mb, not 100 Mb.")
    bp = parse_size(sys.argv[1])
except Exception as e:  # noqa: BLE001 - any failure is a bad size
    sys.exit(str(e) or type(e).__name__)
if bp <= 0:
    sys.exit("the size must be above 0 bp.")
PY
)" || die "--size (-sz) must be a genome size such as 500kb, 100Mb or 2Gb (got '${size}'): ${size_problem}"
fi

# --- With --continue, resume after the run's last completed generation ---
# The run state names it (last_gen): a generation is complete once its library is written,
# the last file of a step, and the state then records it. gen*_final files of later
# generations, or off the run's step, are a step that was cut off or another run's: the
# steps that reach them overwrite them, and post-processing leaves them out. A folder whose
# state has no last_gen, or that has no state (an earlier PrinTE's), resumes after its
# largest gen*_final generation, which must be complete.
# postproc_only: --continue on a run already at -ge runs what is left of its end (the
# summary; with --postproc the whole post-processing) and nothing else: no step, no legacy
# pass, no mutator check, no library processing.
start_iter=1
last_gen=0
postproc_only=0
not_the_runs=()
if [[ "$cont_flag" -eq 1 ]]; then
  if [[ -f "$STATE" ]]; then
    [[ "$state_seed" == "$seed" ]] ||
      die "--continue: this run was started with --seed ${state_seed} (${STATE}); resume it with -s ${state_seed}, not ${seed}."
    [[ "$state_step" == "$step" ]] ||
      die "--continue: this run steps by --step ${state_step} (${STATE}); resume it with -st ${state_step}, not ${step}."
  fi
  if [[ -n "$state_last_gen" ]]; then
    last_gen="$state_last_gen"
    if (( last_gen > 0 )); then
      for ext in fasta bed lib; do
        [[ -f "gen${last_gen}_final.${ext}" ]] ||
          die "--continue: generation ${last_gen} is this run's last completed one (${STATE}), but gen${last_gen}_final.${ext} is gone (purged or deleted); start the run again without --continue."
      done
    elif [[ -z "$state_n0" && "$state_fasta" == burnin.fasta ]]; then
      die "--continue: this run's burn-in did not finish (${STATE} has no N0 yet); start the run again without --continue."
    fi
    for file in gen*_final.fasta; do
      if [[ $file =~ ^gen([0-9]+)_final\.fasta$ ]]; then
        num=$(( 10#${BASH_REMATCH[1]} ))
        if (( num > last_gen || num % step != 0 )); then
          not_the_runs+=("$file")
        fi
      fi
    done
  else
    for file in gen*_final.fasta; do
      if [[ $file =~ ^gen([0-9]+)_final\.fasta$ ]]; then
        num=$(( 10#${BASH_REMATCH[1]} ))
        if (( num > last_gen )); then
          last_gen=$num
        fi
      fi
    done
    if (( last_gen > 0 )); then
      missing=""
      for ext in bed lib; do
        [[ -f "gen${last_gen}_final.${ext}" ]] || missing+=" gen${last_gen}_final.${ext}"
      done
      if [[ -n "$missing" ]]; then
        die "--continue: generation ${last_gen} is incomplete (no${missing}), so the step that wrote it was cut off. Delete its gen${last_gen}_* files and run --continue again, which redoes it exactly as an uninterrupted run would."
      fi
      if (( last_gen % step != 0 )); then
        die "--continue: the last generation here, ${last_gen}, is not a multiple of --step ${step}. Resume with the --step the run used."
      fi
    fi
  fi
  if (( last_gen > 0 )); then
    start_iter=$(( last_gen / step + 1 ))
  fi
  # A run already at -ge has no step left to run, and one past it cannot go back. What can
  # be left is what a run ends with: its summary, when the folder has none yet, and with
  # --postproc the whole post-processing.
  if (( last_gen > generation_end )); then
    die "--continue: the run is already at generation ${last_gen}, past -ge ${generation_end}; to extend it, give a larger -ge."
  elif (( last_gen > 0 && last_gen == generation_end )); then
    if [[ "$no_postproc" -eq 1 && ( "$no_summary" -eq 1 || -s stat_overall.tsv ) ]]; then
      echo "--continue: the run is already at generation ${last_gen}; nothing to do."
      exit 0
    fi
    postproc_only=1
  fi
  if [[ "$postproc_only" -eq 0 && ! -f "$STATE" && -z "$input_bed" && ! -f burnin.bed ]]; then
    # Without the state file, N0 is counted again from the starting genome.
    die "--continue: no ${STATE} here, and no burnin.bed to count the starting genome's TEs from (N0 for --birth_rate). Pass the --fasta and --bed the run started from."
  fi
  # No generation is complete yet, so the first step runs again from the starting genome.
  if (( start_iter == 1 )) && [[ -z "$input_fasta" ]]; then
    for f in "${state_fasta:-burnin.fasta}" "${state_bed:-burnin.bed}"; do
      [[ -f "$f" ]] || die "--continue: no generation is complete here, and ${f}, which the run starts from, is missing. Pass the --fasta and --bed the run started from."
    done
  fi
fi

# --- TE insertion rates a run can get through ---
# A rate in the wrong units (per TE for per bp, or per step for per generation) makes the
# first step alone insert more TEs than any computer can, and the run would sit in it for
# hours without a word. Each step inserts -F INS x genome bp x -st TEs (fixed rates), or
# -ir x intact TEs x -st copies plus -br x the starting TEs x -st births (variable rates).
# Stop when one step would insert a TE per 100 bp of genome (-F INS x -st >= 0.01), or make
# 100 new copies of every TE (-ir or -br x -st >= 100), each of which multiplies the genome
# many times over in a single step. Documented recipes stay below a twentieth of that (the
# tutorial's widest search, 1e-9 x 445,000 generations, is 4.5e-4 a bp), and the end-to-end
# tests below a sixth (-F 5e-6 x 300 = 1.5e-3; -br 5e-2 x 100 = 5). Deletions are not
# checked: a step deletes at most the TEs there are.
# per_step RATE LIMIT: prints RATE x --step, readably, and fails when that is below LIMIT.
per_step() {
  awk -v r="$1" -v s="$step" -v limit="$2" \
    'BEGIN { x = r * s; fmt = x >= 100 ? "%.0f" : "%.3g"; printf fmt, x; exit !(x >= limit) }'
}
if [[ "$burnin_only" -eq 0 && "$postproc_only" -eq 0 ]]; then
  if [[ -n "$fix" ]]; then
    if per_bp="$(per_step "$fix_in" 0.01)"; then
      die "-F ${fix} inserts ${fix_in} TEs per bp per generation, so each step of -st ${step} generations would insert ${per_bp} TEs per bp of genome (about one every $(awk -v d="$per_bp" 'BEGIN { printf "%.3g", 1 / d }') bp) and multiply the genome many times over; such a run does not finish. -F is per bp per generation; typical values are 1e-12 to 1e-9."
    fi
  else
    for pair in insert_rate:-ir birth_rate:-br; do
      var="${pair%%:*}"
      if per_te="$(per_step "${!var}" 100)"; then
        die "${pair#*:} ${!var} with -st ${step} would make about ${per_te} new TEs for every TE in each step (${pair#*:} x -st), multiplying the TEs about ${per_te}-fold in one step; such a run does not finish. ${pair#*:} is per TE per generation; the default is 1e-8, and the examples in printe -h use up to 1.1e-6."
      fi
    done
  fi
fi

# --- A post-processing-only rerun keeps the run's status ---
# The run-status rule (printe.grid.grid_utils.run_status) reads the log after its last
# "=== Resumed" line, so the new segment states again how the run's last one ended: a stop,
# from its last projection line to its stop line as logged then; "Pipeline completed at" for
# a run that completed; neither for one that never logged its end. Read before the logs grow.
prior_status=""
prior_stop=""
if [[ "$postproc_only" -eq 1 ]]; then
  prior_status="$(python - "$LOG" <<'PY'
import sys

from printe.grid.grid_utils import last_segment, run_status

status = run_status(sys.argv[1])
print(status)
if status == "stopped_early":
    with open(sys.argv[1], errors="replace") as fh:
        seg = last_segment(fh.read().splitlines())
    stop = max(i for i, ln in enumerate(seg)
               if "Stopping at generation" in ln or "Stopping at iteration" in ln)
    first = max((i for i in range(stop + 1) if seg[i].startswith("Projection (")), default=stop)
    print("\n".join(seg[first:stop + 1]))
PY
)"
  prior_stop="$(tail -n +2 <<< "$prior_status")"
  prior_status="$(head -n 1 <<< "$prior_status")"
  [[ "$prior_status" =~ ^(completed|stopped_early|running_or_failed)$ ]] ||
    die "--continue: cannot read how the run ended from ${LOG}."
fi

# --- The input files this run reads: present, and none of them a file it writes ---
# Post-processing alone reads neither the library nor the ratios.
input_opts=()
input_vars=()
if [[ "$postproc_only" -eq 0 ]]; then
  if [[ -n "$clean_lib_arg" ]]; then
    input_opts+=(--clean_lib); input_vars+=(clean_lib_arg)
  else
    input_opts+=(--TE_lib); input_vars+=(TE_lib)
  fi
  input_opts+=(--TE_ratio); input_vars+=(TE_ratio)
fi
if [[ "$skip_burnin" -eq 0 ]]; then
  input_opts+=(--cds); input_vars+=(cds)
  if [[ -n "$mutation_bins" ]]; then
    input_opts+=(--mutation_bins); input_vars+=(mutation_bins)
  fi
fi
if [[ -n "$input_fasta" ]]; then
  input_opts+=(--fasta --bed); input_vars+=(input_fasta input_bed)
fi
input_args=()
for (( ii=0; ii<${#input_vars[@]}; ii++ )); do
  var="${input_vars[$ii]}"
  input_args+=("${input_opts[$ii]}" "${!var}")
done
cl_given=0
[[ -n "$clean_lib_arg" ]] && cl_given=1
# A file kept from the run state that is gone is named with where it came from.
kept_files=""
for var in TE_lib clean_lib_arg TE_ratio; do
  [[ " $inherited " == *" $var "* && -n "${!var}" ]] && kept_files+=" ${!var}"
done
inputs_failed() {
  [[ -z "$kept_files" ]] ||
    echo "(--continue kept${kept_files} from ${STATE}; give -i/-cl or -r again to use other files.)" >&2
  exit 1
}
if [[ "$burnin_only" -eq 0 ]]; then
  checked="$(check_inputs "$cl_given" $(( 1 - skip_burnin )) $(( 1 - cont_flag )) \
               "$step" "$generation_end" $(( start_iter * step )) "${input_args[@]}")" || inputs_failed
else
  checked="$(check_inputs "$cl_given" 1 1 0 0 0 "${input_args[@]}")" || inputs_failed
fi
input_reals=()
ii=0
if [[ ${#input_vars[@]} -gt 0 ]]; then
  while IFS=$'\t' read -r used real; do
    printf -v "${input_vars[$ii]}" '%s' "$used"
    input_reals+=("$real")
    ii=$(( ii + 1 ))
  done <<< "$checked"
fi

# --- A starting genome (--fasta/--bed) replaces the burn-in ---
# The burn-in's options would be ignored, so they are refused. A run resumed with --continue
# ignores them anyway, as it never builds a burn-in, so the command that started it may be
# given again with --continue added.
if [[ -n "$input_fasta" && "$cont_flag" -eq 0 ]]; then
  burnin_typed=""
  for pair in size:-sz chr_number:-cn cds:-c cds_percent:-P cds_num:-N intact_TE_percent:-itp \
              intact_TE_num:-itn frag_TE_percent:-ftp frag_TE_num:-ftn TE_mut_k:-tk \
              TE_mut_Mmax:-tmx mutation_bins:-mb; do
    [[ "$given" == *" ${pair%%:*} "* ]] && burnin_typed+=" ${pair#*:}"
  done
  if [[ -n "$burnin_typed" ]]; then
    die "${burnin_typed# } build a burn-in genome, which --fasta/--bed replace, so they would be ignored. Leave them out, or leave out -f/-b to build a burn-in (printe -h lists every option)"
  fi
fi
# --- On --continue, --fasta/--bed must name the files the run started from ---
if [[ "$cont_flag" -eq 1 && -n "$state_fasta" && -n "$input_fasta" ]]; then
  same_start="$(python - "$input_fasta" "$state_fasta" "$input_bed" "$state_bed" <<'PY'
import os
import sys

given_fa, run_fa, given_bed, run_bed = (os.path.realpath(p) for p in sys.argv[1:])
print(int(given_fa == run_fa and given_bed == run_bed))
PY
)"
  [[ "$same_start" == 1 ]] ||
    die "--continue: this run started from ${state_fasta} and ${state_bed} (${STATE}); pass those with --fasta and --bed, or leave both out."
fi

# --- Generation 0: the genome this run starts from, as named ---
# --fasta/--bed when given; on --continue without them, the files the run started from
# (printe_state.tsv); else the burn-in. printe_state.tsv keeps these names, relative to
# this folder; Phase 2 reads gzipped ones from a decompressed copy (start_fasta/start_bed).
start_is_burnin=1
state_start_fasta="burnin.fasta"
state_start_bed="burnin.bed"
if [[ -n "$input_fasta" ]]; then
  state_start_fasta="$input_fasta"
  state_start_bed="$input_bed"
  start_is_burnin=0
elif [[ -n "$state_fasta" ]]; then
  state_start_fasta="$state_fasta"
  state_start_bed="$state_bed"
  [[ "$state_fasta" == burnin.fasta && "$state_bed" == burnin.bed ]] || start_is_burnin=0
fi

# --- Step seeds: one per Phase 2 iteration, drawn from the base seed ---
# Distinct values in [1, 2**31 - 1), drawn one at a time from Random(seed), skipping
# repeats. The first k seeds do not depend on how many steps follow, so a run extended
# with --continue uses the seeds a straight run would.
seed_list=()
if [[ "$burnin_only" -eq 0 ]]; then
  seed_list=( $(python - "$seed" "$iterations" <<'PY'
import random
import sys

rng = random.Random(int(sys.argv[1]))
seeds, seen = [], set()
while len(seeds) < int(sys.argv[2]):
    s = rng.randrange(1, 2**31 - 1)
    if s not in seen:
        seen.add(s)
        seeds.append(s)
print(" ".join(map(str, seeds)))
PY
) )
fi

# --- A starting genome given with --fasta/--bed, checked before the logs or any work ---
# Its BED is read strictly, every row must lie on a sequence of its FASTA and inside it,
# and no two rows may overlap: PrinTE's annotation has no overlapping features, as a feature
# that lies inside another is written as the outer one's pieces around it; TEs of
# superfamilies the run's ratios file (-r) lacks are warned about. The first
# problem is reported with the file and line the user gave, on the terminal only, as a
# mistake on the command line is, so the logs of a run already in this folder are kept.
# What the check prints goes to the logs once they are open. A FASTA given as the BED, or
# the other way round, is named before it, in those terms.
# first_char: the first character of the first line of file $1 that is not empty, read
# through gzip for a .gz name as PrinTE reads it; nothing when the file cannot be read,
# which the check then reports.
first_char() {
  if [[ "$1" == *.gz ]]; then
    gunzip -c "$1" 2>/dev/null | awk 'NF { print substr($0, 1, 1); exit }'
  else
    awk 'NF { print substr($0, 1, 1); exit }' "$1" 2>/dev/null
  fi
}
check_cmd=""
if (( start_iter == 1 && start_is_burnin == 0 )); then
  fasta_starts="$(first_char "$state_start_fasta")"
  bed_starts="$(first_char "$state_start_bed")"
  if [[ "$bed_starts" == ">" && -n "$fasta_starts" && "$fasta_starts" != ">" ]]; then
    die "--fasta ${state_start_fasta} is not a FASTA file and --bed ${state_start_bed} is one: did you swap --fasta and --bed?"
  elif [[ "$bed_starts" == ">" ]]; then
    die "--bed ${state_start_bed} is a FASTA file (it starts with '>'), not an annotation: --bed takes the BED that annotates the genome given with --fasta."
  elif [[ -n "$fasta_starts" && "$fasta_starts" != ">" ]]; then
    die "--fasta ${state_start_fasta} is not a FASTA file (its first line does not start with '>'): --fasta takes the genome's sequences, and --bed its annotation."
  fi
  check_cmd="python -m printe.te_classify check --bed $(q "$state_start_bed") --fasta $(q "$state_start_fasta") --ratios $(q "$TE_ratio")"
  echo "Running: $check_cmd"
  make_run_tmp
  if ! eval "$check_cmd" > "${run_tmp}/check.out" 2> "${run_tmp}/check.err"; then
    said="$(last_words "${run_tmp}/check.err" 0)"
    [[ -n "$said" ]] || said="$(last_words "${run_tmp}/check.out" 0)"
    echo "${said:-Error: could not check ${state_start_bed} against ${state_start_fasta}.}" >&2
    exit 1
  fi
  show_warnings "$(grep '^Warning:' "${run_tmp}/check.err")"
fi

###############################################################################
# Logs and provenance
###############################################################################
if [[ "$cont_flag" -eq 1 ]]; then
  # --continue adds to the logs of the run it extends. Each resumed segment opens with
  # this banner; a tool asking whether the run finished reads the text after the last one.
  # It goes on a line of its own, also when the run before was cut off mid-line.
  for log in "$LOG" "$ERR"; do
    if [[ -s "$log" && -n "$(tail -c 1 "$log")" ]]; then
      echo >> "$log"
    fi
    echo "=== Resumed at $(date) ===" >> "$log"
  done
else
  echo "Pipeline started at $(date)" > "$LOG"
  echo "Pipeline started at $(date)" > "$ERR"
fi

# Ctrl-C, a closed session or a scheduler's kill stops the step that is running. Say how
# to pick up from there, on the terminal and in both logs, so the traceback the stopped
# step may leave in pipeline.error is explained.
# The trap can fire while a step's own 2>> pipeline.error is in effect, so the message
# for the terminal goes to a copy of the script's stderr made here.
exec 7>&2
on_interrupt() {
  trap - INT TERM HUP
  local how
  how="$(resume_how)"
  printf '\nInterrupted. To pick up where it stopped, %s.\n' "$how" >&7
  printf '=== Interrupted at %s. To pick up where it stopped, %s. ===\n' "$(date)" "$how" |
    tee -a "$LOG" >> "$ERR"
  exit 130
}
trap on_interrupt INT TERM HUP
{
  echo "PrinTE version: $(printe_version)"
  echo "Command: ${command_line}"
  echo "Working directory: $(pwd -P)"
  echo "Host: $(uname -n)"
  for (( ii=0; ii<${#input_opts[@]}; ii++ )); do
    echo "Input ${input_opts[$ii]}: ${input_reals[$ii]}"
  done
  echo "Seed: ${seed}${seed_note}"
} >> "$LOG"
if [[ "$cont_flag" -eq 1 && "$postproc_only" -eq 0 ]]; then
  if [[ "$state_kept" -eq 0 ]]; then
    echo "Warning: no run settings in ${STATE} (an earlier PrinTE made this folder), so" \
         "options not given again take their defaults; give the run's -i/-cl, -r and rates" \
         "again." | tee -a "$LOG"
  fi
  [[ -z "$kept_note" ]] || echo "Settings kept from ${STATE}:${kept_note}" >> "$LOG"
  [[ -z "$changed_note" ]] || echo "Settings changed from the run's:${changed_note}" >> "$LOG"
fi
if [[ ${#not_the_runs[@]} -gt 0 ]]; then
  echo "Not this run's completed generations (past generation ${last_gen} or off its step: a" \
       "step that was cut off, or another run's): ${not_the_runs[*]}. Steps that reach them" \
       "overwrite them; post-processing leaves them out." >> "$LOG"
fi
if [[ "$burnin_only" -eq 0 ]]; then
  echo "Seed list for Phase 2 iterations: ${seed_list[*]}" | detail
fi
if [[ -n "$max_bp" ]]; then
  echo "Max genome size set to ${max_size} → ${max_bp} bp" | detail
fi
if [[ -n "$min_bp" ]]; then
  echo "Min genome size set to ${min_size} → ${min_bp} bp" | detail
fi

# The check of the starting genome (above), as it ran.
if [[ -n "$check_cmd" ]]; then
  { echo "Running: $check_cmd"; cat "${run_tmp}/check.out"; } >> "$LOG"
  cat "${run_tmp}/check.err" >> "$ERR"
fi

# --- printe_state.tsv, written whole ---
# Under a temporary name renamed into place, so --continue never reads half of one: the
# run's seed, step, N0 (once counted), starting genome, last completed generation
# (done_gen), the stamp of its processed TE library (library_stamp, set where the library is
# processed) and kept settings. version stays the one the run started with.
run_version="${state_version:-$(printe_version)}"
library_stamp=""
done_gen="$last_gen"
birth_N0=""
start_bp=""
write_state() {
  local pair var value
  {
    echo "# PrinTE run state, read by --continue"
    printf 'format\t%s\n' "$STATE_FORMAT"
    printf 'version\t%s\n' "$run_version"
    printf 'master_seed\t%s\n' "$seed"
    printf 'step\t%s\n' "$step"
    [[ -z "$birth_N0" ]] || printf 'birth_N0\t%s\n' "$birth_N0"
    printf 'start_fasta\t%s\n' "$state_start_fasta"
    printf 'start_bed\t%s\n' "$state_start_bed"
    [[ -z "$start_bp" ]] || printf 'start_bp\t%s\n' "$start_bp"
    printf 'last_gen\t%s\n' "$done_gen"
    [[ -z "$library_stamp" ]] || printf 'library\t%s\n' "$library_stamp"
    for pair in $KEPT_OPTIONS; do
      var="${pair%%:*}"
      case "$var" in
        TE_lib) value="$TE_lib_given" ;;
        TE_ratio) value="$TE_ratio_given" ;;
        *) value="${!var}" ;;
      esac
      printf 'option\t%s\t%s\n' "${pair#*:}" "$value"
    done
  } > "${STATE}.tmp$$" && mv -f "${STATE}.tmp$$" "$STATE" || {
    rm -f "${STATE}.tmp$$"
    echo "Error: cannot write ${STATE} in $(pwd)." | tee -a "$ERR"
    exit 1
  }
}

# --- A fresh run in a used folder: clear the state an earlier run left behind ---
# These files would steer this run: gene weights and cut-and-paste debt that the modules
# read back, mutation reports the mutator adds up, the run state --continue reads, the
# napkin tables, and index files of FASTAs this run rewrites. Genomes of the earlier run
# are reported, not removed.
if [[ "$cont_flag" -eq 0 ]]; then
  stale=()
  for f in gene_selection.tsv cutpaste_debt.tsv gen*_cutpaste_debt.tsv "$STATE" \
           napkin_estimate.tsv napkin_check.tsv gen*_mut.txt gen*_newte.txt \
           backbone.fa.fai gen*_mut.fa.fai gen*_nest.fasta.fai gen*_newte.fa.fai \
           gen*_final.fasta.fai; do
    if [[ -f "$f" ]]; then
      stale+=("$f")
    fi
  done
  if [[ "$skip_burnin" -eq 0 && -f burnin.fasta.fai ]]; then
    stale+=(burnin.fasta.fai)
  fi
  if [[ ${#stale[@]} -gt 0 ]]; then
    rm -f "${stale[@]}"
    echo "Removed leftover state files from an earlier run: ${stale[*]}" | tee -a "$LOG"
  fi
  earlier=()
  for f in gen*_final.fasta gen*_final.bed gen*_final.lib; do
    if [[ -f "$f" ]]; then
      earlier+=("$f")
    fi
  done
  if [[ ${#earlier[@]} -gt 0 ]]; then
    shown="${earlier[*]:0:5}"
    [[ ${#earlier[@]} -gt 5 ]] && shown+=" ..."
    echo "Warning: ${#earlier[@]} gen*_final files from an earlier run are in this folder (${shown})." \
         "This run overwrites the generations it reaches and leaves the others, which its" \
         "--continue and post-processing ignore; to extend that run, use --continue instead." | tee -a "$ERR"
  fi
  # From here on the folder holds this run: its state names its own generations.
  if [[ "$burnin_only" -eq 0 ]]; then
    write_state
  fi
fi

if [[ -n "$input_fasta" ]]; then
  echo "User provided BED and FASTA; skipping burn-in phase." | tee -a "$LOG"
fi

# Verify / recompile ltr_mutator before any work starts. The burn-in does not mutate.
if [[ "$burnin_only" -eq 0 && "$postproc_only" -eq 0 ]]; then
  ensure_mutator
  echo "ltr_mutator: $(cd "$(dirname "$mutator_exec")" && pwd -P)/$(basename "$mutator_exec")" >> "$LOG"
fi

# Post-processing dates LTR-RTs with Kmer2LTR. Fetch it once the arguments check out,
# before any work, rather than after the simulation.
if [[ "$burnin_only" -eq 0 && "$no_postproc" -eq 0 ]]; then
  ensure_kmer2ltr
  echo "Kmer2LTR: ${KMER2LTR_DIR} at ${kmer2ltr_head:-an unknown commit (not a git clone; PrinTE runs ${KMER2LTR_REF})}" >> "$LOG"
fi

# --- Decompress the gzipped inputs this run reads ---
if [[ "$skip_burnin" -eq 0 ]]; then
  decompress_if_gz "$cds"
  cds="$decompressed"
fi
if [[ -z "$clean_lib_arg" && "$postproc_only" -eq 0 ]]; then
  # Alignments saved for this library, if it has any: the bundled one does (data/README.md).
  lib_alignments="${TE_lib%.gz}.alignments.gz"
  decompress_if_gz "$TE_lib"
  TE_lib="$decompressed"
fi
if [[ -n "$input_fasta" ]]; then
  decompress_if_gz "$input_fasta"
  input_fasta="$decompressed"
  decompress_if_gz "$input_bed"
  input_bed="$decompressed"
fi

###############################################################################
# TE Library Processing
###############################################################################
if [[ "$postproc_only" -eq 1 ]]; then
    clean_lib=""  # no step inserts TEs
elif [[ -n "$clean_lib_arg" ]]; then
    decompress_if_gz "$clean_lib_arg"
    clean_lib="$decompressed"
    echo "=== Skipping TE Library Processing; using user-provided clean library: ${clean_lib} ===" | tee -a "$LOG"
elif [[ "$cont_flag" -eq 1 && -n "$state_library" && -f lib_clean.fa &&
        "$(library_stamp_now)" == "$state_library" ]]; then
    # --continue: lib_clean.fa is what the run made from this very library, whole and
    # unchanged, so it is not made again.
    clean_lib="lib_clean.fa"
    library_stamp="$state_library"
    echo "=== Skipping TE Library Processing; lib_clean.fa is the run's ===" | tee -a "$LOG"
else
    echo "=== TE Library Processing ===" | tee -a "$LOG"

    # (A) Compute divergence info from the TE library. The slow part is aligning each
    # LTR-RT against itself with blastn; seq_divergence skips it when the alignments saved
    # next to the library were made from the same sequences.
    cmd="python -m printe.seq_divergence -i $(q "$TE_lib") -o lib.txt -t ${threads} --min_align 100 --max_off 20 --miu ${mutation_rate} --blast_outfmt '6 qseqid sseqid sstart send slen qstart qend qlen length nident btop'"
    if [[ -f "$lib_alignments" ]]; then
        cmd+=" --alignments $(q "$lib_alignments")"
    fi
    echo "Running: $cmd" | detail
    run_step "seq_divergence.py" "$cmd" || exit 1

    # (B) Append LTR lengths to TE library.
    cmd="python -m printe.LTR_fasta_header_appender -fasta $(q "$TE_lib") -domains lib.txt -div_type none"
    if [[ "$ex_ltr" -eq 1 ]]; then
        cmd+=" -exclude_no_hits"
    fi
    cmd+=" > lib.fa"
    echo "Running: $cmd" | detail
    run_step "LTR_fasta_header_appender.py" "$cmd" || exit 1

    # (C) Extract only intact TEs into a cleaned library
    echo "=== Extracting intact TEs to lib_clean.fa ===" | detail
    cmd="python -m printe.extract_intact_TEs --lib lib.fa --out_fasta lib_clean.fa"
    echo "Running: $cmd" | detail
    run_step "extract_intact_TEs.py" "$cmd" || exit 1

    # Now use lib_clean.fa for all downstream insertions
    clean_lib="lib_clean.fa"
    # The stamp of this library as processed, which the run state keeps for --continue.
    library_stamp="$(library_stamp_now)"
fi

###############################################################################
# Phase 1: Burn-in Genome Generation (only if no external BED/FASTA provided)
###############################################################################
if [[ "$skip_burnin" -eq 0 ]]; then
    echo "=== Phase 1: Burn-in ===" | tee -a "$LOG"

    # (1a) Build synthetic genome with CDS using synthetic_genome.py.
    cmd="python -m printe.synthetic_genome -cds $(q "$cds") -out_prefix backbone -chr_number ${chr_number} -size ${size} -seed ${seed}"
    if [[ -n "$cds_num" ]]; then
        cmd+=" -cds_num ${cds_num}"
    elif [[ -n "$cds_percent" ]]; then
        cmd+=" -cds_percent ${cds_percent}"
    fi
    echo "Running: $cmd" | detail
    run_step "synthetic_genome.py" "$cmd" || exit 1

    # (1b) Insert TEs into the synthetic genome using the parallel inserter.
    cmd="python -m printe.shared_ltr_inserter -genome backbone.fa -TE $(q "$clean_lib")"
    # INTACT controls
    if [[ -n "$intact_TE_percent" ]]; then
        cmd+=" -p_intact ${intact_TE_percent}"
    elif [[ -n "$intact_TE_num" ]]; then
        cmd+=" -n_intact ${intact_TE_num}"
    fi
    # FRAGMENTED controls
    if [[ -n "$frag_TE_percent" ]]; then
        cmd+=" -p_frag ${frag_TE_percent}"
    elif [[ -n "$frag_TE_num" ]]; then
        cmd+=" -n_frag ${frag_TE_num}"
    fi
    
    cmd+=" -TsTv ${TsTv}"
    cmd+=" -bed backbone.bed -output burnin -seed ${seed} -TE_ratio $(q "$TE_ratio") -stat_out burnin.stat"

    if [[ -n "$mutation_bins" ]]; then
        # Use user-provided bins: script will ignore k/Mmax and disable the decay plot internally
        cmd+=" -mutation_bins $(q "$mutation_bins") -m ${threads}"
    else
        # Default behavior: exponential decay model + PDF plot
        cmd+=" -k ${TE_mut_k} -Mmax ${TE_mut_Mmax} -pdf_out burnin_mut_dist.pdf -m ${threads}"
    fi
    echo "Running: $cmd" | detail
    run_step "shared_ltr_inserter.py" "$cmd" || exit 1
fi

if [[ "$burnin_only" -eq 1 ]]; then
  # The scratch files a full run removes after its first step: the burn-in's, and the
  # library that the clean library was built from (-i).
  if [[ "$keep_temps" -ne 1 ]]; then
    rm -f backbone.fa backbone.cds backbone.bed
    [[ -z "$clean_lib_arg" ]] && rm -f lib.fa
  fi
  echo "Burn-in complete; exiting due to --burnin_only." | tee -a "$LOG"
  exit 0
fi

###############################################################################
# Phase 2: Looping Generations
###############################################################################

if [[ "$postproc_only" -eq 1 ]]; then
  if [[ "$no_postproc" -eq 1 ]]; then
    echo "=== The run is already at generation ${last_gen}: summary only ===" | tee -a "$LOG"
  else
    echo "=== The run is already at generation ${last_gen}: post-processing only ===" | tee -a "$LOG"
  fi
else
  echo "=== Phase 2: Looping Generations ===" | tee -a "$LOG"
fi

# Conserved cut-and-paste: each step's exciser writes the debt of the cut-and-paste
# elements it excised to gen<N>_cutpaste_debt.tsv, and the next step's inserter repays it.
# The files are kept, so --continue repays the last step's debt as a straight run would.

if [[ "$cont_flag" -eq 1 && "$postproc_only" -eq 0 ]]; then
  if (( last_gen > 0 )); then
    echo "Continuing from generation ${last_gen}; the next step makes generation $(( start_iter * step ))." | tee -a "$LOG"
  else
    echo "No previous final outputs found; starting from the beginning." | tee -a "$LOG"
  fi
fi

# Generation 0 (state_start_fasta/state_start_bed above) as the run reads it: --fasta/--bed
# from their decompressed copies, other starting files decompressed here when gzipped. The
# first step, the size-bound anchor, the napkin estimate and the post-processing read it.
if [[ -n "$input_fasta" ]]; then
  start_fasta="$input_fasta"
  start_bed="$input_bed"
else
  start_fasta="$state_start_fasta"
  start_bed="$state_start_bed"
  if [[ -f "$start_fasta" ]]; then
    decompress_if_gz "$start_fasta"
    start_fasta="$decompressed"
  fi
  if [[ -f "$start_bed" ]]; then
    decompress_if_gz "$start_bed"
    start_bed="$decompressed"
  fi
fi

# --continue after a step that was cut off once its library was written: what that step had
# not yet tidied up would set this folder apart from an uninterrupted run's. That is the
# library of the generation before (removed once the step's own is written, unless
# --keep_temps), the FASTA index of the library extraction, and an unfinished library.
if (( cont_flag && ! postproc_only )); then
  leftovers=()
  before_last=$(( last_gen - step ))
  if [[ "$keep_temps" -ne 1 && -f "gen${before_last}_final.lib" ]] && (( before_last > 0 )); then
    leftovers+=("gen${before_last}_final.lib")
  fi
  for f in "gen${last_gen}_final.fasta.fai" gen*_final.lib.tmp; do
    [[ -f "$f" ]] && leftovers+=("$f")
  done
  for f in gen*.fai; do
    if [[ -f "$f" && $f =~ ^gen([0-9]+)_ ]] && (( 10#${BASH_REMATCH[1]} > last_gen )); then
      leftovers+=("$f")
    fi
  done
  if [[ ${#leftovers[@]} -gt 0 ]]; then
    rm -f "${leftovers[@]}"
    echo "Removed what an interrupted step left: ${leftovers[*]}" | tee -a "$LOG"
  fi
fi

# ltr_mutator -mode 4 over the TEs that an earlier PrinTE flagged with a bare new_TE in
# column 7 of BED $2 (genome $1): each is a TE of its own and gets the partial mutation of
# its insertion window, over up to this run's -st generations (the earlier run's step is
# not recorded). $3: the generation of that BED; writes gen$3_newte.fa and the report
# gen$3_newte.txt.
mutate_flagged_tes() {
  cmd="$(q "$mutator_exec") \
    -fasta $(q "$1") \
    -bed   $(q "$2") \
    -rate ${mutation_rate} \
    -generations ${step} \
    -mode 4 \
    -new_gen $3 \
    -threads ${threads} \
    -TsTv ${TsTv} \
    -seed ${seed} \
    -out_prefix gen$3_newte"
  echo "Running: $cmd" | detail
  run_step "ltr_mutator on the new TEs flagged in $2" "$cmd" || exit 1
}
has_bare_new_te() { awk -F'\t' '$7 == "new_TE" { f = 1; exit } END { exit !f }' "$1"; }

# The genome and BED the first step reads. A starting genome given with --fasta/--bed,
# checked before any work (above), is prepared once, and the user's files are never changed:
#  - te_classify counts its TEs (N0);
#  - TEs flagged with a bare new_TE (inserted in an earlier PrinTE's last step) get their
#    partial mutation, as the TEs of every step here do (report gen0_newte.txt);
#  - python -m printe.te_classify assign-ids writes the BED as generation 0 of this run
#    (gen0_start.bed): every element e0.<K>, numbered in coordinate order like a burn-in's,
#    so no element ID of the start recurs in a step of this run.
# A --continue in a folder an earlier PrinTE wrote gives the TEs flagged in its last BED
# their partial mutation the same way before the first resumed step, which then reads a copy
# of that BED with element IDs and without the flags (assign-ids, in the run's temporary
# folder), as the step would number them.
step1_fasta="$start_fasta"
step1_bed="$start_bed"
resume_fasta=""
resume_bed=""
legacy_fa=""
start_copy=""
start_te_count=""
if (( start_iter == 1 && start_is_burnin == 0 )); then
  cmd="python -m printe.te_classify survey --bed $(q "$state_start_bed")"
  echo "Running: $cmd" | detail
  make_run_tmp
  : > "${run_tmp}/survey.tsv"
  run_step "te_classify survey of ${state_start_bed}" "$cmd" "${run_tmp}/survey.tsv" || exit 1
  start_te_count="$(awk -F'\t' '$1 == "te" { print $2 }' "${run_tmp}/survey.tsv")"
  if [[ ! "$start_te_count" =~ ^[0-9]+$ ]]; then
    echo "Error: ${state_start_bed} is not a BED PrinTE can start from (python -m printe.te_classify survey)." | tee -a "$ERR"
    exit 1
  fi
  if has_bare_new_te "$start_bed"; then
    mutate_flagged_tes "$start_fasta" "$start_bed" 0
    legacy_fa="gen0_newte.fa"
    step1_fasta="$legacy_fa"
  fi
  start_copy="gen0_start.bed"
  cmd="python -m printe.te_classify assign-ids --bed $(q "$state_start_bed") --out ${start_copy}"
  echo "Running: $cmd" | detail
  run_step "te_classify assign-ids, which writes ${state_start_bed} as generation 0 of this run" "$cmd" || exit 1
  step1_bed="$start_copy"
elif (( start_iter > 1 && ! postproc_only )) && has_bare_new_te "gen${last_gen}_final.bed"; then
  echo "TEs flagged new_TE in gen${last_gen}_final.bed, inserted in the last step of an earlier" \
       "PrinTE, get their partial mutation first, over a window of up to -st ${step} generations." | tee -a "$LOG"
  mutate_flagged_tes "gen${last_gen}_final.fasta" "gen${last_gen}_final.bed" "$last_gen"
  legacy_fa="gen${last_gen}_newte.fa"
  resume_fasta="$legacy_fa"
  make_run_tmp
  resume_bed="${run_tmp}/gen${last_gen}_final.bed"
  cmd="python -m printe.te_classify assign-ids --bed gen${last_gen}_final.bed --out $(q "$resume_bed")"
  echo "Running: $cmd" | detail
  run_step "te_classify assign-ids, which gives gen${last_gen}_final.bed element IDs" "$cmd" || exit 1
fi

# The starting genome's size: the hard-breach anchor (iteration 0) of the size bounds. A
# fresh run keeps it in printe_state.tsv, so --continue has it without the starting files.
start_bp="$state_bp"
if [[ -z "$start_bp" && -f "$start_fasta" ]]; then
  start_bp="$(fasta_bases "$start_fasta")"
fi

# N0 for --birth_rate: the TEs of the starting genome, the pieces of one TE counted once.
# Counted once per run and kept in printe_state.tsv, which --continue reads back.
if [[ "$postproc_only" -eq 1 ]]; then
  birth_N0=""  # no step runs
elif [[ -n "$state_n0" ]]; then
  birth_N0="$state_n0"
  echo "TEs in the starting genome (N0 for --birth_rate): ${birth_N0}, from ${STATE}" | detail
else
  if [[ "$cont_flag" -eq 1 && -f "$STATE" ]]; then
    echo "${STATE} has no N0 yet: counting the TEs of ${state_start_bed} for --birth_rate" \
         "(N0)." | detail
  elif [[ "$cont_flag" -eq 1 ]]; then
    echo "No ${STATE} in this folder: counting the TEs of ${state_start_bed} for --birth_rate" \
         "(N0) and writing ${STATE}." | detail
  fi
  if [[ -z "$start_te_count" ]]; then
    cmd="python -m printe.te_classify survey --bed $(q "$step1_bed")"
    echo "Running: $cmd" | detail
    make_run_tmp
    : > "${run_tmp}/survey.tsv"
    run_step "te_classify survey of ${step1_bed}" "$cmd" "${run_tmp}/survey.tsv" || exit 1
    start_te_count="$(awk -F'\t' '$1 == "te" { print $2 }' "${run_tmp}/survey.tsv")"
    if [[ ! "$start_te_count" =~ ^[0-9]+$ ]]; then
      echo "Error: could not count the TEs of ${step1_bed} (python -m printe.te_classify survey)." | tee -a "$ERR"
      exit 1
    fi
  fi
  birth_N0="$start_te_count"
  echo "TEs in the starting genome (N0 for --birth_rate): ${birth_N0}" | detail
fi
# The state now holds N0 and the settings this run's steps use.
if [[ "$postproc_only" -eq 0 ]]; then
  write_state
fi

# The library the first step inserts from: the clean library, or on --continue the
# library of the generation it resumes after.
prev_lib="${clean_lib}"
if (( start_iter > 1 )); then
  prev_lib="gen$(( (start_iter - 1) * step ))_final.lib"
fi

# Iteration-0 anchor: base count of the starting genome, kept SEPARATE from the
# genome_size_* arrays so the existing projection's calibration is untouched.
# Used only as the "previous size" for the hard-breach direction check at step 1, but the
# hard-breach check runs only when it is known.
breach_anchor=""
if [[ "$postproc_only" -eq 0 && ( -n "$max_size" || -n "$min_size" ) ]]; then
  if [[ -n "$start_bp" ]]; then
    breach_anchor="$start_bp"
    echo "Hard-breach anchor (iteration 0): ${breach_anchor} bp from ${state_start_fasta}" | detail
  else
    echo "Warning: no hard-breach anchor for the size bounds: ${STATE} does not record the" \
         "starting genome's size, and ${state_start_fasta} is missing." | tee -a "$ERR"
  fi
fi

# Arrays to track genome sizes across iterations for exponential projection.
# On resume, backfill from existing gen*_final.fasta files so projection has history.
genome_size_iters=()
genome_size_bp=()
if [[ "$cont_flag" -eq 1 && $start_iter -gt 1 && "$postproc_only" -eq 0 && ( -n "$max_size" || -n "$min_size" ) ]]; then
  echo "Backfilling genome size history from existing generations for projection..." | detail
  for (( bi=1; bi<start_iter; bi++ )); do
    bf="gen$(( bi * step ))_final.fasta"
    if [[ -f "$bf" ]]; then
      bsz=$(fasta_bases "$bf")
      genome_size_iters+=("$bi")
      genome_size_bp+=("$bsz")
      echo "  iteration $bi (gen$(( bi * step ))): ${bsz} bp" | detail
    fi
  done
  echo "Backfilled ${#genome_size_iters[@]} data points for projection." | detail
fi

# --- Back-of-napkin estimate (observe-only) ---
# Fixed mode (-F) + a size bound set => bounded-grid-search context. Predicts the
# terminal genome size and cumulative event counts; writes napkin_estimate.tsv.
if [[ -n "$fix" && "$postproc_only" -eq 0 && ( -n "$max_size" || -n "$min_size" ) ]]; then
  if [[ -f "$start_fasta" && -f "$start_bed" ]]; then
    echo "=== Back-of-napkin genome-size estimate (observe-only) ===" | detail
    python -m printe.estimate_genome_size \
      --fasta "$start_fasta" --bed "$start_bed" \
      --lib "$clean_lib" --ratios "$TE_ratio" \
      --ins "$fix_in" --del "$fix_ex" --step "$step" --ge "$generation_end" \
      --solo-rate "$solo_rate" --k "$k" --out "napkin_estimate.tsv" 2>&1 | detail
    if [[ ${PIPESTATUS[0]} -ne 0 ]]; then
      echo "WARNING: napkin estimate failed (non-fatal; observe-only)." | tee -a "$LOG"
    fi
  fi
fi

for (( i=start_iter; i<=iterations; i++ )); do
  # Calculate the true generation number for file naming.
  current_gen=$(( i * step ))
  current_seed=${seed_list[$((i-1))]}
  echo "----- Generation ${current_gen} using seed ${current_seed} -----" | tee -a "$LOG"
  
  # The first iteration starts from generation 0, later ones from the step before.
  if [ $i -eq 1 ]; then
    prev_genome="$step1_fasta"
    prev_bed="$step1_bed"
  else
    prev_genome="gen$(( (i-1) * step ))_final.fasta"
    prev_bed="gen$(( (i-1) * step ))_final.bed"
    [[ $i -eq $start_iter && -n "$resume_fasta" ]] && prev_genome="$resume_fasta"
    [[ $i -eq $start_iter && -n "$resume_bed" ]] && prev_bed="$resume_bed"
  fi

  # (2a) Point mutations: every base of the genome mutates for the whole step.
  mut_prefix="gen${current_gen}_mut"
  cmd="$(q "$mutator_exec") \
    -fasta $(q "$prev_genome") \
    -rate ${mutation_rate} \
    -generations ${step} \
    -mode 0 \
    -threads ${threads} \
    -TsTv ${TsTv} \
    -seed ${current_seed} \
    -out_prefix ${mut_prefix}"
  echo "Running: $cmd" | detail
  run_step "ltr_mutator for generation ${current_gen}" "$cmd" || exit 1

  # BEDs keep their seventh column (element IDs); nothing here rewrites them.

  # (2b) Insert new TEs (allowing for nesting) using the parallel nest inserter. Born TEs
  # are copied from the clean library, and the previous step's cut-and-paste debt is repaid.
  nest_prefix="gen${current_gen}_nest"
  birth_args="--birth_rate ${birth_rate} --birth_count ${birth_N0} --birth_lib $(q "$clean_lib")"
  prev_debt="gen$(( (i-1) * step ))_cutpaste_debt.tsv"
  if (( i > 1 )) && [[ -f "$prev_debt" ]]; then
    birth_args+=" --debt_in ${prev_debt}"
  elif (( i > 1 && i == start_iter )) && [[ -f cutpaste_debt.tsv ]]; then
    # a folder an earlier PrinTE wrote keeps its last step's debt in ./cutpaste_debt.tsv
    birth_args+=" --debt_in cutpaste_debt.tsv"
    echo "Cut-and-paste debt left by an earlier PrinTE: cutpaste_debt.tsv, repaid in this step." | tee -a "$LOG"
  fi
  cmd="python -m printe.nest_inserter --genome ${mut_prefix}.fa --TE $(q "$prev_lib") --generations ${step} --bed $(q "$prev_bed") --output ${nest_prefix} --seed ${current_seed} --rate ${insert_rate} ${extra_fix_in} --TE_ratio $(q "$TE_ratio") ${birth_args} --cutpaste_reinsertion ${cutpaste_reinsertion}"
  cmd+=" --euch_het_bias ${euch_bias_insert} --euch_het_buffer ${euch_buffer} -m ${threads}"
  if [[ $disable_genes -eq 1 ]]; then
    cmd+=" --disable_genes"
  fi
  # The TEs inserted in this step get element IDs e<current_gen>.<k>.
  cmd+=" --generation ${current_gen}"
  echo "Running: $cmd" | detail
  run_step "nest_inserter.py for generation ${current_gen}" "$cmd" || exit 1

  # (2b') The TEs inserted in this step (element IDs e<current_gen>.<K>) mutate only for
  # the part of the step after their insertion: a decay-sampled window, the earliest
  # insertion the longest. Report: gen<N>_newte.txt.
  newte_prefix="gen${current_gen}_newte"
  cmd="$(q "$mutator_exec") \
    -fasta ${nest_prefix}.fasta \
    -bed   ${nest_prefix}.bed \
    -rate ${mutation_rate} \
    -generations ${step} \
    -mode 4 \
    -new_gen ${current_gen} \
    -threads ${threads} \
    -TsTv ${TsTv} \
    -seed ${current_seed} \
    -out_prefix ${newte_prefix}"
  echo "Running: $cmd" | detail
  run_step "ltr_mutator on the new TEs of generation ${current_gen}" "$cmd" || exit 1

  # (2c) Purge some TEs and convert intact TEs to soloLTRs using TE excision. The debt of
  # the cut-and-paste elements excised goes to gen<N>_cutpaste_debt.tsv.
  cmd="python -m printe.TE_exciser --genome ${newte_prefix}.fa --bed ${nest_prefix}.bed --rate ${delete_rate} --generations ${step} --soloLTR_freq ${solo_rate} ${extra_fix_ex} --output gen${current_gen}_final --seed ${current_seed} --sigma ${sigma} --k ${k} --length_scale_lib $(q "$clean_lib") --sel_coeff ${sel_coeff} -m ${threads} --euch_het_buffer ${euch_buffer} --euch_het_bias ${euch_bias_excise} --promoter-boundary ${promoter_boundary} --TE_ratio $(q "$TE_ratio") --debt_out gen${current_gen}_cutpaste_debt.tsv"

  if [ $i -ne 1 ]; then
    cmd+=" --no_fig"
  fi
  echo "Running: $cmd" | detail
  run_step "TE_exciser.py for generation ${current_gen}" "$cmd" || exit 1

  # If --keep_temps is not provided, remove intermediate files.
  if [[ "$keep_temps" -ne 1 ]]; then
    echo "Removing temporary files for generation ${current_gen}" | detail
    rm -f "${mut_prefix}.fa" "${nest_prefix}.bed" "${nest_prefix}.fasta" "${newte_prefix}.fa" \
          ${legacy_fa:+"$legacy_fa"} ${start_copy:+"$start_copy"} "backbone.fa" "backbone.cds" \
          "backbone.bed" "lib.fa"
  fi
  legacy_fa=""
  start_copy=""

  # (2d) Build the new per‑gen TE library. It is written under a temporary name and moved
  # into place once complete: the library is the last file of a step, so --continue takes
  # a generation whose library exists for finished.
  echo "=== Extracting intact TEs for generation ${current_gen} into lib file ===" | detail
  cmd="python -m printe.extract_intact_TEs \
    --genome gen${current_gen}_final.fasta \
    --bed    gen${current_gen}_final.bed \
    --weight_by $(q "$clean_lib") --exclude_missing_ltr_len \
    --exclude_truncated --seed ${current_seed} \
    --out_fasta gen${current_gen}_final.lib.tmp"
  echo "Running: $cmd" | detail
  if ! run_step "extract_intact_TEs.py for generation ${current_gen}" "$cmd"; then
      rm -f "gen${current_gen}_final.lib.tmp"
      exit 1
  fi
  if ! mv -f "gen${current_gen}_final.lib.tmp" "gen${current_gen}_final.lib"; then
      rm -f "gen${current_gen}_final.lib.tmp"
      echo "Error: cannot move gen${current_gen}_final.lib.tmp to gen${current_gen}_final.lib in $(pwd)." | tee -a "$ERR"
      exit 1
  fi
  # An empty library is no reason to stop: born TEs come from the clean library.
  if [[ ! -s "gen${current_gen}_final.lib" ]]; then
    echo "Library for generation ${current_gen} is empty" | detail
  fi

  # Remove .fai index created by pysam (temp artifact)
  rm -f "gen${current_gen}_final.fasta.fai"

  # The generation is complete: the run state records it before the previous library goes.
  done_gen="$current_gen"
  write_state

  # (2e) Update pipeline report
  echo "=== Step 2e: Updating insertion/deletion pipeline report ===" | detail
  cmd="python -m printe.util.log_to_report -in ${LOG} -out pipeline.report"
  echo "Running: $cmd" | detail
  run_step "log_to_report.py" "$cmd" || exit 1

  # clean up the *previous* lib file unless the user wants to keep temps
  if [[ "$keep_temps" -ne 1 && "$prev_lib" != "${clean_lib}" ]]; then
    rm -f "$prev_lib"
  fi

  # point to the newly built library for the next iteration
  prev_lib="gen${current_gen}_final.lib"

  # --- Exponential regression with empirical prediction interval ---
  # After observing >= 10% of total iterations, project the terminal genome
  # size via exponential regression (log(y) = a + bx).  Uncertainty bounds
  # use empirically calibrated prediction intervals (LOO-validated at ~93%
  # coverage) instead of the theoretical OLS PI which is miscalibrated for
  # this extrapolation task.
  #
  # The empirical error envelope is asymmetric: models almost never over-
  # predict (q97.5 ≈ 0%) but can substantially under-predict (q2.5 varies
  # from -56% at 10% observed to -25% at 50%).  This means:
  #   "too large" stops are high-confidence (tight upper bound)
  #   "too small" stops require wider margins (conservative lower bound)
  #
  # Termination requires the ENTIRE empirical interval to fall outside the
  # user-specified bounds, making false termination rare.
  if [[ -n "$max_size" || -n "$min_size" ]]; then
    fasta="gen${current_gen}_final.fasta"
    if [[ -f "$fasta" ]]; then
      actual_bp=$(fasta_bases "$fasta")

      # Track genome size for trend projection
      genome_size_iters+=("$i")
      genome_size_bp+=("$actual_bp")

      # --- Hard-breach early stop (universal; fires before min_n) ---
      # Stop iff the OBSERVED size has crossed a bound AND is still moving
      # further out (2-point slope). Uses the iteration-0 anchor as the
      # previous size on step 1. m=0 (no margin) by design.
      if [[ -n "$breach_anchor" ]]; then
        breach_iters="0,$(IFS=,; echo "${genome_size_iters[*]}")"
        breach_sizes="${breach_anchor},$(IFS=,; echo "${genome_size_bp[*]}")"
        # Clamp the projected terminal to [mngs/4 .. mxgs*4]; fall back to wide
        # defaults if a bound is unset.
        clamp_lo=$(( ${min_bp:-1000000} / 4 ))
        clamp_hi=$(( ${max_bp:-1000000000} * 4 ))
        # Exit 10 or 11: a breach, the run stops; 0: it goes on; anything else is a failure.
        cmd="python -m printe.project_terminal --iters ${breach_iters} --sizes ${breach_sizes}"
        cmd+=" --target ${iterations}${max_size:+ --mxgs ${max_bp}}${min_size:+ --mngs ${min_bp}}"
        cmd+=" --clamp-lo ${clamp_lo} --clamp-hi ${clamp_hi}"
        make_run_tmp
        : > "${run_tmp}/breach.txt"
        run_step "project_terminal for generation ${current_gen}" "$cmd" "${run_tmp}/breach.txt" "10 11"
        breach_rc=$?
        breach_out="$(cat "${run_tmp}/breach.txt")"
        if [[ -n "$breach_out" ]]; then
          echo "$breach_out" | tee -a "$LOG"
        fi
        if [[ $breach_rc -eq 10 || $breach_rc -eq 11 ]]; then
          echo "Stopping at generation ${current_gen}." | tee -a "$LOG"
          break
        elif [[ $breach_rc -ne 0 ]]; then
          exit 1
        fi
      fi

      # Minimum data: 10% of total iterations (empirically validated threshold)
      min_n=$(( iterations / 10 ))
      [[ $min_n -lt 3 ]] && min_n=3

      if [[ ${#genome_size_iters[@]} -ge $min_n ]]; then
        projection_result=$(python -c "
import sys, math

xs = [int(x) for x in sys.argv[1].split(',')]
ys = [int(y) for y in sys.argv[2].split(',')]
target_x = int(sys.argv[3])
total_iters = int(sys.argv[4])
n = len(xs)
frac = n / total_iters

# --- Exponential regression: log(y) = a + bx ---
log_ys = [math.log(y) for y in ys]
sum_x   = sum(xs)
sum_ly  = sum(log_ys)
sum_xly = sum(x * ly for x, ly in zip(xs, log_ys))
sum_x2  = sum(x * x for x in xs)
denom   = n * sum_x2 - sum_x * sum_x

if denom == 0:
    proj = int(math.exp(sum_ly / n))
    print(f'{proj} {proj} {proj} 0.0')
    sys.exit(0)

b = (n * sum_xly - sum_x * sum_ly) / denom
a = (sum_ly - b * sum_x) / n
log_proj = a + b * target_x
proj = math.exp(log_proj)

# R-squared in log-space
ss_res = sum((ly - (a + b * x))**2 for x, ly in zip(xs, log_ys))
ss_tot = sum((ly - sum_ly / n)**2 for ly in log_ys)
r2 = 1.0 - ss_res / ss_tot if ss_tot > 0 else 0.0

# --- Empirical prediction interval (calibrated from 61 trajectories) ---
# Lookup table: fraction -> (q2.5_SPE%, q97.5_SPE%) for exponential model.
# SPE = (projected - actual) / actual * 100.
# Derived via leave-one-out cross-validation (~93% coverage).
#   actual_lo = proj / (1 + q97.5/100)  [actual is at least this]
#   actual_hi = proj / (1 + q2.5/100)   [actual is at most this]
_margin_table = [
    (0.03, -84.6,  13.4),
    (0.05, -67.1,   4.2),
    (0.07, -58.3,   1.2),
    (0.10, -55.7,   0.3),
    (0.15, -50.0,   0.8),
    (0.20, -44.3,   0.4),
    (0.25, -40.3,   0.7),
    (0.30, -36.9,   0.4),
    (0.40, -30.2,   0.3),
    (0.50, -25.1,   0.1),
    (0.60, -20.5,   0.1),
    (0.70, -15.0,   0.1),
    (0.80, -10.0,   0.1),
    (0.90,  -5.0,   0.1),
]

# Interpolate margins for current fraction
q_lo, q_hi = _margin_table[-1][1], _margin_table[-1][2]
if frac < _margin_table[0][0]:
    q_lo, q_hi = _margin_table[0][1], _margin_table[0][2]
else:
    for j in range(len(_margin_table) - 1):
        f0, lo0, hi0 = _margin_table[j]
        f1, lo1, hi1 = _margin_table[j + 1]
        if f0 <= frac <= f1:
            t = (frac - f0) / (f1 - f0)
            q_lo = lo0 + t * (lo1 - lo0)
            q_hi = hi0 + t * (hi1 - hi0)
            break

# Empirical bounds on actual terminal genome size
denom_hi = 1.0 + q_hi / 100.0
denom_lo = 1.0 + q_lo / 100.0
actual_lo = int(proj / denom_hi) if denom_hi > 0 else 0
actual_hi = int(proj / denom_lo) if denom_lo > 0 else int(proj * 10)

print(f'{int(proj)} {actual_lo} {actual_hi} {r2:.4f}')
" "$(IFS=,; echo "${genome_size_iters[*]}")" "$(IFS=,; echo "${genome_size_bp[*]}")" "$iterations" "$iterations")

        read -r proj_point proj_lo proj_hi proj_r2 <<< "$projection_result"
        frac_pct=$(( 100 * ${#genome_size_iters[@]} / iterations ))

        echo "Projection (iter $i, n=${#genome_size_iters[@]}, ${frac_pct}% observed, R²=${proj_r2}): point=${proj_point}, empirical 95% PI=[${proj_lo}..${proj_hi}]" | detail

        if [[ -n "$min_size" ]] && python -c 'import sys; sys.exit(0 if int(sys.argv[1]) < int(sys.argv[2]) else 1)' "$proj_hi" "$min_bp"; then
          echo "Empirical PI upper bound (${proj_hi} bp) is below minimum (${min_bp} bp)." | tee -a "$LOG"
          echo "Confidently below target. Stopping at generation ${current_gen}." | tee -a "$LOG"
          break
        fi

        if [[ -n "$max_size" ]] && python -c 'import sys; sys.exit(0 if int(sys.argv[1]) > int(sys.argv[2]) else 1)' "$proj_lo" "$max_bp"; then
          echo "Empirical PI lower bound (${proj_lo} bp) exceeds maximum (${max_bp} bp)." | tee -a "$LOG"
          echo "Confidently above target. Stopping at generation ${current_gen}." | tee -a "$LOG"
          break
        fi

        echo "Projection within bounds [${min_bp:-0}..${max_bp:-inf}]. Continuing." | detail
      fi
    else
      echo "Warning: expected output '$fasta' not found." | tee -a "$ERR"
    fi
  fi

done

# --- Dump genome size trajectory for model fitting ---
if [[ ${#genome_size_iters[@]} -gt 0 ]]; then
  trajectory_file="genome_size_trajectory.tsv"
  echo -e "iteration\tgenome_size_bp" > "$trajectory_file"
  for (( ti=0; ti<${#genome_size_iters[@]}; ti++ )); do
    echo -e "${genome_size_iters[$ti]}\t${genome_size_bp[$ti]}" >> "$trajectory_file"
  done
  echo "Genome size trajectory written to ${trajectory_file} (${#genome_size_iters[@]} data points)" | detail
fi

# --- Napkin check (observe-only): predicted vs actual per-step ---
if [[ "$postproc_only" -eq 0 && -f "napkin_estimate.tsv" && -f "genome_size_trajectory.tsv" ]]; then
  echo "=== Napkin check (predicted vs actual) ===" | detail
  python -m printe.estimate_genome_size --check \
    --estimate-in "napkin_estimate.tsv" --trajectory "genome_size_trajectory.tsv" \
    --check-out "napkin_check.tsv" 2>&1 | detail
  if [[ ${PIPESTATUS[0]} -ne 0 ]]; then
    echo "WARNING: napkin check failed (non-fatal; observe-only)." | tee -a "$LOG"
  fi
fi

# The last step's cut-and-paste debt (gen<N>_cutpaste_debt.tsv) stays in the folder:
# --continue repays it in the next step, as a straight run would.

if [[ "$postproc_only" -eq 1 && "$prior_status" == stopped_early ]]; then
  echo "The run stopped early, as logged then:" | tee -a "$LOG"
  echo "$prior_stop" | tee -a "$LOG"
elif [[ "$postproc_only" -eq 0 || "$prior_status" == completed ]]; then
  echo "Pipeline completed at $(date)" | tee -a "$LOG"
else
  echo "Warning: the run reached generation ${last_gen} but its log never recorded how it ended (it was interrupted after its last step), so it stays unfinished." | tee -a "$LOG" "$ERR"
fi

if [[ "$no_summary" -eq 1 ]]; then
  echo "Skipping the summary tables and plots (--no_postproc)." | tee -a "$LOG"
  exit 0
fi

###############################################################################
# The summary every run ends with: tables and plots of the whole run
###############################################################################
echo "=== Summary tables and plots ===" | tee -a "$LOG"

# The density plot of the dated LTR-RTs is drawn again below; one left by an earlier
# post-processing in this folder must not stay looking current when nothing is dated now.
rm -f all_LTR_density.pdf

# A failed step is recorded in pipeline.error with what it printed to stderr, and the
# run exits non-zero once post-processing is over. The steps after it still run, except
# the later steps of the same generation, which read its output (extract -> domains ->
# Kmer2LTR).
postproc_failed=0
run_post() {
  local cmd="$1" rc errf
  echo "Running: $cmd" | detail
  make_run_tmp
  errf="${run_tmp}/step.stderr"
  # The step's stderr reaches the terminal as it runs, and tee keeps a copy. The shell
  # waits for both ends of the pipe, so the copy is complete when it is read below. Its
  # output is a detail: it goes to the log, or with --verbose to the terminal.
  if [[ "$verbose" -eq 1 ]]; then
    { eval "$cmd" 2>&1 1>&3 3>&- | tee "$errf" >&2 3>&-; rc=${PIPESTATUS[0]}; } 3>&1
  else
    { eval "$cmd" 2>&1 1>&3 3>&- | tee "$errf" >&2 3>&-; rc=${PIPESTATUS[0]}; } 3>> "$LOG"
  fi
  if [[ $rc -ne 0 ]]; then
    { echo "Error: post-processing step failed (exit ${rc}): ${cmd}"; cat "$errf"; } >> "$ERR"
    if out_of_memory "$rc" "$errf" 0; then
      { echo "It ran out of memory."; memory_advice; } | tee -a "$ERR" >&2
    fi
    echo "Error: post-processing step failed (exit ${rc}); see ${ERR}." >&2
    postproc_failed=$(( postproc_failed + 1 ))
  fi
  return "$rc"
}

# Generation 0 is the genome the run started from (start_fasta/start_bed above). The tools
# below read a BED's generation from its name, gen<N>_..., and any other name as generation
# 0, so a starting BED named like that (another run's gen<N>_final.bed) reaches them through
# a link named start_<its name>.
gen0_beds=""
gen0_fastas=""
have_gen0=0
if [[ -f "$start_fasta" && -f "$start_bed" ]]; then
  have_gen0=1
  gen0_bed="$start_bed"
  if [[ "$(basename "$start_bed")" =~ ^gen[0-9]+_ ]]; then
    make_run_tmp
    if gen0_dir="$(mktemp -d "${run_tmp}/gen0.XXXXXX")" &&
       ln -s "$(cd "$(dirname "$start_bed")" && pwd -P)/$(basename "$start_bed")" \
             "${gen0_dir}/start_$(basename "$start_bed")"; then
      gen0_bed="${gen0_dir}/start_$(basename "$start_bed")"
    fi
  fi
  gen0_beds="$(q "$gen0_bed") "
  gen0_fastas="$(q "$start_fasta") "
else
  echo "No generation 0 for post-processing: ${start_fasta} and ${start_bed} are not both here" \
       "(with --continue, pass the --fasta/--bed the run started from)." | tee -a "$LOG"
fi

# This run's generations: every step up to the last one completed. Other gen*_final files
# here (a step that was cut off, or another run's) are left out.
run_gens=()
run_beds=""
run_fastas=""
for (( g = step; g <= done_gen; g += step )); do
  if [[ -f "gen${g}_final.fasta" && -f "gen${g}_final.bed" ]]; then
    run_gens+=("$g")
    run_beds+="gen${g}_final.bed "
    run_fastas+="gen${g}_final.fasta "
  fi
done

# Six small tools, of the starting genome and this run's generations, in one Python
# process (printe.util.summary): starting Python and loading the plotting library takes
# longer than their work, many times longer on a cluster's shared file system.
#  1. percent_TE.pdf, percent_TE_pies.pdf: the genome's TE fraction
#  2. solo_intact.pdf: solo-LTRs against intact LTR-RTs
#  3. stat_overall.tsv, stat_intact.tsv, stat_frag.tsv: counts per generation
#  4. stat_intact_plot.pdf, stat_frag_plot.pdf: the counts per superfamily
#  5. grouped_line_plot.pdf: the counts per category
#  6. genome_size_plot.pdf: genome size through time
rm -f stat_overall.tsv
run_post "python -m printe.util.summary \
  plot_TE_frac --bed ${gen0_beds}${run_beds}--fasta ${gen0_fastas}${run_fastas}--feature Intact_TE:SoloLTR:Fragmented_TE --out_prefix percent_TE \
  :: plot_solo_intact --bed ${gen0_beds}${run_beds}--out_prefix solo_intact \
  :: stats_report --bed ${gen0_beds}${run_beds}--out_prefix stat \
  :: plot_superfamily_count \
  :: plot_category_bar \
  :: genome_plot${run_fastas:+ --fasta ${run_fastas% }}"

# The counts at the start and at the end of the run, for the terminal.
if [[ -s stat_overall.tsv ]]; then
  awk -F'\t' '
    function label(name) { sub(/_final_Count$/, "", name); sub(/^gen0*/, "", name); return "generation " (name == "" ? 0 : name) }
    NR == 1 { n = NF; a = label($2); b = label($n); w = length(b) > 16 ? length(b) : 16
              printf "%-16s%16s%s\n", "", a, (n > 2 ? sprintf("  %" w "s", b) : ""); next }
    { printf "%-16s%16s%s\n", $1, $2, (n > 2 ? sprintf("  %" w "s", $n) : "") }
  ' stat_overall.tsv | tee -a "$LOG"
fi

if [[ "$no_postproc" -eq 1 ]]; then
  if [[ $postproc_failed -gt 0 ]]; then
    echo "The genomes are complete, but the summary failed; see ${ERR}." | tee -a "$LOG"
    exit 1
  fi
  echo "Summary written at $(date): stat_*.tsv (tables) and *.pdf (plots)." | tee -a "$LOG"
  exit 0
fi

###############################################################################
# With --postproc: date the LTR-RTs of chosen generations (Per-Generation Analysis)
###############################################################################
echo "=== Per-Generation Post-Processing ===" | tee -a "$LOG"

# The generations to choose from: the starting genome as generation 0, then this run's.
gens=( )
labels=( )  # parallel array with "burnin" or "gen<GEN>_final"
if [[ "$have_gen0" -eq 1 ]]; then
  gens+=(0)
  labels+=("burnin")
fi
for g in "${run_gens[@]}"; do
  gens+=("$g")
  labels+=("gen${g}_final")
done

# Sort by generation and deduplicate, keeping labels in sync
if (( ${#gens[@]} == 0 )); then
  echo "No generations found for per-generation analysis; skipping." | tee -a "$LOG"
  selected_gens=()
else
  # Portable replacement for mapfile + process substitution (BSD/macOS safe)
  sorted_pairs="$( paste \
      <(printf "%s\n" "${gens[@]}") \
      <(printf "%s\n" "${labels[@]}") \
      | sort -n -u -k1,1 )"
  gens=( ); labels=( )
  while IFS=$'\t' read -r gen lab; do
    [ -n "$gen" ] || continue
    gens+=("$gen")
    labels+=("$lab")
  done <<< "$sorted_pairs"
fi

# Decide how many selections to make (at least 2 if we have ≥2 gens)
n_select="$pergen_select"
n="${#gens[@]}"
if (( n == 0 )); then
  selected_idx=( )
elif (( n == 1 )); then
  # Only one available—pick it
  selected_idx=(0)
else
  # Ensure n_select within [2, n]
  if (( n_select < 2 )); then n_select=2; fi
  if (( n_select > n )); then n_select="$n"; fi

  # Choose n_select evenly spaced indices in [0, n-1], always including 0 and n-1.
  # Round to nearest and deduplicate while preserving ascending order.
  # Use command substitution instead of mapfile
  idxs=( $(python - "$n" "$n_select" <<'PY'
import sys, math
n = int(sys.argv[1])
k = int(sys.argv[2])
# positions across [0, n-1]
step = (n - 1) / (k - 1) if k > 1 else 0
raw = [round(i * step) for i in range(k)]
# de-duplicate while preserving order
seen = set()
out = []
for v in raw:
    if v < 0: v = 0
    if v > n-1: v = n-1
    if v not in seen:
        seen.add(v)
        out.append(v)
print("\n".join(map(str, out)))
PY
) )
  selected_idx=( "${idxs[@]}" )
fi

# Build the final selection arrays
selected_gens=( )
selected_labels=( )
for idx in "${selected_idx[@]}"; do
  selected_gens+=( "${gens[$idx]}" )
  selected_labels+=( "${labels[$idx]}" )
done

# For logging: show selections in ascending by generation
echo "Selected generations (by gen number): ${selected_gens[*]}" | detail
echo "Selected labels: ${selected_labels[*]}" | detail

# Iterate in descending order of generation, driven by the labels so the right files
# are found without any step arithmetic. Index array sorted by descending generation
# (BSD sort safe).
desc_idx=( $(for i in "${!selected_gens[@]}"; do echo "$i"; done | sort -nr) )
dated_tables=()  # the Kmer2LTR tables this run writes

for i_idx in "${desc_idx[@]}"; do
  gen="${selected_gens[$i_idx]}"
  lab="${selected_labels[$i_idx]}"
  # Generation 0 is read from the starting files; its outputs carry the burnin_ prefix
  # whatever those files are called.
  if [[ "$gen" -eq 0 ]]; then
    gen_fasta="$start_fasta"
    gen_bed="$start_bed"
    final_prefix="burnin"
  else
    final_prefix="$lab"   # e.g., gen200000_final
    gen_fasta="${final_prefix}.fasta"
    gen_bed="${final_prefix}.bed"
  fi

  echo "Processing per-generation analysis for ${final_prefix}" | tee -a "$LOG"

  # (a) Extract intact LTR sequences, (b1) pull their domains, (b2) date them with
  # Kmer2LTR. Each step reads what the one before it wrote. The extraction goes to the
  # run's temporary folder first: a generation without intact LTR-RTs has nothing to date,
  # and the files an earlier run left for it here are left alone. The tables Kmer2LTR
  # writes in this run are the ones the density plot reads.
  make_run_tmp
  ext_dir="$(mktemp -d "${run_tmp}/ltr.XXXXXX")"
  if run_post "python -m printe.extract_intact_LTR --bed $(q "$gen_bed") --genome $(q "$gen_fasta") --out_fasta $(q "${ext_dir}/${final_prefix}_LTR.fasta")"; then
    if [[ -s "${ext_dir}/${final_prefix}_LTR.fasta" ]]; then
      mv -f "${ext_dir}/${final_prefix}_LTR.fasta" "${ext_dir}/${final_prefix}_LTR.fasta.key.tsv" .
      run_post "python -m printe.ltr_domain_puller ${final_prefix}_LTR.fasta.key.tsv ${final_prefix}_LTR.domain" &&
        run_post "python $(q "${KMER2LTR_DIR}/Kmer2LTR.py") -p ${threads} -i ${final_prefix}_LTR.fasta -D ${final_prefix}_LTR.domain -o ${final_prefix}_LTR.tsv -u ${mutation_rate} --no-plot --purge-subdirs" &&
        dated_tables+=("${final_prefix}_LTR.tsv")
    else
      echo "Generation ${gen} has no intact LTR-RTs; LTR dating skipped." | tee -a "$LOG"
    fi
  fi

  # (b3) Clean up
  rm -f "${final_prefix}_LTR.domain" "${final_prefix}_LTR.tsv.log" "${final_prefix}_LTR.tsv.summary"
done

# Run ltr_dens.py once after per-generation analyses, over this run's Kmer2LTR tables
# only: ltr_dens reads every table in its working folder, so it runs in a folder of links
# to them. A table with no dated LTR-RT (Kmer2LTR dated none) counts as no table.
# dated_rows: 0 when the tables in $@ hold an LTR-RT that ltr_dens can plot for --model,
# 3 when they hold none, anything else when that cannot be told (ltr_dens then runs and
# reports the problem itself).
dated_rows() {
  python - "$model" "$@" <<'PY' > /dev/null 2>&1
import sys

from printe import ltr_dens

try:
    ltr_dens.load_data(sys.argv[2:], sys.argv[1])
except ValueError:
    sys.exit(3)
PY
}
dated=3
if [[ ${#dated_tables[@]} -gt 0 ]]; then
  dated_rows "${dated_tables[@]}"
  dated=$?
fi
if [[ "$dated" -ne 3 ]]; then
  make_run_tmp
  dens_dir="$(mktemp -d "${run_tmp}/ltr_dens.XXXXXX")"
  for t in "${dated_tables[@]}"; do
    ln -s "$(pwd -P)/${t}" "${dens_dir}/${t}"
  done
  echo "Density plot of the dated generations: ${dated_tables[*]}" | detail
  run_post "(cd $(q "$dens_dir") && python -m printe.ltr_dens --model ${model} --output $(q "$(pwd -P)/all_LTR_density.pdf") --miu ${mutation_rate} --gradient)"
else
  echo "No generation has dated LTR-RTs; all_LTR_density.pdf skipped." | tee -a "$LOG"
fi

if [[ $postproc_failed -gt 0 ]]; then
  echo "Post-processing finished at $(date) with ${postproc_failed} failed step(s); see ${ERR}." | tee -a "$LOG"
  exit 1
fi
echo "Post-processing completed at $(date)" | tee -a "$LOG"

# END
