"""Shared utilities for PrinTE grid and guided search."""

import math
import os
import re
import secrets
import stat
from pathlib import Path

# pipeline.log markers written by PrinTE.sh (and project_terminal for a hard breach)
_RESUMED_PREFIX = "=== Resumed"
_STOP_MARKERS = ("Stopping at generation", "Stopping at iteration")
_DONE_MARKER = "Pipeline completed at"
_FINAL_FASTA_RE = re.compile(r"gen(\d+)_final\.fasta")


def run_status(log_path) -> str:
    """
    Whether a PrinTE run finished, from its pipeline.log: "stopped_early", "completed"
    or "running_or_failed".

    Only the text after the last line starting '=== Resumed' counts (the whole log when
    there is none; --continue appends that banner). A stop line ('Stopping at generation',
    or 'Stopping at iteration' from a hard breach) means the run stopped early; otherwise
    'Pipeline completed at' means it completed; otherwise, or without a readable log, it
    is still running or it failed.
    """
    stopped = done = False
    try:
        with open(log_path, errors="replace") as fh:
            for line in fh:
                if line.startswith(_RESUMED_PREFIX):
                    stopped = done = False
                    continue
                if any(marker in line for marker in _STOP_MARKERS):
                    stopped = True
                if _DONE_MARKER in line:
                    done = True
    except OSError:
        return "running_or_failed"
    if stopped:
        return "stopped_early"
    return "completed" if done else "running_or_failed"


def last_segment(lines: list[str]) -> list[str]:
    """The log lines the run-status rule reads: those after the last line starting
    '=== Resumed' (all of them when there is none)."""
    start = 0
    for i, line in enumerate(lines):
        if line.startswith(_RESUMED_PREFIX):
            start = i + 1
    return lines[start:]


def final_generation(run_dir) -> int | None:
    """A run's last completed generation: last_gen of its printe_state.tsv, when that names a
    generation whose gen<N>_final.fasta is there; else the largest N with gen<N>_final.fasta
    in run_dir (a folder of an earlier PrinTE, whose state, if any, has no last_gen); None
    when there is none. gen*_final files past last_gen are a cut-off step's or another run's."""
    state = Path(run_dir) / "printe_state.tsv"
    try:
        lines = state.read_text().splitlines()
    except OSError:
        lines = []
    for line in lines:
        key, _, value = line.partition("\t")
        if key == "last_gen" and value.strip().isdigit():
            last = int(value)
            return last if last > 0 and (Path(run_dir) / f"gen{last}_final.fasta").is_file() else None
    gens = [int(m.group(1)) for p in Path(run_dir).iterdir()
            if (m := _FINAL_FASTA_RE.fullmatch(p.name))]
    return max(gens, default=None)


def atomic_write_text(path, text: str) -> None:
    """
    Write text to path through a temporary file in the same folder, then os.replace it,
    so a reader never sees a half-written file and a writer killed mid-way leaves the old
    file whole. Line endings are written as given. The file keeps the mode of the file it
    replaces; a new file gets the usual mode under the umask (the temporary file is
    created with 0o666, which the kernel masks).
    """
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    mode = stat.S_IMODE(path.stat().st_mode) if path.exists() else None
    tmp = path.with_name(f".{path.name}.{os.getpid()}.{secrets.token_hex(4)}.tmp")
    fd = os.open(tmp, os.O_WRONLY | os.O_CREAT | os.O_EXCL, 0o666)
    try:
        with os.fdopen(fd, "w", newline="") as fh:
            fh.write(text)
        if mode is not None:
            os.chmod(tmp, mode)
        os.replace(tmp, path)
    except BaseException:
        tmp.unlink(missing_ok=True)
        raise


def format_sci(x: float) -> str:
    """
    Format floats like 1e-07 -> '1e-7', 2.5e-12 -> '2.5e-12'
    so directory names stay readable/stable.
    """
    s = f"{x:.12g}"
    s = s.replace("E", "e")
    # Strip leading zeros from exponent: e-07 -> e-7, e+03 -> e+3
    if "e-" in s:
        base, exp = s.split("e-")
        s = f"{base}e-{exp.lstrip('0') or '0'}"
    elif "e+" in s:
        base, exp = s.split("e+")
        s = f"{base}e+{exp.lstrip('0') or '0'}"
    elif "e" in s:
        base, exp = s.split("e")
        s = f"{base}e{exp.lstrip('0') or '0'}"
    return s


def build_logspace_values(start: float, end: float, count: int, name: str = "*") -> list[str]:
    """
    Build `count` values log10-spaced between start and end (inclusive), each once.
    Handles start > end or start < end. A count of 1 takes the single value of a
    range whose start equals its end. name labels the --<name>-* options in errors.
    """
    if start <= 0 or end <= 0:
        raise ValueError(f"--{name}-start and --{name}-end must be positive for log spacing.")
    if count < 1 or (count == 1 and start != end):
        raise ValueError(f"--{name}-count must be >= 2 to define a range (1 only when "
                         f"--{name}-start equals --{name}-end).")

    log_s = math.log10(start)
    log_e = math.log10(end)

    values = []
    for i in range(count):
        t = i / (count - 1) if count > 1 else 0.0
        log_v = log_s + (log_e - log_s) * t
        v = format_sci(10 ** log_v)
        if v not in values:  # start == end, or neighbors that print alike
            values.append(v)
    return values


def dir_name_from_combo(ir, dr, sr, lb):
    return f"insertion_rates_{ir}_deletion_rates_{dr}_solo_ratio_{sr}_length_bias_{lb}"


def relpath_from(workdir: Path, user_path: str, base_cwd: Path) -> str:
    """
    Convert a user-supplied path (relative to base_cwd) into a path usable from workdir.
    - If user_path is absolute, return it.
    - Else treat it as relative to base_cwd (where script was launched),
      then compute relative path from workdir.
    """
    p = Path(user_path).expanduser()
    if p.is_absolute():
        return str(p)

    abs_target = (base_cwd / p).resolve()
    return os.path.relpath(str(abs_target), str(workdir.resolve()))


def validate_inputs(args):
    """
    Light validation: ensure required script/files exist (as typed),
    so tab-completion helps users catch mistakes early.
    """
    if getattr(args, "printe_script", "") is None:
        # The PrinTE.sh the printe command runs: this checkout's, an installed one, or
        # the container's. It exits with where it looked when there is none.
        from printe._cli import _pipeline
        args.printe_script = str(_pipeline())
    te_lib = getattr(args, "te_lib", None)
    clean_lib = getattr(args, "clean_lib", None)
    lib_label = "--clean-lib" if clean_lib else "--te-lib"
    lib_path = clean_lib or te_lib
    if not lib_path:
        raise FileNotFoundError("Provide either --te-lib or --clean-lib")

    for label, p, must_exist in [
        ("--printe-script", args.printe_script, True),
        ("--bed", args.bed, True),
        ("--fasta", args.fasta, True),
        (lib_label, lib_path, True),
        ("--ratios", args.ratios, True),
    ]:
        pp = Path(p).expanduser()
        if must_exist and not pp.exists():
            raise FileNotFoundError(f"{label} path does not exist: {p}")

    if args.ge <= 0 or args.st <= 0:
        raise ValueError("--ge and --st must be > 0")
    if args.ge % args.st:
        raise ValueError(f"--ge {args.ge} is not a multiple of --st {args.st}: PrinTE runs "
                         "--ge generations in steps of --st")
    if args.mngs >= args.mxgs:
        raise ValueError(f"--mngs ({args.mngs}) must be below --mxgs ({args.mxgs})")
    if args.threads < 1:
        raise ValueError("--threads must be >= 1")
    if args.tstv <= 0:
        raise ValueError("--tstv must be > 0")
    try:
        mut = float(args.mut)
    except (TypeError, ValueError):
        mut = math.nan
    if not mut > 0:  # also refuses nan
        raise ValueError(f"--mut must be a number above 0, got {args.mut!r}")
    for name in ("ins_start", "ins_end", "del_start", "del_end"):  # init's rate ranges
        value = getattr(args, name, None)
        if value is not None and not value > 0:
            raise ValueError(f"--{name.replace('_', '-')} must be above 0, got {value:g}")
    _check_step_range(args, "sr", "solo-LTR % (PrinTE -sr)", 0, 100)
    _check_step_range(args, "k", "length bias (PrinTE -k)", 0, None)
    if getattr(args, "slurm_time", None) is not None:
        from .slurm_sbatch import slurm_time_minutes
        slurm_time_minutes(args.slurm_time)


def _check_step_range(args, name, what, lo, hi):
    """init's --<name>-start/-end/-step: whole numbers from lo (up to hi), start <= end,
    step >= 1. Skipped for callers without the range (a run's own arguments)."""
    start, end, step = (getattr(args, f"{name}_{part}", None) for part in ("start", "end", "step"))
    if start is None or end is None or step is None:
        return
    for part, value in (("start", start), ("end", end)):
        if value < lo or (hi is not None and value > hi):
            bound = f"from {lo} to {hi}" if hi is not None else f"{lo} or more"
            raise ValueError(f"--{name}-{part} {value}: the {what} must be {bound}")
    if start > end:
        raise ValueError(f"--{name}-start {start} is above --{name}-end {end}")
    if step < 1:
        raise ValueError(f"--{name}-step must be 1 or more, got {step}")


def build_printe_cmd(
    combo: tuple[str, str, int, int],
    args,
    workdir: Path,
    base_cwd: Path
) -> list[str]:
    ir, dr, sr, lb = combo

    printe_script = relpath_from(workdir, args.printe_script, base_cwd)
    bed = relpath_from(workdir, args.bed, base_cwd)
    fasta = relpath_from(workdir, args.fasta, base_cwd)
    ratios = relpath_from(workdir, args.ratios, base_cwd)

    clean_lib = getattr(args, "clean_lib", None)
    if clean_lib:
        lib_flag, lib_path = "--clean_lib", relpath_from(workdir, clean_lib, base_cwd)
    else:
        lib_flag, lib_path = "--TE_lib", relpath_from(workdir, args.te_lib, base_cwd)

    margin = float(getattr(args, "stop_margin", 0.0) or 0.0)
    stop_max = round(args.mxgs * (1 + margin))
    stop_min = round(args.mngs * (1 - margin))

    cmd = [
        "bash", printe_script,
        "-ge", str(args.ge),
        "-st", str(args.st),
        "-F", f"{ir},{dr}",
        "-m", str(args.mut),
        "-mxgs", str(stop_max),
        "-mngs", str(stop_min),
        "-sr", str(sr),
        "-k", str(lb),
        "-TsTv", str(args.tstv),
        "--ex_LTR",
        "--no_postproc",
        lib_flag, str(lib_path),
        "-t", str(args.threads),
        "--bed", str(bed),
        "--fasta", str(fasta),
        "-r", str(ratios),
    ]
    return cmd


def write_combos_tsv(path: Path, combos: list[tuple[str, str, int, int]]):
    atomic_write_text(path, "ir\tdr\tsr\tlb\n" + "".join(
        f"{ir}\t{dr}\t{sr}\t{lb}\n" for ir, dr, sr, lb in combos))


def read_combo_from_tsv(combo_file: Path, combo_index: int) -> tuple[str, str, int, int]:
    """
    combo_index is 0-based index over data lines (excluding header).
    """
    with combo_file.open("r") as f:
        header = f.readline()
        if not header:
            raise ValueError(f"Empty combo file: {combo_file}")
        # Read until desired line
        for i, line in enumerate(f):
            if i == combo_index:
                parts = line.rstrip("\n").split("\t")
                if len(parts) != 4:
                    raise ValueError(f"Bad combo line at index {combo_index}: {line}")
                ir, dr, sr, lb = parts
                return ir, dr, int(sr), int(lb)
    raise IndexError(f"combo_index {combo_index} out of range for {combo_file}")


def write_slurm_array_script(
    sbatch_path: Path,
    args,
    combos_tsv: Path,
    n_tasks: int,
    runner_script: Path,
    show_hint: bool = True,
):
    """Probe the cluster, plan an efficient/portable sbatch array, and write it.

    Thin orchestrator over slurm_introspect (discover) + slurm_sbatch (plan +
    render). `n_tasks` is the number of combos; the emitted array size may be
    smaller when combos are packed onto exclusive whole nodes. Prints the plan, what
    each task requests, and (unless show_hint is False) how to submit chunks.
    """
    from .slurm_introspect import probe_cluster
    from .slurm_sbatch import (
        build_request_from_args,
        describe_request,
        plan_sbatch,
        render_chunk_submitter,
        render_sbatch_script,
        summarize_plan,
    )

    sbatch_path = Path(sbatch_path)
    sbatch_path.parent.mkdir(parents=True, exist_ok=True)

    req = build_request_from_args(args, n_combos=int(n_tasks))
    profile = probe_cluster(req.partition, timeout_s=req.probe_timeout,
                            do_probe=not req.no_probe)
    plan = plan_sbatch(profile, req)

    script = render_sbatch_script(plan, args, Path(runner_script), Path(combos_tsv))
    atomic_write_text(sbatch_path, script)

    submitter = render_chunk_submitter(plan, sbatch_path)
    sub_path = sbatch_path.parent / "submit_chunks.sh"
    if submitter:
        atomic_write_text(sub_path, submitter)
        sub_path.chmod(sub_path.stat().st_mode | stat.S_IXUSR | stat.S_IXGRP | stat.S_IXOTH)
    else:
        sub_path.unlink(missing_ok=True)  # an earlier round's: this round is one array

    print(summarize_plan(plan))
    print(describe_request(plan))
    if submitter and show_hint:
        why = f"[SLURM] {plan.n_elements} array tasks exceed {' and '.join(plan.limits_hit)}"
        if plan.wait_between_chunks:
            print(f"{why} -> submit in {len(plan.chunks)} chunks, each once the one before "
                  f"has left the queue: nohup bash {sub_path} > {sub_path.parent}/"
                  "submit_chunks.log 2>&1 &")
        else:
            print(f"{why} -> submit with: bash {sub_path}")
    return sbatch_path


def write_local_array_script(
    sh_path: Path,
    args,
    combos_tsv: Path,
    n_tasks: int,
    runner_script: Path,
    threads_per_sample: int,
):
    """
    Write a non-SLURM launcher: a bash script that runs the combos in the background on
    this machine, `threads_per_sample` threads each and at most args.threads //
    threads_per_sample at a time, so a round larger than --threads does not start every
    run at once. The script runs on bash 3.2 (macOS): without `wait -n`, it polls for a
    free slot every second, a task being done once it has written its exit status to
    <args.slurm_outdir>/task_<i>.rc (or once its process is gone).

    Per-task stdout/stderr go to <args.slurm_outdir>/task_<i>.{out,err}. The script waits
    for every task and exits 1, naming each failed task, when any failed.

    Recommended invocation (so processes survive logout):
        nohup bash <sh_path> > submit.log 2>&1 &

    The script is replaced in one step (temporary file + rename), so a launcher of an
    earlier round that is still running keeps reading its own copy.
    """

    last_idx = n_tasks - 1
    logdir = args.slurm_outdir or "slurm_logs"
    total_threads = int(args.threads)
    max_jobs = min(n_tasks, max(1, total_threads // max(1, threads_per_sample)))

    clean_lib = getattr(args, "clean_lib", None)
    lib_arg = f'--clean-lib "{clean_lib}"' if clean_lib else f'--te-lib "{args.te_lib}"'

    contents = f"""#!/bin/bash
# Non-SLURM launcher: runs the {n_tasks} combos on this machine, at most {max_jobs} at a time.
# Each combo gets {threads_per_sample} thread(s)  ({total_threads} threads / {n_tasks} tasks).
#
# Recommended (survives logout):
#   nohup bash "$0" > submit.log 2>&1 &

set -u
trap '' HUP    # as under nohup: a closed session does not stop the runs

LOGDIR="{logdir}"
MAX_JOBS={max_jobs}
mkdir -p "$LOGDIR"

echo "[INFO] Host: $(hostname)"
echo "[INFO] Date: $(date)"
echo "[INFO] PWD:  $(pwd)"
echo "[INFO] Launching {n_tasks} task(s), {threads_per_sample} thread(s) each, at most $MAX_JOBS at a time"

# One combo; its exit status goes to $LOGDIR/task_<i>.rc
run_task() {{
  python -m printe.grid.guided_search \\
    --run-one \\
    --combo-file "{combos_tsv}" \\
    --combo-index "$1" \\
    --printe-script "{args.printe_script}" \\
    --ge "{args.ge}" \\
    --st "{args.st}" \\
    --mut "{args.mut}" \\
    --mxgs "{args.mxgs}" \\
    --mngs "{args.mngs}" \\
    --stop-margin "{getattr(args, 'stop_margin', 0.0)}" \\
    --tstv "{args.tstv}" \\
    --threads "{threads_per_sample}" \\
    --bed "{args.bed}" \\
    --fasta "{args.fasta}" \\
    {lib_arg} \\
    --ratios "{args.ratios}" \\
    > "$LOGDIR/task_$1.out" 2> "$LOGDIR/task_$1.err"
  echo $? > "$LOGDIR/task_$1.rc"
}}

# The tasks started so far that are still running: polled, as bash 3.2 (macOS) cannot
# wait for whichever task ends first
PIDS=()
running() {{
  local n=0 j=0
  while (( j < ${{#PIDS[@]}} )); do
    if [[ ! -e "$LOGDIR/task_$j.rc" ]] && kill -0 "${{PIDS[$j]}}" 2> /dev/null; then
      n=$((n + 1))
    fi
    j=$((j + 1))
  done
  echo "$n"
}}

for i in $(seq 0 {last_idx}); do
  while (( i >= MAX_JOBS )) && (( $(running) >= MAX_JOBS )); do sleep 1; done
  rm -f "$LOGDIR/task_$i.rc"
  run_task "$i" &
  PIDS[$i]=$!
done

echo "[INFO] Launched all {n_tasks} task(s). Per-task logs: $LOGDIR/task_<i>.{{out,err}}"
echo "[INFO] Waiting for all tasks to finish..."
wait
# A run that stops early, outside the size band, still exits 0; any other exit is a
# failure, named here so a round that ran nothing does not pass for a finished one.
FAILED=0
for i in $(seq 0 {last_idx}); do
  rc=$(cat "$LOGDIR/task_$i.rc" 2> /dev/null) || rc="none"
  rm -f "$LOGDIR/task_$i.rc"
  if [[ $rc != 0 ]]; then
    FAILED=$((FAILED + 1))
    echo "[ERROR] task $i failed; see $LOGDIR/task_$i.err" >&2
  fi
done
if (( FAILED )); then
  echo "[ERROR] $FAILED of {n_tasks} task(s) failed: $(date)" >&2
  exit 1
fi
echo "[INFO] All tasks complete: $(date)"
"""

    atomic_write_text(sh_path, contents)
    sh_path.chmod(sh_path.stat().st_mode | stat.S_IXUSR | stat.S_IXGRP | stat.S_IXOTH)


def genome_bp(path) -> int:
    """
    Genome size in bases.

    A path ending in .fai sums the length column. For a FASTA, a sibling
    <path>.fai that is not older than the FASTA is used; otherwise the bases
    on non-header lines are counted.
    """
    path = Path(path)
    if path.suffix == ".fai":
        return _sum_fai(path)
    fai = path.with_name(path.name + ".fai")
    if fai.exists() and fai.stat().st_mtime >= path.stat().st_mtime:
        return _sum_fai(fai)
    total = 0
    with open(path) as f:
        for line in f:
            if not line.startswith(">"):
                total += len(line.strip())
    return total


def _sum_fai(fai: Path) -> int:
    """Sum of the length column (2) of a samtools .fai index; a malformed or empty
    index raises ValueError naming the file."""
    total = 0
    with open(fai) as f:
        for n, line in enumerate(f, 1):
            if not line.strip():
                continue
            fields = line.split("\t")
            try:
                total += int(fields[1])
            except (IndexError, ValueError):
                raise ValueError(f"{fai}: line {n} is not a .fai line (name, then "
                                 "length, tab-separated); rebuild it with samtools "
                                 "faidx") from None
    if total == 0:
        raise ValueError(f"{fai} is empty; rebuild it with samtools faidx")
    return total
