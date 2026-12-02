#!/usr/bin/env python3
"""
Unattended driver for the guided-search loop.

Each round runs:
  1. printe-grid harvest --run-dir .
  2. python -m printe.grid.purge_intermediates --execute     (skipped with --no-purge)
  3. (count hits in training_data.tsv; stop if >= --target-hits, or once --max-rounds
     rounds have been launched: the last one is harvested and purged before that stop)
  4. printe-grid next --samples N --explore-frac F
  5. Launch sims — mode depends on scheduler detected from search_state.json:
       local  : bash slurm_grid/submit_array.sh  (FOREGROUND — blocks until done)
       slurm  : sbatch submit_array.sbatch (or submit_chunks.sh), then polls
                squeue until no active tasks remain for the job name.

Scheduler detection
-------------------
The scheduler is read from search_state.json → slurm_args.scheduler.  If the
key is absent the scheduler defaults to 'local' (preserving behavior for any
run directory created before SLURM support was added).  In slurm mode the
script verifies that sbatch and squeue are on PATH at startup and aborts with
a clear message if they are not.

Re-launching / resumability
----------------------------
Re-launching the script is safe: on startup it reconciles the current round
before the first harvest.  In slurm mode, reconcile_round_slurm attaches to an
in-flight array job, skips a round that already completed, submits one that was
never launched, or proceeds directly to harvest when tasks ran with partial
failures.  In local mode the script waits for any genuinely-running sims (a
live worker process, or a param dir with recent on-disk writes) to finish
before harvesting; idle dirs left behind by a killed run are treated as dead
and are not waited on.

State lives in search_state.json, training_data.tsv, and the on-disk param dirs.

Run it under nohup so it survives ssh logout:

    nohup python -m printe.grid.run_loop \\
        --target-hits 200 \\
        --max-rounds 50 \\
        --samples 100 --explore-frac 0.1 \\
        > orchestrator.log 2>&1 &

Tail orchestrator.log to monitor. To stop early: kill the orchestrator PID.
In slurm mode the already-submitted array job will run to completion, but no
new round will be launched.
"""

import argparse
import csv
import getpass
import json
import os
import pwd
import re
import shutil
import signal
import subprocess
import sys
import time
from datetime import datetime
from pathlib import Path

# Reuse grid_utils' dir-name format so run_loop and guided_search agree on
# parameter directory names.
from .grid_utils import dir_name_from_combo, run_status
from .slurm_sbatch import declared_chunk_count

_DIR_RE = re.compile(
    r"^insertion_rates_[^_]+(?:e[+-]?\d+)?"
    r"_deletion_rates_[^_]+(?:e[+-]?\d+)?"
    r"_solo_ratio_\d+_length_bias_\d+$"
)
_GUIDED_SEARCH_MODULE = "printe.grid.guided_search"


def guided_search_cmd(*cli_args: str) -> list:
    """Command that runs guided_search as a module (it uses package imports)."""
    return [sys.executable, "-m", _GUIDED_SEARCH_MODULE, *cli_args]


def purge_cmd() -> list:
    """Command that purges the finished runs' intermediates, run as a module (it uses
    package imports)."""
    return [sys.executable, "-m", "printe.grid.purge_intermediates",
            "--run-dir", ".", "--execute"]


def is_worker(argv, combo_path, cwd=None) -> bool:
    """True if argv is a sim worker of the search whose combos files sit beside combo_path.

    A local worker is launched by slurm_grid/submit_array.sh as
      python -m printe.grid.guided_search --run-one --combo-file <tsv> ...
    It must run the guided_search module with --run-one and read a combos file from
    this search's launcher folder (each round's array reads its own
    combos_round_<N>.tsv there). The launcher writes that path relative to the run
    dir, so a relative value is resolved against the worker's cwd when known (/proc
    on Linux); when cwd is unknown a relative value is accepted. This keeps two
    searches by one user on one machine from counting each other's workers.
    """
    argv = list(argv)
    if _GUIDED_SEARCH_MODULE not in argv or "--run-one" not in argv:
        return False
    if "--combo-file" not in argv:
        return False
    i = argv.index("--combo-file")
    if i + 1 >= len(argv):
        return False
    val = Path(argv[i + 1])
    want = Path(combo_path).resolve().parent
    if val.is_absolute():
        return val.resolve().parent == want
    if cwd is None:
        return True
    return (Path(cwd) / val).resolve().parent == want


def _proc_cwd(pid: int):
    try:
        return Path(os.readlink(f"/proc/{pid}/cwd"))
    except OSError:
        return None


def read_search_state(run_dir: Path) -> dict:
    """Parse search_state.json from the run directory."""
    with open(run_dir / "search_state.json") as fh:
        return json.load(fh)


def detect_scheduler(state: dict) -> str:
    """Return the scheduler ('slurm' or 'local') from persisted state.

    Defaults to 'local' when the key is absent. This is intentional and differs
    from guided_search.py's legacy 'slurm' default: run_loop.py was local-only
    before SLURM support existed, so any state file lacking the 'scheduler' key
    was necessarily a local run (SLURM rounds were driven manually, never by
    run_loop). Defaulting legacy files to 'local' preserves run_loop's history;
    do not change this to 'slurm'.
    """
    return state.get("slurm_args", {}).get("scheduler", "local")


def log(msg: str) -> None:
    print(f"[{datetime.now().isoformat(timespec='seconds')}] {msg}", flush=True)


def is_finished(log_path: Path) -> bool:
    """True when the run completed or stopped early (the run-status rule on its log)."""
    return run_status(log_path) != "running_or_failed"


def _current_user() -> str:
    """Name of the user running this process (its numeric id if it has no name)."""
    try:
        return pwd.getpwuid(os.getuid()).pw_name
    except KeyError:
        return str(os.getuid())


def count_live_workers(combo_path) -> int:
    """Count this search's live sim worker processes (portable: Linux + macOS).

    Uses `ps -U <user> -ww -o pid=,args=`, accepted by both procps (Linux) and BSD
    ps (macOS): -U selects the current user's processes (another user's worker
    folder cannot be read from /proc, so their searches would look like this one),
    -ww disables command-line truncation, and the trailing '=' on each -o field
    suppresses the header row. A worker is identified by is_worker (guided_search
    module + --run-one + this combos file). Best-effort: returns 0 if ps is missing,
    errors, or prints nothing parseable — mtime staleness (see inflight_summary) then
    carries the liveness decision alone, so a `ps` quirk can never make startup hang.
    """
    try:
        res = subprocess.run(
            ["ps", "-U", _current_user(), "-ww", "-o", "pid=,args="],
            capture_output=True, text=True, check=False,
        )
    except (FileNotFoundError, OSError):
        return 0
    if res.returncode != 0:
        return 0
    self_pid = os.getpid()
    n = 0
    for line in res.stdout.splitlines():
        parts = line.strip().split(None, 1)
        if len(parts) != 2:
            continue
        pid_str, argv = parts
        try:
            pid = int(pid_str)
        except ValueError:
            continue
        if pid == self_pid:
            continue
        if is_worker(argv.split(), combo_path, _proc_cwd(pid)):
            n += 1
    return n


def _dir_last_mtime(d: Path) -> float:
    """Newest mtime among a param dir and its immediate files.

    PrinTE writes pipeline.log and the gen*_final.* outputs directly into the
    param dir, so a top-level (non-recursive) scan captures active progress
    cheaply. Returns 0.0 if nothing under the dir can be stat'd.
    """
    newest = 0.0
    try:
        newest = d.stat().st_mtime
    except OSError:
        pass
    try:
        entries = list(d.iterdir())
    except OSError:
        return newest
    for f in entries:
        try:
            m = f.stat().st_mtime
        except OSError:
            continue
        if m > newest:
            newest = m
    return newest


def inflight_summary(run_dir: Path, stale_secs: int,
                     slurm_dir: str = "slurm_grid") -> tuple:
    """Classify unfinished param dirs by liveness -> (workers, fresh, stale).

    workers : live sim worker processes for this checkout (process-table signal;
              coarse — not attributed to a specific dir).
    fresh   : dirs with an unfinished pipeline.log written within stale_secs
              (recent on-disk activity -> genuinely progressing).
    stale   : dirs with an unfinished pipeline.log idle >= stale_secs (candidate
              ghosts left by a sim that was killed mid-run).

    A dir counts as "in progress" only when work is actually happening: a live
    worker exists, or the dir shows recent writes. An unfinished-but-idle dir with
    no worker is dead — the old marker-only check treated it as running forever,
    which is what hung the orchestrator on ghost sims.
    """
    workers = count_live_workers(run_dir / slurm_dir / "combos.tsv")
    now = time.time()
    fresh = 0
    stale = 0
    for d in run_dir.iterdir():
        if not d.is_dir() or not _DIR_RE.match(d.name):
            continue
        log_path = d / "pipeline.log"
        if not log_path.exists() or is_finished(log_path):
            continue
        if (now - _dir_last_mtime(d)) < stale_secs:
            fresh += 1
        else:
            stale += 1
    return workers, fresh, stale


def count_hits(tsv_path: Path) -> int:
    if not tsv_path.exists():
        return 0
    n = 0
    with open(tsv_path) as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        for row in reader:
            if row.get("direction") == "hit":
                n += 1
    return n


def read_combos(combos_tsv: Path):
    """Parse slurm_grid/combos.tsv -> list of (ir, dr, sr, lb) (ir/dr str, sr/lb int)."""
    combos = []
    with open(combos_tsv) as fh:
        next(fh, None)  # skip header
        for line in fh:
            line = line.rstrip()
            if not line:
                continue
            ir, dr, sr, lb = line.split("\t")
            combos.append((ir, dr, int(sr), int(lb)))
    return combos


def round_progress(run_dir: Path, combos: list) -> tuple:
    """Return (n_expected, n_started, n_done) for the given round's combos.

    n_started = param dirs that exist; n_done = those whose pipeline.log is finished.
    """
    n_expected = len(combos)
    n_started = 0
    n_done = 0
    for ir, dr, sr, lb in combos:
        d = run_dir / dir_name_from_combo(ir, dr, sr, lb)
        if d.is_dir():
            n_started += 1
            if is_finished(d / "pipeline.log"):
                n_done += 1
    return n_expected, n_started, n_done


def squeue_active(job_name: str) -> int:
    """Count this user's active array tasks for job_name.

    Returns the count (>=0), or -1 on a transient squeue error. Raises SystemExit
    if squeue is not installed.
    """
    user = getpass.getuser()
    try:
        res = subprocess.run(
            ["squeue", "-h", "-r", "-u", user, "-n", job_name, "-o", "%i"],
            capture_output=True, text=True, check=False,
        )
    except FileNotFoundError:
        raise SystemExit(
            "scheduler is 'slurm' but `squeue` was not found on PATH. Run "
            "`python -m printe.grid.run_loop` "
            "where Slurm client commands are available (e.g. a login node)."
        ) from None
    if res.returncode != 0:
        log(f"  WARNING: squeue exited {res.returncode}: {res.stderr.strip()}")
        return -1
    return sum(1 for ln in res.stdout.splitlines() if ln.strip())


def sbatch_submit(run_dir: Path, sbatch_rel: str) -> str:
    """sbatch --parsable the array script from run_dir; return the job id."""
    try:
        res = subprocess.run(
            ["sbatch", "--parsable", sbatch_rel],
            cwd=str(run_dir), capture_output=True, text=True, check=False,
        )
    except FileNotFoundError:
        raise SystemExit(
            "scheduler is 'slurm' but `sbatch` was not found on PATH. Run "
            "`python -m printe.grid.run_loop` "
            "where Slurm client commands are available (e.g. a login node)."
        ) from None
    if res.returncode != 0:
        raise SystemExit(f"sbatch failed (exit {res.returncode}): {res.stderr.strip()}")
    job_id = res.stdout.strip().split(";")[0]
    log(f"  submitted array job {job_id} ({sbatch_rel})")
    return job_id


def wait_for_slurm_round(job_name: str, poll_seconds: int) -> None:
    """Block until no active Slurm tasks remain for job_name."""
    # Initial sleep so a just-submitted job is registered before the first check.
    time.sleep(poll_seconds)
    unknown_streak = 0
    waited = poll_seconds
    while True:
        n = squeue_active(job_name)
        if n == 0:
            log(f"  slurm: no active '{job_name}' tasks remain; round complete "
                f"(waited ~{waited}s).")
            return
        if n < 0:
            unknown_streak += 1
            if unknown_streak >= 5:
                raise SystemExit(
                    "squeue failed 5 times in a row; cannot track job state. "
                    "Investigate the scheduler, then re-launch "
                    "`python -m printe.grid.run_loop` to resume."
                )
            log(f"  slurm: squeue unavailable (streak {unknown_streak}); "
                f"retrying in {poll_seconds}s")
        else:
            unknown_streak = 0
            # A stable active count is normal for SLURM (tasks queue/run for hours),
            # so we report cumulative elapsed time instead of warning on no change.
            log(f"  slurm: {n} active '{job_name}' task(s) after ~{waited}s; "
                f"sleeping {poll_seconds}s")
        time.sleep(poll_seconds)
        waited += poll_seconds


def launch_round_slurm(run_dir: Path, slurm_dir: str, job_name: str,
                       poll_seconds: int) -> None:
    """Submit the current round's array job (single or chunked) and wait for it.

    submit_chunks.sh is the current round's only when this round's submit_array.sbatch
    records more than one chunk in its header (the two are written together); a submitter
    left by an earlier round is ignored.
    """
    chunks = run_dir / slurm_dir / "submit_chunks.sh"
    sbatch = run_dir / slurm_dir / "submit_array.sbatch"
    current = chunks.exists() and (not sbatch.exists()
                                   or (declared_chunk_count(sbatch) or 1) > 1)
    if chunks.exists() and not current:
        log(f"  slurm: ignoring {slurm_dir}/submit_chunks.sh, this round's "
            "submit_array.sbatch is a single array")
    if current:
        log(f"  slurm: launching chunked submitter {slurm_dir}/submit_chunks.sh")
        rc = run_cmd("chunks", ["bash", f"{slurm_dir}/submit_chunks.sh"],
                     cwd=run_dir)
        if rc != 0:
            raise SystemExit(f"submit_chunks.sh failed (exit {rc})")
    else:
        sbatch_submit(run_dir, f"{slurm_dir}/submit_array.sbatch")
    wait_for_slurm_round(job_name, poll_seconds)


def reconcile_round_slurm(run_dir: Path, slurm_dir: str, job_name: str,
                          poll_seconds: int) -> None:
    """Ensure the current round is complete before the loop's first harvest.

    Idempotent across controller restarts: attaches to an in-flight array, leaves a
    finished one alone, or submits one that was never launched.
    """
    combos_tsv = run_dir / slurm_dir / "combos.tsv"
    if not combos_tsv.exists():
        raise SystemExit(
            f"{combos_tsv} not found; run printe-grid init (or next) first."
        )
    combos = read_combos(combos_tsv)
    n_exp, n_started, n_done = round_progress(run_dir, combos)

    active = squeue_active(job_name)
    tries = 0
    while active < 0 and tries < 5:
        time.sleep(poll_seconds)
        active = squeue_active(job_name)
        tries += 1
    if active < 0:
        raise SystemExit("squeue repeatedly failed at startup; cannot reconcile state.")

    if active > 0:
        log(f"reconcile: round combos={n_exp}, dirs={n_started}, finished={n_done}, "
            f"squeue active={active} -> attaching to in-flight job")
        wait_for_slurm_round(job_name, poll_seconds)
    elif n_done >= n_exp:
        log(f"reconcile: round combos={n_exp}, finished={n_done}, squeue empty "
            f"-> already complete; proceeding to harvest")
    elif n_started == 0:
        log(f"reconcile: round combos={n_exp}, dirs=0, squeue empty "
            f"-> not yet submitted; submitting now")
        launch_round_slurm(run_dir, slurm_dir, job_name, poll_seconds)
    else:
        log(f"reconcile: round combos={n_exp}, dirs={n_started}, finished={n_done}, "
            f"squeue empty -> ran with failures; proceeding to harvest (partial)")


def wait_for_inflight(run_dir: Path, poll_seconds: int, stale_secs: int,
                      slurm_dir: str = "slurm_grid") -> None:
    """Block until no prior sim batch is still running, then return.

    "Running" = at least one live worker process OR at least one param dir with
    recent writes (see inflight_summary). Unfinished-but-idle dirs with no live
    worker are treated as dead leftovers from a killed run and do NOT block — this
    is the fix for the orchestrator hanging forever on ghost sims.
    """
    workers, fresh, stale = inflight_summary(run_dir, stale_secs, slurm_dir)
    if workers == 0 and fresh == 0:
        if stale:
            log(f"Startup: {stale} unfinished sim dir(s) present but none are "
                f"running (no live worker; logs idle >= {stale_secs}s). Treating "
                f"them as dead from a prior run and proceeding to harvest.")
        return
    log(f"Sims still running at startup: {workers} live worker(s), {fresh} dir(s) "
        f"with recent activity"
        + (f" ({stale} idle dir(s) ignored as dead)" if stale else "")
        + ". Waiting before first harvest...")
    last = (workers, fresh)
    same_count = 0
    while True:
        time.sleep(poll_seconds)
        workers, fresh, stale = inflight_summary(run_dir, stale_secs, slurm_dir)
        if workers == 0 and fresh == 0:
            log("No sims still running; proceeding to harvest.")
            return
        if (workers, fresh) == last:
            same_count += 1
        else:
            same_count = 0
            last = (workers, fresh)
        if same_count and same_count % 30 == 0:
            log(f"  WARNING: {workers} worker(s) / {fresh} active dir(s) unchanged "
                f"for {same_count * poll_seconds}s — sims may be hung. Investigate "
                "or kill orchestrator + clean up.")
        else:
            log(f"  {workers} live worker(s), {fresh} active dir(s); "
                f"sleeping {poll_seconds}s")


def run_cmd(label: str, cmd, cwd: Path, capture_to: Path = None) -> int:
    # start_new_session=True puts the child (and its descendants) in their
    # own session/process group, detached from any controlling tty. Combined
    # with the orchestrator itself running under nohup, this means an ssh
    # logout cannot deliver SIGHUP to any leg of the pipeline.
    log(f"[{label}] $ {' '.join(str(x) for x in cmd)}  (cwd={cwd})")
    if capture_to is not None:
        with open(capture_to, "ab") as fh:
            res = subprocess.run(cmd, cwd=str(cwd),
                                 stdout=fh, stderr=subprocess.STDOUT,
                                 start_new_session=True)
    else:
        res = subprocess.run(cmd, cwd=str(cwd), start_new_session=True)
    log(f"[{label}] exit={res.returncode}")
    return res.returncode


def main():
    ap = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    ap.add_argument("--run-dir", default=".",
                    help="Working dir containing search_state.json (default: cwd)")
    ap.add_argument("--target-hits", type=int, default=200,
                    help="Stop when training_data.tsv has this many 'hit' rows (default: 200)")
    ap.add_argument("--max-rounds", type=int, default=100,
                    help="Most new rounds to launch (safety; default: 100). The last one is "
                         "still waited for, harvested and purged before the loop stops.")
    ap.add_argument("--samples", type=int, default=100,
                    help="--samples passed to 'next' (default: 100)")
    ap.add_argument("--explore-frac", type=float, default=0.1,
                    help="--explore-frac passed to 'next' (default: 0.1)")
    ap.add_argument("--poll-seconds", type=int, default=60,
                    help="Polling interval while waiting for in-progress sims (default: 60)")
    ap.add_argument("--stale-secs", type=int, default=600,
                    help="A sim dir with an unfinished pipeline.log but no live "
                         "worker process and no file writes within this many "
                         "seconds is treated as dead (killed mid-run), not "
                         "in-progress, so startup won't hang on it (default: 600)")
    ap.add_argument("--no-purge", action="store_true",
                    help="Skip the purge_intermediates step")
    ap.add_argument("--start-round", type=int, default=1,
                    help="Round number to label the first iteration (default: 1)")
    args = ap.parse_args()

    run_dir = Path(args.run_dir).resolve()
    if not run_dir.is_dir():
        ap.error(f"--run-dir does not exist: {run_dir}")
    if not (run_dir / "search_state.json").exists():
        ap.error(f"search_state.json not found in {run_dir}; run "
                 f"`printe-grid init` first.")
    state = read_search_state(run_dir)
    scheduler = detect_scheduler(state)
    slurm_args = state.get("slurm_args", {})
    slurm_dir = slurm_args.get("slurm_dir", "slurm_grid")
    job_name = slurm_args.get("slurm_job_name", "printe_grid")

    if scheduler == "slurm":
        for tool in ("sbatch", "squeue"):
            if shutil.which(tool) is None:
                ap.error(
                    f"scheduler is 'slurm' but `{tool}` is not on PATH. Launch "
                    f"`python -m printe.grid.run_loop` where Slurm client commands exist "
                    f"(e.g. a login node)."
                )

    submit_script = run_dir / slurm_dir / "submit_array.sh"  # local launcher only
    tsv_path = run_dir / "training_data.tsv"

    # Quiet SIGHUP so backgrounded launches survive logout cleanly.
    signal.signal(signal.SIGHUP, signal.SIG_IGN)

    log(f"=== Orchestrator starting (PID {os.getpid()}) ===")
    log(f"  run_dir:       {run_dir}")
    log(f"  scheduler:     {scheduler}")
    log(f"  target_hits:   {args.target_hits}")
    log(f"  max_rounds:    {args.max_rounds}")
    log(f"  samples/round: {args.samples}")
    log(f"  explore_frac:  {args.explore_frac}")
    log(f"  purge:         {'OFF (--no-purge)' if args.no_purge else 'ON'}")

    if scheduler == "slurm":
        reconcile_round_slurm(run_dir, slurm_dir, job_name, args.poll_seconds)
    else:
        wait_for_inflight(run_dir, args.poll_seconds, args.stale_secs, slurm_dir)

    # Every round launched is harvested (and purged) before the loop ends: each pass harvests
    # what the round before launched, and --max-rounds stops the loop only after that
    # harvest, never right after a launch.
    launched = 0
    r = args.start_round
    while True:
        log("=== Harvest ===")
        if run_cmd("harvest",
                   guided_search_cmd("harvest", "--run-dir", "."),
                   cwd=run_dir) != 0:
            log("Harvest failed; aborting.")
            sys.exit(2)

        hits = count_hits(tsv_path)
        log(f"  Hits so far: {hits} / target {args.target_hits}")

        # Purge every harvested round, the last included, so the final round's runs do not
        # keep their saved genomes (gen*_final.{fasta,bed,lib,mut.txt}) on disk forever.
        if not args.no_purge:
            # Don't abort on purge failure — it's housekeeping, not pipeline.
            run_cmd("purge", purge_cmd(), cwd=run_dir)

        if hits >= args.target_hits:
            log("Target hit count reached. Done.")
            return
        if launched >= args.max_rounds:
            log(f"Reached --max-rounds {args.max_rounds} with {hits} of {args.target_hits} "
                "hits; every round launched has been harvested. Done.")
            return

        log(f"=== Round {r} ===")
        if run_cmd("next",
                   guided_search_cmd("next", "--samples", str(args.samples),
                                     "--explore-frac", str(args.explore_frac),
                                     "--no-launch-hint"),
                   cwd=run_dir) != 0:
            log("'next' failed; aborting.")
            sys.exit(2)

        if scheduler == "slurm":
            sbatch_path = run_dir / slurm_dir / "submit_array.sbatch"
            chunks_path = run_dir / slurm_dir / "submit_chunks.sh"
            if not sbatch_path.exists() and not chunks_path.exists():
                log(f"Expected {sbatch_path} (or {chunks_path.name}) after 'next', "
                    f"but neither exists. Aborting.")
                sys.exit(2)
            log(f"  launching slurm round {r} and waiting for completion")
            launch_round_slurm(run_dir, slurm_dir, job_name, args.poll_seconds)
            # n_done counts sims whose pipeline.log shows completion. A task that
            # failed/timed out leaves the squeue queue without that marker, so a
            # shortfall here correctly flags genuinely-incomplete sims.
            combos = read_combos(run_dir / slurm_dir / "combos.tsv")
            n_exp, _, n_done = round_progress(run_dir, combos)
            if n_done < n_exp:
                log(f"  WARNING: round {r}: {n_done}/{n_exp} sims completed; "
                    f"harvesting partial results next.")
        else:
            if not submit_script.exists():
                log(f"Expected {submit_script} after 'next', but it is missing. "
                    "Aborting.")
                sys.exit(2)
            round_log = run_dir / f"round_{r:03d}.log"
            log(f"  launching {submit_script.name} (foreground); "
                f"per-round log: {round_log.name}")
            rc = run_cmd("round", ["bash", str(submit_script)],
                         cwd=run_dir, capture_to=round_log)
            if rc != 0:
                log(f"  WARNING: submit_array.sh exited non-zero ({rc}). "
                    "Continuing — harvest will pick up whatever finished.")
        launched += 1
        r += 1


if __name__ == "__main__":
    main()
