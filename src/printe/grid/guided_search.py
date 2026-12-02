#!/usr/bin/env python3
"""
Surrogate-model-guided adaptive parameter search for PrinTE simulations.

Subcommands:
  init    -- Round 0 exploration using Latin Hypercube Sampling
  harvest -- Parse simulation results into training data
  next    -- Train surrogate model and select guided candidates
  map     -- Draw each run's direction over insertion x deletion rate
"""

import argparse
import csv
import hashlib
import io
import json
import math
import os
import pickle
import random as stdlib_random
import re
import secrets
import shutil
import subprocess
import sys
from pathlib import Path
from typing import TYPE_CHECKING

# numpy, scipy and scikit-learn take up to a minute to import on a busy login node, so they
# are imported where they are used: init's Latin hypercube, next's forest. harvest and --help
# need none of them.
if TYPE_CHECKING:
    from sklearn.ensemble import RandomForestRegressor

from . import direction_map
from .grid_utils import (
    atomic_write_text,
    build_printe_cmd,
    dir_name_from_combo,
    final_generation,
    format_sci,
    genome_bp,
    last_segment,
    read_combo_from_tsv,
    run_status,
    validate_inputs,
    write_combos_tsv,
    write_local_array_script,
    write_slurm_array_script,
)
from .slurm_sbatch import slurm_time_minutes

# ---------------------------------------------------------------------------
# Regex patterns for parsing directory names and projection log lines
# ---------------------------------------------------------------------------
_DIR_RE = re.compile(
    r"^insertion_rates_(?P<ins>[^_]+(?:e[+-]?\d+)?)"
    r"_deletion_rates_(?P<del>[^_]+(?:e[+-]?\d+)?)"
    r"_solo_ratio_(?P<sr>\d+)"
    r"_length_bias_(?P<k>\d+)$"
)

_PROJ_RE = re.compile(
    r"Projection\s+\(iter\s+\d+,\s*n=\d+,\s*\d+%\s*observed,\s*R²=(?P<r2>-?[0-9.]+)\):\s*"
    r"point=(?P<point>\d+),\s*empirical\s+95%\s+PI=\[(?P<lo>\d+)\.\.(?P<hi>\d+)\]"
)

# An early stop: the bound line (PrinTE.sh's projection stop) and the "Confidently ..."
# line that every early stop prints, the hard-breach stop of project_terminal included
_TERM_TOO_LARGE_RE = re.compile(r"Empirical PI lower bound .* exceeds maximum"
                                r"|Confidently above target")
_TERM_TOO_SMALL_RE = re.compile(r"Empirical PI upper bound .* is below minimum"
                                r"|Confidently below target")
_TERM_CONTINUING_RE = re.compile(r"Projection within bounds .* Continuing")
# project_terminal's stop on an observed size past a bound; its Projection line holds a
# projection clamped to the bounds, not the size the run reached
_HARD_BREACH_MARK = "(hard breach)"

# The fewest harvested runs the surrogate model is trained on
MIN_TRAINING_ROWS = 30

# Training data TSV column order
_TSV_COLUMNS = [
    "round", "ins", "del", "sr", "k", "genome_size",
    "source", "direction", "r2", "pi_lo", "pi_hi", "weight",
]


def lhs_sample(
    n: int,
    ins_start: float, ins_end: float,
    del_start: float, del_end: float,
    sr_start: int, sr_end: int, sr_step: int,
    k_start: int, k_end: int, k_step: int,
    seed: int = None,
) -> list[tuple[str, str, int, int]]:
    """
    Latin Hypercube Sample over the 4D parameter space.
    ins/del are sampled in log10 space (continuous), then formatted via format_sci.
    sr and k are sampled continuously; the unit interval is cut into one equal share
    per valid step value, so every value, the two ends included, is drawn equally often.
    """
    from scipy.stats.qmc import LatinHypercube

    sr_values = list(range(sr_start, sr_end + 1, sr_step))
    k_values = list(range(k_start, k_end + 1, k_step))

    sampler = LatinHypercube(d=4, seed=seed)
    unit_samples = sampler.random(n=n)

    log_ins_lo = math.log10(min(ins_start, ins_end))
    log_ins_hi = math.log10(max(ins_start, ins_end))
    log_del_lo = math.log10(min(del_start, del_end))
    log_del_hi = math.log10(max(del_start, del_end))

    combos = []
    for row in unit_samples:
        log_ins = log_ins_lo + row[0] * (log_ins_hi - log_ins_lo)
        ins_val = 10 ** log_ins

        log_del = log_del_lo + row[1] * (log_del_hi - log_del_lo)
        del_val = 10 ** log_del

        sr_idx = min(int(row[2] * len(sr_values)), len(sr_values) - 1)
        sr_val = sr_values[sr_idx]

        k_idx = min(int(row[3] * len(k_values)), len(k_values) - 1)
        k_val = k_values[k_idx]

        combos.append((format_sci(ins_val), format_sci(del_val), sr_val, k_val))

    return combos


# ---------------------------------------------------------------------------
# Harvest: parse simulation results into training data
# ---------------------------------------------------------------------------

def parse_dir_name(name: str) -> tuple[str, str, int, int] | None:
    """
    Extract (ins, del, sr, k) from a parameter directory name.

    Expected format:
        insertion_rates_{ir}_deletion_rates_{dr}_solo_ratio_{sr}_length_bias_{k}

    Returns None if the name does not match.
    """
    m = _DIR_RE.match(name)
    if not m:
        return None
    return (m.group("ins"), m.group("del"), int(m.group("sr")), int(m.group("k")))


def parse_last_projection(log_path: Path) -> dict | None:
    """
    Parse the last Projection line and its termination direction from a
    pipeline.log file.

    Returns a dict with keys: point, r2, pi_lo, pi_hi, direction, hard_breach
    or None if the log does not exist or contains no projection lines. Only the
    log after its last '=== Resumed' banner is read, as for the run-status rule.

    Direction is one of: "too_large", "too_small", "continuing". hard_breach is
    True when the run stopped on project_terminal's hard breach.
    """
    log_path = Path(log_path)
    if not log_path.exists():
        return None

    lines = last_segment(log_path.read_text(errors="replace").splitlines())

    # Find the last projection line and its index
    last_proj = None
    last_proj_idx = -1
    for i, line in enumerate(lines):
        m = _PROJ_RE.search(line)
        if m:
            last_proj = m
            last_proj_idx = i

    if last_proj is None:
        return None

    # Determine direction from lines after the last projection
    direction = "continuing"  # default if no termination line follows
    for line in lines[last_proj_idx + 1:]:
        if _TERM_TOO_LARGE_RE.search(line):
            direction = "too_large"
            break
        elif _TERM_TOO_SMALL_RE.search(line):
            direction = "too_small"
            break
        elif _TERM_CONTINUING_RE.search(line):
            direction = "continuing"
            # Don't break: a later projection might override this

    return {
        "point": int(last_proj.group("point")),
        "r2": float(last_proj.group("r2")),
        "pi_lo": int(last_proj.group("lo")),
        "pi_hi": int(last_proj.group("hi")),
        "direction": direction,
        "hard_breach": any(_HARD_BREACH_MARK in line for line in lines[last_proj_idx + 1:]),
    }


def _size_when_stopped(run_dir: Path) -> int | None:
    """
    Genome size (bp) a run had reached when it stopped: the last row of its
    genome_size_trajectory.tsv, else its last gen<N>_final.fasta; None without either.
    """
    from ..estimate_genome_size import read_actual_trajectory  # imports numpy

    trajectory = run_dir / "genome_size_trajectory.tsv"
    if trajectory.exists():
        try:
            sizes = read_actual_trajectory(trajectory)
        except ValueError:
            sizes = {}
        if sizes:
            return sizes[max(sizes)]
    final = final_generation(run_dir)
    if final is None:
        return None
    return genome_bp(run_dir / f"gen{final}_final.fasta")


def finished_sizes(tsv_path: Path) -> tuple[dict, float]:
    """
    Final genome sizes (bp) of the finished runs in an earlier training_data.tsv,
    keyed by (ins, del, sr, k), and the time that table was last written.
    """
    tsv_path = Path(tsv_path)
    if not tsv_path.exists():
        return {}, 0.0
    sizes = {(r["ins"], r["del"], r["sr"], r["k"]): r["genome_size"]
             for r in read_training_data(tsv_path) if r["source"] == "completed"}
    return sizes, tsv_path.stat().st_mtime


def _final_genome_bp(fasta: Path, log: Path, known: int | None, known_at: float) -> int:
    """
    Size in bp of a finished run's final genome. A size from an earlier harvest is
    reused when that table was written after the run's pipeline.log last changed (so
    after the run completed) and the file has not changed since, so a harvest does not
    read every finished genome again. A size equal to the file's byte count was
    recorded as file bytes, not bp, and is measured again.
    """
    if known is not None:
        st = fasta.stat()
        if (st.st_mtime <= known_at and known != st.st_size
                and log.exists() and log.stat().st_mtime < known_at):
            return known
    return genome_bp(fasta)


def harvest_results(
    run_dir: Path,
    ge: int,
    mngs: int,
    mxgs: int,
    current_round: int,
    known_sizes: dict | None = None,
    known_at: float = 0.0,
) -> list[dict]:
    """
    Scan simulation directories under run_dir, build training rows.

    Parameters
    ----------
    run_dir : Path
        Parent directory containing parameter subdirectories.
    ge : int
        Total generations: a run that completed (run-status rule, from its
        pipeline.log) is labeled by its final genome, which must be gen<ge>.
    mngs, mxgs : int
        Min/max genome size bounds for the target range.
    current_round : int
        Round number to tag in training data.
    known_sizes, known_at : dict, float
        Final sizes from an earlier harvest and when they were written
        (see finished_sizes); a final genome unchanged since is not read again.

    A run that stopped early, or is still running, is labeled from the last
    projection in its pipeline.log; after a hard breach, by the size it had
    reached. Returns a list of row dicts (one per labeled simulation), and
    names each skipped folder with the reason on stderr.
    """
    known_sizes = known_sizes or {}
    run_dir = Path(run_dir)
    rows = []
    skipped = []

    for entry in sorted(run_dir.iterdir()):
        if not entry.is_dir():
            continue

        params = parse_dir_name(entry.name)
        if params is None:
            continue

        ins, del_, sr, k = params
        log_path = entry / "pipeline.log"
        status = run_status(log_path)

        if status == "completed":
            final = final_generation(entry)
            if final != ge:
                skipped.append((entry.name, "finished, but has no gen*_final.fasta"
                                if final is None else
                                f"finished at generation {final}, not at --ge {ge}"))
                continue
            # Completed simulation: label by final genome size in bp
            genome_size = _final_genome_bp(
                entry / f"gen{ge}_final.fasta", log_path, known_sizes.get(params), known_at)
            if genome_size > mxgs:
                direction = "too_large"
            elif genome_size < mngs:
                direction = "too_small"
            else:
                direction = "hit"
            rows.append({
                "round": current_round,
                "ins": ins,
                "del": del_,
                "sr": sr,
                "k": k,
                "genome_size": genome_size,
                "source": "completed",
                "direction": direction,
                "r2": "",
                "pi_lo": "",
                "pi_hi": "",
                "weight": 1.0,
            })
            continue

        # Stopped early, or not finished: label by the last projection in pipeline.log
        proj = parse_last_projection(log_path)
        if proj is None:
            skipped.append((entry.name, "stopped early, but pipeline.log has no projection line"
                            if status == "stopped_early" else
                            "not finished (still running, or failed) and no projection in "
                            "pipeline.log yet"))
            continue
        if status == "stopped_early" and proj["direction"] == "continuing":
            skipped.append((entry.name, "stopped early, but pipeline.log does not say whether "
                            "it was too large or too small"))
            continue
        row = {
            "round": current_round,
            "ins": ins,
            "del": del_,
            "sr": sr,
            "k": k,
            "genome_size": proj["point"],
            "source": "projected",
            "direction": proj["direction"],
            "r2": proj["r2"],
            "pi_lo": proj["pi_lo"],
            "pi_hi": proj["pi_hi"],
            # Clamp to [0, 1]: negative R² means the trajectory regression
            # was worse than predicting the mean, so the projected size is
            # not informative — give it zero weight rather than a negative
            # one (sklearn's tree split-finder breaks on negative weights).
            "weight": max(0.0, proj["r2"]),
        }
        if proj["hard_breach"]:
            # The size the run reached, observed: no fit quality or interval, full weight
            size = _size_when_stopped(entry)
            if size is None:
                skipped.append((entry.name, "stopped on a hard breach, but neither "
                                "genome_size_trajectory.tsv nor a gen*_final.fasta gives the "
                                "size it reached"))
                continue
            row.update(genome_size=size, r2="", pi_lo="", pi_hi="", weight=1.0)
        rows.append(row)

    _report_skipped(skipped)
    return rows


def _report_skipped(skipped, shown=5):
    """Say on stderr which folders harvest skipped and why, one line per reason."""
    by_reason = {}
    for name, why in skipped:
        by_reason.setdefault(why, []).append(name)
    for why, names in by_reason.items():
        more = f" and {len(names) - shown} more" if len(names) > shown else ""
        print(f"harvest: skipped {len(names)} folder(s), {why}: "
              f"{', '.join(names[:shown])}{more}", file=sys.stderr)


def write_training_data(
    path: Path,
    rows: list[dict],
    append: bool = False,
) -> None:
    """
    Write (or append) training data rows to a TSV file.

    When appending, deduplicates by (ins, del, sr, k) key, keeping the
    newer row (from the incoming rows list) over existing data, except that
    a run keeps the round it was first harvested in. The table is replaced
    in one step (temporary file + rename).
    """
    path = Path(path)

    if append and path.exists():
        existing = read_training_data(path)
    else:
        existing = []

    # Build a keyed dict: existing first, then new rows overwrite
    seen = {}
    for row in existing:
        key = (str(row["ins"]), str(row["del"]), str(row["sr"]), str(row["k"]))
        seen[key] = row
    for row in rows:
        key = (str(row["ins"]), str(row["del"]), str(row["sr"]), str(row["k"]))
        if key in seen:
            row = {**row, "round": seen[key]["round"]}
        seen[key] = row

    merged = list(seen.values())

    buf = io.StringIO()
    writer = csv.DictWriter(buf, fieldnames=_TSV_COLUMNS, delimiter="\t")
    writer.writeheader()
    for row in merged:
        writer.writerow({col: row.get(col, "") for col in _TSV_COLUMNS})
    atomic_write_text(path, buf.getvalue())


def read_training_data(path: Path) -> list[dict]:
    """
    Read training data TSV back with proper types.

    Type conversions:
    - round, sr, k, genome_size -> int
    - weight -> float
    - r2, pi_lo, pi_hi -> float (if non-empty, else "")
    """
    path = Path(path)
    rows = []

    with open(path, newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        for raw in reader:
            row = dict(raw)

            # Integer fields
            row["round"] = int(row["round"])
            row["sr"] = int(row["sr"])
            row["k"] = int(row["k"])
            row["genome_size"] = int(float(row["genome_size"]))

            # Float field (always present)
            row["weight"] = float(row["weight"])

            # Optional float fields (may be empty string)
            for col in ("r2", "pi_lo", "pi_hi"):
                val = row[col]
                if val and val.strip():
                    row[col] = float(val)
                else:
                    row[col] = ""

            rows.append(row)

    return rows


# ---------------------------------------------------------------------------
# Surrogate model: train, score, and select candidates
# ---------------------------------------------------------------------------

def train_surrogate(
    rows: list[dict],
    n_jobs: int = 1,
) -> "tuple[RandomForestRegressor, float]":
    """
    Train a Random Forest surrogate on training data rows, on n_jobs threads.

    Features: [log10(ins), log10(del), sr, k]
    Target:   log10(genome_size)

    Returns (fitted_model, oob_r2_score).
    Raises ValueError if fewer than MIN_TRAINING_ROWS rows are provided.
    """
    import numpy as np
    from sklearn.ensemble import RandomForestRegressor

    n = len(rows)
    if n < MIN_TRAINING_ROWS:
        raise ValueError(
            f"Need at least {MIN_TRAINING_ROWS} training observations, got {n}"
        )

    X = np.array([
        [math.log10(float(r["ins"])),
         math.log10(float(r["del"])),
         r["sr"],
         r["k"]]
        for r in rows
    ])
    y = np.array([math.log10(float(r["genome_size"])) for r in rows])
    weights = np.array([float(r["weight"]) for r in rows])

    model = RandomForestRegressor(
        n_estimators=200,
        oob_score=True,
        random_state=0,
        n_jobs=n_jobs,
    )
    model.fit(X, y, sample_weight=weights)

    return model, model.oob_score_


def score_candidates(
    model: "RandomForestRegressor",
    candidates: list[tuple[str, str, int, int]],
    target_midpoint: float,
    alpha: float,
) -> list[tuple[tuple[str, str, int, int], float, float, float]]:
    """
    Score candidate parameter combos using an acquisition function.

    Score = -|predicted_log_size - log10(target_midpoint)| + alpha * uncertainty

    Uncertainty is the standard deviation of per-tree predictions.

    Returns list of (combo, score, predicted_log_gs, uncertainty).
    """
    import numpy as np

    log_target = math.log10(target_midpoint)

    X = np.array([
        [math.log10(float(c[0])),
         math.log10(float(c[1])),
         c[2],
         c[3]]
        for c in candidates
    ])

    # Collect per-tree predictions to compute mean and std
    tree_preds = np.array([tree.predict(X) for tree in model.estimators_])
    means = tree_preds.mean(axis=0)
    stds = tree_preds.std(axis=0)

    results = []
    for i, combo in enumerate(candidates):
        pred = float(means[i])
        unc = float(stds[i])
        score = -abs(pred - log_target) + alpha * unc
        results.append((combo, score, pred, unc))

    return results


def round_seed(seed: int, round_num: int) -> int:
    """Seed of one round's candidate draw, derived from the search's seed and the round
    number, so the same state and round always draw the same candidates."""
    digest = hashlib.blake2b(f"{seed}\x1fnext\x1f{round_num}".encode(), digest_size=8).digest()
    return int.from_bytes(digest, "little")


def select_candidates(
    model: "RandomForestRegressor",
    target_midpoint: float,
    alpha: float,
    n_select: int,
    explore_frac: float,
    candidate_pool_size: int,
    existing_keys: set,
    ins_start: float,
    ins_end: float,
    del_start: float,
    del_end: float,
    sr_start: int,
    sr_end: int,
    sr_step: int,
    k_start: int,
    k_end: int,
    k_step: int,
    seed: int = None,
) -> list[tuple[str, str, int, int]]:
    """
    Generate a pool of random candidates, score with the surrogate model,
    and select the top-N via guided exploitation + random exploration.

    ins/del are sampled log-uniformly; sr/k are sampled uniformly from
    their valid step grids.

    Returns a list of (ins_str, del_str, sr, k) tuples.
    """
    rng = stdlib_random.Random(seed)

    sr_values = list(range(sr_start, sr_end + 1, sr_step))
    k_values = list(range(k_start, k_end + 1, k_step))

    log_ins_lo = math.log10(min(ins_start, ins_end))
    log_ins_hi = math.log10(max(ins_start, ins_end))
    log_del_lo = math.log10(min(del_start, del_end))
    log_del_hi = math.log10(max(del_start, del_end))

    # Generate random candidate pool, filtering out existing keys
    pool = []
    attempts = 0
    max_attempts = candidate_pool_size * 10  # safety valve
    while len(pool) < candidate_pool_size and attempts < max_attempts:
        attempts += 1
        log_ins = rng.uniform(log_ins_lo, log_ins_hi)
        ins_str = format_sci(10 ** log_ins)

        log_del = rng.uniform(log_del_lo, log_del_hi)
        del_str = format_sci(10 ** log_del)

        sr = rng.choice(sr_values)
        k = rng.choice(k_values)

        key = (ins_str, del_str, sr, k)
        if key not in existing_keys:
            pool.append(key)

    # Score all candidates
    scored = score_candidates(model, pool, target_midpoint, alpha)

    # Sort by score descending
    scored.sort(key=lambda x: x[1], reverse=True)

    # Split into guided (exploitation) and exploration slots
    n_explore = max(1, int(n_select * explore_frac))
    n_guided = n_select - n_explore

    # Take top-N guided candidates
    guided = [item[0] for item in scored[:n_guided]]

    # Fill exploration slots with random picks from the remaining pool
    remaining = [item[0] for item in scored[n_guided:]]
    if remaining:
        explore = rng.sample(remaining, min(n_explore, len(remaining)))
    else:
        explore = []

    return guided + explore


# ---------------------------------------------------------------------------
# Search state management: persist round-over-round bookkeeping as JSON
# ---------------------------------------------------------------------------

def create_search_state(
    path,
    ge: int,
    mngs: int,
    mxgs: int,
    alpha: float,
    printe_args: dict,
    slurm_args: dict,
    param_ranges: dict | None = None,
    stop_margin: float = 0.0,
    seed: int | None = None,
) -> None:
    """
    Initialise a search_state.json file for a new guided search run.

    Parameters
    ----------
    path : str or Path
        Where to write the JSON file.
    ge : int
        Total generations for the simulation.
    mngs, mxgs : int
        Min / max genome size bounds defining the target range.
    alpha : float
        Initial exploration weight for the acquisition function.
    printe_args, slurm_args : dict
        Passthrough arguments for PrinTE and SLURM job submission.
    param_ranges : dict, optional
        Extra parameter range info to merge into the state dict.
    stop_margin : float
        Fraction by which the early-stop band passed to PrinTE is widened on
        each side of [mngs, mxgs]. Hits are still judged on [mngs, mxgs].
    seed : int, optional
        The search's seed: round 0's Latin hypercube, and the seed every later
        round's candidate draw derives from (see round_seed).
    """
    state = {
        "round": 0,
        "ge": ge,
        "mngs": mngs,
        "mxgs": mxgs,
        "target_midpoint": (mngs + mxgs) // 2,
        "stop_margin": stop_margin,
        "alpha": alpha,
        "seed": seed,
        "total_sims_launched": 0,
        "printe_args": printe_args,
        "slurm_args": slurm_args,
        "rounds": [],
    }
    if param_ranges is not None:
        state.update(param_ranges)

    atomic_write_text(path, json.dumps(state, indent=2))


def load_search_state(path) -> dict:
    """Read and return the search state dict from a JSON file."""
    path = Path(path)
    return json.loads(path.read_text())


def update_search_state(
    path,
    round_num: int,
    samples: int,
    round_type: str,
    explore_frac: float | None,
    alpha_decay: float = 0.7,
    seed: int | None = None,
    combos: str | None = None,
) -> None:
    """
    Record one round's results and advance the search state.

    Appends round info, increments counters, and decays alpha so that
    later rounds shift from exploration toward exploitation.

    Parameters
    ----------
    path : str or Path
        Path to search_state.json.
    round_num : int
        Zero-based round number just completed.
    samples : int
        Number of simulations launched this round.
    round_type : str
        Label for the round (e.g. "exploration", "guided").
    explore_frac : float or None
        Fraction of candidates chosen randomly (None for pure exploration rounds).
    alpha_decay : float
        Multiplicative decay factor applied to alpha each round (default 0.7).
    seed, combos : optional
        The seed this round was drawn with, and the combos file its array reads.
    """
    state = load_search_state(path)

    round_info: dict = {"round": round_num, "samples": samples, "type": round_type}
    if explore_frac is not None:
        round_info["explore_frac"] = explore_frac
    if seed is not None:
        round_info["seed"] = seed
    if combos is not None:
        round_info["combos"] = combos

    state["rounds"].append(round_info)
    state["round"] = round_num + 1
    state["total_sims_launched"] += samples
    state["alpha"] *= alpha_decay

    atomic_write_text(path, json.dumps(state, indent=2))


# ---------------------------------------------------------------------------
# CLI: argument parsing
# ---------------------------------------------------------------------------

def _stop_margin(text: str) -> float:
    """--stop-margin: a fraction from 0 up to, not including, 1."""
    try:
        frac = float(text)
    except ValueError:
        raise argparse.ArgumentTypeError(f"not a number: {text!r}") from None
    if not 0 <= frac < 1:  # also refuses nan
        raise argparse.ArgumentTypeError(
            f"must be from 0 up to (not including) 1, got {text}; at 1 or more the "
            "lower early-stop bound -mngs would fall to 0 or below")
    return frac


def add_printe_args(parser):
    """Add PrinTE pass-through arguments."""
    parser.add_argument("--printe-script", default=None, metavar="PATH",
        help="PrinTE.sh to run. Default: the one the printe command runs.")
    parser.add_argument("--ge", type=int, required=True,
                        help="Generations each simulation runs (PrinTE -ge).")
    parser.add_argument("--st", type=int, required=True,
                        help="Generations between saved genomes (PrinTE -st).")
    parser.add_argument("--mut", required=True,
                        help="Mutation rate, per bp per generation (PrinTE -m).")
    parser.add_argument("--mxgs", type=int, required=True,
                        help="Largest final genome size, in bp, that counts as on target.")
    parser.add_argument("--mngs", type=int, required=True,
                        help="Smallest final genome size, in bp, that counts as on target.")
    parser.add_argument("--stop-margin", type=_stop_margin, default=0.10, metavar="FRAC",
        help="Widen the early-stop band given to PrinTE by FRAC on each side "
             "(-mxgs = mxgs*(1+FRAC), -mngs = mngs*(1-FRAC)); hits are still judged on "
             "[mngs, mxgs]. Early projections overshoot the final size (up to +8%% at "
             "15%% of a run), so a tight band stops good runs. 0 = no margin; must be "
             "below 1. Default: 0.10.")
    parser.add_argument("--tstv", type=float, required=True,
                        help="Transition/transversion ratio (PrinTE -TsTv).")
    parser.add_argument("--threads", "-t", type=int, required=True,
                        help="CPU threads for a whole round, shared by its simulations; "
                             "locally, at most this many run at a time. With --scheduler "
                             "slurm, each task's CPUs unless --slurm-cpus is given.")
    parser.add_argument("--bed", required=True, help="BED of the starting genome (PrinTE -b).")
    parser.add_argument("--fasta", required=True, help="FASTA of the starting genome (PrinTE -f).")
    lib_grp = parser.add_mutually_exclusive_group(required=True)
    lib_grp.add_argument("--te-lib", help="TE library to process (PrinTE -i).")
    lib_grp.add_argument("--clean-lib",
                         help="Pre-built cleaned TE library; skips library processing in PrinTE.sh")
    parser.add_argument("--ratios", required=True,
                        help="TE superfamily ratios file (PrinTE -r).")


def add_slurm_args(parser):
    """Add scheduler / SLURM job submission arguments.

    Defaults auto-detect cluster resources at generation time; any explicit
    --slurm-* value overrides the auto-pick. Probing degrades gracefully.
    """
    parser.add_argument(
        "--scheduler", choices=["local", "slurm"], default="local",
        help="local: write submit_array.sh, which runs the combos on this machine, "
             "splitting --threads between them and running at most --threads at a time. "
             "slurm: write submit_array.sbatch (a cluster-aware array job). Default: local.",
    )
    parser.add_argument("--slurm-dir", default="slurm_grid")
    parser.add_argument("--slurm-submit", action="store_true",
        help="Auto-launch after writing: 'sbatch <path>' for slurm; "
             "'nohup bash <path> > submit.log 2>&1 &' for local.")
    parser.add_argument("--slurm-job-name", default="printe_grid")
    parser.add_argument("--slurm-outdir", default="slurm_logs")

    # Overrides (None => auto-detect). Explicit value always wins.
    parser.add_argument("--slurm-partition", default=None,
        help="Override partition. Default: cluster default partition (probed).")
    parser.add_argument("--slurm-account", default=None,
        help="Account to bill. Default: your only account; with several, SLURM's default "
             "(init names them).")
    parser.add_argument("--slurm-qos", default=None,
        help="Override QOS. Default: probed/omitted.")
    parser.add_argument("--slurm-cpus", type=int, default=None,
        help="CPUs per task, one run each (a few are usually enough). Default: --threads, "
             "at most a node's CPUs.")
    parser.add_argument("--slurm-mem", default=None,
        help="Memory per task (e.g. 8G). Default: 4 x the largest genome a run may reach "
             "(--mxgs widened by --stop-margin, or the starting genome if larger) plus 1 GB.")
    parser.add_argument("--slurm-time", default="24:00:00",
        help="Requested walltime; capped to partition MaxTime if known.")

    # Packing / array behavior
    parser.add_argument("--slurm-pack", choices=["auto", "on", "off"], default="auto",
        help="Pack multiple combos per exclusive whole node. auto: pack only on "
             "exclusive partitions (default). on: force. off: 1 combo per element.")
    parser.add_argument("--slurm-combos-per-node", type=int, default=None,
        help="Override packing factor K (combos per array element).")
    parser.add_argument("--slurm-max-concurrent", type=int, default=None,
        help="Override array %%K throttle (max concurrently running elements).")
    parser.add_argument("--slurm-use-logical-cpus", action="store_true",
        help="Pack to logical CPUs (hyperthreads) instead of physical cores.")
    parser.add_argument("--slurm-no-probe", action="store_true",
        help="Skip cluster introspection; emit a conservative portable script.")
    parser.add_argument("--slurm-probe-timeout", type=int, default=8,
        help="Per-command timeout (s) for cluster introspection. Default: 8.")


def add_param_range_args(parser):
    """Add parameter range arguments for the 4D search space."""
    parser.add_argument("--ins-start", type=float, default=1e-12,
                        help="Insertion rate range, per bp per generation: one end (default 1e-12).")
    parser.add_argument("--ins-end", type=float, default=5e-12,
                        help="Insertion rate range: the other end (default 5e-12).")
    parser.add_argument("--del-start", type=float, default=1e-11,
                        help="Deletion rate range, per bp per generation: one end (default 1e-11).")
    parser.add_argument("--del-end", type=float, default=6e-11,
                        help="Deletion rate range: the other end (default 6e-11).")
    parser.add_argument("--sr-start", type=int, default=5,
                        help="Solo-LTR %% (PrinTE -sr): first value (default 5).")
    parser.add_argument("--sr-end", type=int, default=95,
                        help="Solo-LTR %%: last value (default 95).")
    parser.add_argument("--sr-step", type=int, default=5, help="Solo-LTR %%: step (default 5).")
    parser.add_argument("--k-start", type=int, default=0,
                        help="Length bias of deletions (PrinTE -k): first value (default 0).")
    parser.add_argument("--k-end", type=int, default=10,
                        help="Length bias: last value (default 10, at which long TEs take "
                             "nearly every deletion).")
    parser.add_argument("--k-step", type=int, default=1, help="Length bias: step (default 1).")


def parse_args():
    """Build the main argument parser with init/harvest/next subcommands."""
    p = argparse.ArgumentParser(
        description="Surrogate-model-guided adaptive parameter search for PrinTE."
    )
    p.add_argument("--verbose", "-v", action="store_true")

    sub = p.add_subparsers(dest="command")

    # init
    init_p = sub.add_parser("init", help="Round 0: LHS exploration")
    init_p.add_argument("--samples", "-n", type=int, default=200,
                        help="Simulations in round 0 (default 200).")
    init_p.add_argument("--seed", type=int, default=None,
                        help="Seed of the search: round 0's Latin hypercube, and every later "
                             "round's draw. Default: drawn at random. Saved in "
                             "search_state.json either way, so the search can be repeated.")
    init_p.add_argument("--alpha", type=float, default=0.5,
                        help="Weight of the model's uncertainty when later rounds pick "
                             "settings: higher explores more (default 0.5).")
    add_param_range_args(init_p)
    add_printe_args(init_p)
    add_slurm_args(init_p)

    # harvest
    harv_p = sub.add_parser("harvest", help="Parse simulation results")
    harv_p.add_argument("--run-dir", default=".",
                        help="Folder of the search, where init ran: its runs, "
                             "search_state.json and training_data.tsv (default: here).")
    harv_p.add_argument("--ge", type=int, default=None, help="Default: the value init saved.")
    harv_p.add_argument("--mngs", type=int, default=None, help="Default: the value init saved.")
    harv_p.add_argument("--mxgs", type=int, default=None, help="Default: the value init saved.")

    # map
    map_p = sub.add_parser(
        "map", help="Draw where each run ended (too_large, hit, too_small) over insertion x "
                    "deletion rate", description=direction_map.DESCRIPTION)
    direction_map.add_arguments(map_p)

    # next
    next_p = sub.add_parser("next", help="Guided round using surrogate model")
    next_p.add_argument("--samples", "-n", type=int, default=150,
                        help="Simulations in this round (default 150).")
    next_p.add_argument("--explore-frac", type=float, default=0.15,
                        help="Share of them drawn at random rather than chosen by the model "
                             "(default 0.15).")
    next_p.add_argument("--alpha", type=float, default=None,
                        help="Weight of the model's uncertainty; higher explores more "
                             "(default: the search's current value).")
    next_p.add_argument("--alpha-decay", type=float, default=0.7,
                        help="Factor applied to alpha after this round (default 0.7).")
    next_p.add_argument("--candidate-pool", type=int, default=10000,
                        help="Random settings the model scores to choose from (default 10000).")
    next_p.add_argument("--seed", type=int, default=None,
                        help="Seed this round's candidate draw derives from, with the round "
                             "number. Default: the seed saved by init (0 when none was "
                             "saved).")
    # run_loop launches each round itself, so the command to launch it is not printed
    next_p.add_argument("--no-launch-hint", action="store_true", help=argparse.SUPPRESS)

    return p.parse_args()


def parse_run_one_args():
    """Separate parser for --run-one mode (called from SLURM array tasks)."""
    p = argparse.ArgumentParser(description=argparse.SUPPRESS)
    p.add_argument("--run-one", action="store_true", required=True)
    p.add_argument("--combo-file", required=True)
    p.add_argument("--combo-index", type=int, required=True)
    add_printe_args(p)
    p.set_defaults(stop_margin=0.0)  # the launcher always passes it explicitly
    return p.parse_args()


# ---------------------------------------------------------------------------
# CLI: subcommand handlers
# ---------------------------------------------------------------------------

def _write_round_combos(slurm_dir: Path, round_num: int, combos) -> Path:
    """
    Write a round's combos to slurm_dir/combos_round_<N>.tsv, the file its array tasks
    read, so a later round never rewrites a file that pending tasks still read. combos.tsv
    beside it is a copy of the latest round's, for people and run_loop to read.
    """
    combos_tsv = slurm_dir / f"combos_round_{round_num}.tsv"
    write_combos_tsv(combos_tsv, combos)
    write_combos_tsv(slurm_dir / "combos.tsv", combos)
    return combos_tsv


def _validated(args, command: str) -> None:
    """validate_inputs, reporting a bad input in one line."""
    try:
        validate_inputs(args)
    except (FileNotFoundError, ValueError) as e:
        raise SystemExit(f"printe-grid {command}: error: {e}") from None


def _write_launch_script(scheduler, *, slurm_dir, args, combos_tsv, n_tasks, runner_script,
                         show_hint=True):
    """
    Dispatch to the scheduler-specific launcher writer.

    Returns (submit_path, per_task_threads). per_task_threads is an int for
    local mode and None for slurm mode. Prints budget warnings inline; show_hint=False
    leaves out the command that submits the round (run_loop submits it itself).
    """
    if scheduler == "slurm":
        sbatch_path = slurm_dir / "submit_array.sbatch"
        write_slurm_array_script(sbatch_path, args, combos_tsv,
                                 n_tasks=n_tasks, runner_script=runner_script,
                                 show_hint=show_hint)
        return sbatch_path, None

    if scheduler == "local":
        total = int(args.threads)
        per = max(1, total // n_tasks)
        if total < n_tasks:
            print(f"NOTE: {n_tasks} runs on --threads {total}: they run {total} at a time, "
                  "1 thread each; the others start as those finish.")
        elif total % n_tasks != 0:
            idle = total - per * n_tasks
            print(f"NOTE: {per} thread(s) * {n_tasks} tasks = {per * n_tasks}; "
                  f"{idle} thread(s) unused.")
        sh_path = slurm_dir / "submit_array.sh"
        write_local_array_script(sh_path, args, combos_tsv, n_tasks=n_tasks,
                                 runner_script=runner_script,
                                 threads_per_sample=per)
        return sh_path, per

    raise SystemExit(f"Unknown --scheduler value: {scheduler!r}")


def _local_share(per: int, threads, n_tasks: int) -> str:
    """The local launcher's split of --threads: threads per run and runs at a time."""
    at_once = min(n_tasks, max(1, int(threads) // per))
    return (f"Each task: {per} thread(s), {at_once} task(s) at a time  "
            f"({threads} threads / {n_tasks} tasks)")


def _chunk_submitter(scheduler, submit_path) -> Path | None:
    """The round's submit_chunks.sh, when its SLURM array goes in chunks."""
    chunks = Path(submit_path).parent / "submit_chunks.sh"
    return chunks if scheduler == "slurm" and chunks.exists() else None


def _submit_hint(scheduler, submit_path) -> str:
    """The command that submits or runs the round just written."""
    chunks = _chunk_submitter(scheduler, submit_path)
    if chunks:
        return f"nohup bash {chunks} > {chunks.parent / 'submit_chunks.log'} 2>&1 &"
    if scheduler == "slurm":
        return f"sbatch {submit_path}"
    # Inside the container image, the launcher's tasks need the image's Python too: run
    # it through Apptainer, which names the image it is running in.
    image = os.environ.get("APPTAINER_CONTAINER") or os.environ.get("SINGULARITY_CONTAINER")
    if image:
        return f"nohup apptainer exec {image} bash {submit_path} > submit.log 2>&1 &"
    return f"nohup bash {submit_path} > submit.log 2>&1 &"


def _auto_submit(scheduler, submit_path):
    """Auto-launch the just-written script. Called when --slurm-submit is set."""
    chunks = _chunk_submitter(scheduler, submit_path)
    if chunks:
        # every chunk, each submitted once the one before has left the queue when
        # MaxSubmitJobs binds: that can take hours, so it runs in the background
        chunk_log = chunks.parent / "submit_chunks.log"
        with open(chunk_log, "ab") as logf:
            proc = subprocess.Popen(["nohup", "bash", str(chunks)], stdin=subprocess.DEVNULL,
                                    stdout=logf, stderr=subprocess.STDOUT,
                                    start_new_session=True)
        print(f"[SUBMIT] The array goes in chunks: running {chunks} in the background, "
              f"PID {proc.pid} (log: {chunk_log}; stop it with: kill {proc.pid})")
    elif scheduler == "slurm":
        print("[SUBMIT] Running sbatch...")
        res = subprocess.run(["sbatch", str(submit_path)],
                             check=False, capture_output=True, text=True)
        print(res.stdout.strip())
        if res.returncode != 0:
            print(res.stderr.strip())
            raise SystemExit(res.returncode)
    else:
        print("[SUBMIT] Launching local job in background via nohup...")
        with open("submit.log", "ab") as logf:
            subprocess.Popen(
                ["nohup", "bash", str(submit_path)],
                stdout=logf, stderr=subprocess.STDOUT,
                start_new_session=True,
            )
        print("[SUBMIT] Detached. Tail submit.log and slurm_logs/task_*.{out,err} for progress.")


def cmd_init(args):
    """Round 0: LHS exploration."""
    if Path("search_state.json").exists():
        raise SystemExit("printe-grid init: error: search_state.json already exists here; run "
                         "init in a new folder or remove that file to start a new search")
    _validated(args, "init")
    seed = args.seed if args.seed is not None else secrets.randbelow(2**31 - 1) + 1

    # scipy, which draws the sample, can take a minute to load on a busy login node
    print(f"Drawing {args.samples} settings over the ranges (Latin hypercube)...", flush=True)
    combos = lhs_sample(
        n=args.samples,
        ins_start=args.ins_start, ins_end=args.ins_end,
        del_start=args.del_start, del_end=args.del_end,
        sr_start=args.sr_start, sr_end=args.sr_end, sr_step=args.sr_step,
        k_start=args.k_start, k_end=args.k_end, k_step=args.k_step,
        seed=seed,
    )

    # Filter existing directories
    original = len(combos)
    combos = [(ir, dr, sr, k) for ir, dr, sr, k in combos
              if not Path(dir_name_from_combo(ir, dr, sr, k)).exists()]
    skipped = original - len(combos)

    print(f"LHS generated {original} samples, {skipped} already exist, {len(combos)} new.")

    if not combos:
        print("No new combinations to run.")
        return

    slurm_dir = Path(args.slurm_dir)
    Path(args.slurm_outdir).mkdir(parents=True, exist_ok=True)
    combos_tsv = _write_round_combos(slurm_dir, 0, combos)

    submit_path, per_threads = _write_launch_script(
        scheduler=args.scheduler, slurm_dir=slurm_dir, args=args,
        combos_tsv=combos_tsv, n_tasks=len(combos),
        runner_script=Path(__file__).resolve(),
    )

    # Persist state
    printe_args = {k: getattr(args, k) for k in
        ["printe_script", "ge", "st", "mut", "mxgs", "mngs",
         "stop_margin", "tstv", "threads", "bed", "fasta", "te_lib", "clean_lib", "ratios"]}
    slurm_args_dict = {k: getattr(args, k) for k in
        ["slurm_dir", "slurm_job_name", "slurm_partition", "slurm_account",
         "slurm_qos", "slurm_cpus", "slurm_mem", "slurm_time", "slurm_outdir",
         "slurm_pack", "slurm_combos_per_node", "slurm_max_concurrent",
         "slurm_use_logical_cpus", "slurm_no_probe", "slurm_probe_timeout"]}
    slurm_args_dict["scheduler"] = args.scheduler
    param_ranges = {
        "ins_start": args.ins_start, "ins_end": args.ins_end,
        "del_start": args.del_start, "del_end": args.del_end,
        "sr_start": args.sr_start, "sr_end": args.sr_end, "sr_step": args.sr_step,
        "k_start": args.k_start, "k_end": args.k_end, "k_step": args.k_step,
    }

    state_path = Path("search_state.json")
    create_search_state(state_path, ge=args.ge, mngs=args.mngs, mxgs=args.mxgs,
                        alpha=args.alpha, printe_args=printe_args,
                        slurm_args=slurm_args_dict, param_ranges=param_ranges,
                        stop_margin=args.stop_margin, seed=seed)
    update_search_state(state_path, round_num=0, samples=len(combos),
                        round_type="exploration", explore_frac=None,
                        alpha_decay=1.0,  # no decay on init
                        seed=seed, combos=str(combos_tsv))

    print(f"Seed:          {seed}")
    print(f"Wrote combos:  {combos_tsv} (and {slurm_dir / 'combos.tsv'})")
    if args.scheduler == "slurm":
        print(f"Wrote sbatch:  {submit_path}")
    else:
        print(f"Wrote launcher: {submit_path}")
        print(f"  {_local_share(per_threads, args.threads, len(combos))}")
    print(f"Wrote state:   {state_path}")
    print(f"Array size:    {len(combos)} tasks")
    if len(combos) < MIN_TRAINING_ROWS:
        print(f"Note: printe-grid next (and run_loop) learns from at least {MIN_TRAINING_ROWS} "
              f"harvested runs, and this round has {len(combos)}. That is enough to run and "
              f"harvest these settings; to let the search choose more, start it with "
              f"--samples {MIN_TRAINING_ROWS} or more.")
    if args.scheduler == "slurm":
        print(f"\nTo submit:  {_submit_hint(args.scheduler, submit_path)}")
    else:
        print(f"\nTo run:  {_submit_hint(args.scheduler, submit_path)}")

    if args.slurm_submit:
        _auto_submit(args.scheduler, submit_path)


def cmd_harvest(args):
    """Parse simulation results into training data. The search's folder (--run-dir) holds
    its runs, its search_state.json and the training_data.tsv written here."""
    run_dir = Path(args.run_dir)
    if not run_dir.is_dir():
        raise SystemExit(f"printe-grid harvest: error: --run-dir {args.run_dir} is not a folder")
    state_path = run_dir / "search_state.json"

    ge = args.ge
    mngs = args.mngs
    mxgs = args.mxgs
    current_round = 0
    state = None

    if state_path.exists():
        state = load_search_state(state_path)
        if ge is None:
            ge = state["ge"]
        if mngs is None:
            mngs = state["mngs"]
        if mxgs is None:
            mxgs = state["mxgs"]
        current_round = state["round"] - 1

    if ge is None or mngs is None or mxgs is None:
        raise SystemExit(
            f"printe-grid harvest: error: there is no search_state.json in "
            f"{run_dir.resolve()}. Run harvest in the folder where you ran printe-grid init, "
            "or pass --run-dir <that folder> (to sort runs made without init, give --ge, "
            "--mngs and --mxgs instead).")

    print(f"Harvesting from {run_dir}")
    print(f"  Terminal gen: gen{ge}_final.fasta")
    print(f"  Target range: [{mngs:,} .. {mxgs:,}]")

    tsv_path = run_dir / "training_data.tsv"
    known_sizes, known_at = finished_sizes(tsv_path)
    if state is not None and ge != state["ge"]:
        known_sizes, known_at = {}, 0.0  # the table's sizes belong to the search's own --ge
    rows = harvest_results(run_dir, ge, mngs, mxgs, current_round, known_sizes, known_at)

    completed = sum(1 for r in rows if r["source"] == "completed")
    projected = sum(1 for r in rows if r["source"] == "projected")
    too_large = sum(1 for r in rows if r["direction"] == "too_large")
    too_small = sum(1 for r in rows if r["direction"] == "too_small")
    hits = sum(1 for r in rows if r["direction"] == "hit")

    write_training_data(tsv_path, rows, append=tsv_path.exists())
    all_rows = read_training_data(tsv_path)

    print(f"\nHarvested: {completed} completed, {projected} projected")
    print(f"  Direction: {too_large} too_large, {too_small} too_small, {hits} hit")
    print(f"  Total training data: {len(all_rows)} rows")
    print(f"  Written to: {tsv_path}")

    # Runs still going ("continuing") say nothing yet about where the viable region lies
    outcomes = [r["direction"] for r in all_rows
                if r["direction"] in ("too_large", "too_small", "hit")]
    if outcomes and len(set(outcomes)) == 1 and outcomes[0] != "hit":
        print(f"\nWARNING: All {len(outcomes)} runs with an outcome are {outcomes[0]}. The "
              f"viable region may be outside your parameter bounds. Consider shifting "
              f"--ins-start/--ins-end or --del-start/--del-end.")


def _launch_namespace(state: dict) -> argparse.Namespace:
    """Namespace the launcher writers read, rebuilt from search_state.json."""
    ns = {**state.get("printe_args", {}), **state.get("slurm_args", {})}
    ns["stop_margin"] = state.get("stop_margin", 0.0)  # old states: no margin
    return argparse.Namespace(**ns)


# Threads of next's random forest when the runs go to SLURM: next then runs where sbatch
# works, often a shared login node, so it does not take the runs' whole --threads there.
LOGIN_NODE_THREADS = 4


def forest_threads(state: dict, scheduler: str) -> int:
    """Threads next fits its random forest on: the search's --threads (its thread budget,
    as for the runs), at most LOGIN_NODE_THREADS when the runs go to SLURM."""
    threads = max(1, int(state.get("printe_args", {}).get("threads") or 1))
    return min(threads, LOGIN_NODE_THREADS) if scheduler == "slurm" else threads


def _run_counts(run_dir: Path) -> tuple[int, int]:
    """(finished, unfinished) run folders in run_dir, by the run-status rule."""
    finished = unfinished = 0
    for entry in run_dir.iterdir():
        if entry.is_dir() and parse_dir_name(entry.name) is not None:
            if run_status(entry / "pipeline.log") == "running_or_failed":
                unfinished += 1
            else:
                finished += 1
    return finished, unfinished


def _tasks_running(state: dict, scheduler: str) -> int | None:
    """How many of the search's tasks are running now (SLURM tasks still queued count too),
    or None when that cannot be told here."""
    from . import run_loop
    sa = state.get("slurm_args", {})
    if scheduler == "slurm":
        if shutil.which("squeue") is None:
            return None
        n = run_loop.squeue_active(sa.get("slurm_job_name") or "printe_grid")
        return None if n < 0 else n
    return run_loop.count_live_workers(Path(sa.get("slurm_dir") or "slurm_grid") / "combos.tsv")


def _too_few_runs(state: dict, n_rows: int, scheduler: str) -> str:
    """next's message when training_data.tsv holds fewer runs than the model needs: how many
    runs the search launched, how many finished and failed, where to look, and what to do."""
    launched = int(state.get("total_sims_launched") or 0)
    finished, unfinished = _run_counts(Path("."))
    not_started = max(0, launched - finished - unfinished)
    logs = state.get("slurm_args", {}).get("slurm_outdir") or "slurm_logs"
    lines = [f"printe-grid next: error: training_data.tsv holds {n_rows} harvested runs; "
             f"the surrogate model needs at least {MIN_TRAINING_ROWS}."]
    counts = f"  This search launched {launched} runs: {finished} finished"
    running = _tasks_running(state, scheduler) if unfinished or not_started else 0
    if not (unfinished or not_started):
        lines.append(counts + ".")
    elif running == 0:  # nothing of this search runs: the rest failed
        lines.append(counts + f", {unfinished} failed before finishing"
                     + (f", {not_started} never started" if not_started else "") + ".")
    elif running:
        lines.append(counts + f", {unfinished + not_started} have not finished "
                     f"({running} task(s) still running or queued).")
    else:
        lines.append(counts + f", {unfinished + not_started} have not finished (still running, "
                     "or failed).")
    if (unfinished or not_started) and not running:
        lines.append("  For why a run failed, see its pipeline.log and pipeline.error, and the "
                     f"task logs in {logs}/.")
    if running != 0:  # running, or cannot tell
        lines.append("  Run printe-grid harvest again once more runs have finished.")
    elif finished > n_rows:
        lines.append("  Run printe-grid harvest again: it sorts the finished runs, and names any "
                     "it skips and why.")
    stuck = f"this search cannot reach {MIN_TRAINING_ROWS} runs"
    if launched < MIN_TRAINING_ROWS or (running == 0 and max(finished, n_rows) < MIN_TRAINING_ROWS):
        lines.append(f"  As it launched {launched}, {stuck}" if launched < MIN_TRAINING_ROWS
                     else f"  As nothing more is running, {stuck}")
        lines[-1] += (f": start a new search in a new folder with printe-grid init --samples "
                      f"{MIN_TRAINING_ROWS} or more.")
    elif running is None:
        lines.append(f"  If no more runs will finish, {stuck}: start a new search in a new folder "
                     f"with printe-grid init --samples {MIN_TRAINING_ROWS} or more.")
    return "\n".join(lines)


def cmd_next(args):
    """Train surrogate model and select guided candidates."""
    state_path = Path("search_state.json")
    tsv_path = Path("training_data.tsv")

    if not state_path.exists():
        raise SystemExit(f"printe-grid next: error: there is no search_state.json in "
                         f"{Path.cwd()}. Run next in the folder where you ran printe-grid init.")
    if not tsv_path.exists():
        raise SystemExit("printe-grid next: error: there is no training_data.tsv here yet. "
                         "Run printe-grid harvest first.")

    state = load_search_state(state_path)
    rows = read_training_data(tsv_path)
    sa = state.get("slurm_args", {})
    scheduler = sa.get("scheduler", "slurm")  # state files predating --scheduler default to slurm
    if len(rows) < MIN_TRAINING_ROWS:
        raise SystemExit(_too_few_runs(state, len(rows), scheduler))
    if scheduler == "slurm":
        try:
            slurm_time_minutes(sa.get("slurm_time") or "24:00:00")
        except ValueError as e:
            raise SystemExit(f"printe-grid next: error: {state_path}: {e}") from None

    alpha = args.alpha if args.alpha is not None else state["alpha"]
    target_midpoint = state["target_midpoint"]

    print(f"Training surrogate on {len(rows)} observations...", flush=True)
    model, oob_r2 = train_surrogate(rows, n_jobs=forest_threads(state, scheduler))
    importances = model.feature_importances_

    if oob_r2 < 0.3:
        print(f"\nWARNING: Model OOB R2 = {oob_r2:.3f} (low). Consider increasing --explore-frac.")

    existing_keys = {(r["ins"], r["del"], r["sr"], r["k"]) for r in rows}
    round_num = state["round"]
    seed = args.seed if args.seed is not None else (state.get("seed") or 0)

    selected = select_candidates(
        model=model, target_midpoint=target_midpoint, alpha=alpha,
        n_select=args.samples, explore_frac=args.explore_frac,
        candidate_pool_size=args.candidate_pool,
        existing_keys=existing_keys,
        ins_start=state.get("ins_start", 1e-17), ins_end=state.get("ins_end", 1e-10),
        del_start=state.get("del_start", 1e-17), del_end=state.get("del_end", 1e-10),
        sr_start=state.get("sr_start", 5), sr_end=state.get("sr_end", 95),
        sr_step=state.get("sr_step", 5),
        k_start=state.get("k_start", 0), k_end=state.get("k_end", 10),
        k_step=state.get("k_step", 1),
        seed=round_seed(seed, round_num),
    )

    if not selected:
        print("No novel candidates remaining.")
        return

    n_guided = args.samples - max(1, int(args.samples * args.explore_frac))
    n_explore = len(selected) - n_guided
    completed = sum(1 for r in rows if r["source"] == "completed")
    projected = sum(1 for r in rows if r["source"] == "projected")

    print(f"\nRound {state['round']} summary:")
    print(f"  Training data: {len(rows)} sims ({completed} completed, {projected} projected)")
    print(f"  Model R2 (OOB): {oob_r2:.3f}")
    print(f"  Top features: log10(ins) {importances[0]:.2f}, log10(del) {importances[1]:.2f}, "
          f"sr {importances[2]:.2f}, k {importances[3]:.2f}")
    print(f"  Alpha: {alpha:.3f}")
    print(f"  Candidates selected: {n_guided} guided + {n_explore} random = {len(selected)}")

    pa = state.get("printe_args", {})

    slurm_dir = Path(sa.get("slurm_dir", "slurm_grid"))
    Path(sa.get("slurm_outdir", "slurm_logs")).mkdir(parents=True, exist_ok=True)
    combos_tsv = _write_round_combos(slurm_dir, round_num, selected)

    slurm_ns = _launch_namespace(state)
    submit_path, per_threads = _write_launch_script(
        scheduler=scheduler, slurm_dir=slurm_dir, args=slurm_ns,
        combos_tsv=combos_tsv, n_tasks=len(selected),
        runner_script=Path(__file__).resolve(), show_hint=not args.no_launch_hint,
    )

    # Save model
    model_path = Path(f"model_round_{round_num}.pkl")
    with model_path.open("wb") as f:
        pickle.dump(model, f)

    update_search_state(state_path, round_num=round_num, samples=len(selected),
                        round_type="guided", explore_frac=args.explore_frac,
                        alpha_decay=args.alpha_decay, seed=seed, combos=str(combos_tsv))

    print(f"\n  Wrote combos: {combos_tsv} (and {slurm_dir / 'combos.tsv'})")
    if scheduler == "slurm":
        print(f"  Wrote sbatch: {submit_path}")
    else:
        print(f"  Wrote launcher: {submit_path}")
        print(f"  {_local_share(per_threads, pa.get('threads'), len(selected))}")
    print(f"  Saved model:  {model_path}")
    if args.no_launch_hint:  # run_loop launches the round itself
        return
    if scheduler == "slurm":
        print(f"\n  To submit:  {_submit_hint(scheduler, submit_path)}")
    else:
        print(f"\n  To run:  {_submit_hint(scheduler, submit_path)}")


# ---------------------------------------------------------------------------
# CLI: run-one mode (for SLURM array tasks) and main entry point
# ---------------------------------------------------------------------------

def run_one_combo(args):
    """Internal: run a single combo from a SLURM array task."""
    _validated(args, "--run-one")
    combo = read_combo_from_tsv(Path(args.combo_file), args.combo_index)
    ir, dr, sr, lb = combo
    dname = dir_name_from_combo(ir, dr, sr, lb)
    workdir = Path(dname)

    if workdir.exists():
        print(f"[SKIP] {dname} already exists; presumed complete.")
        raise SystemExit(0)

    workdir.mkdir(exist_ok=True)
    base_cwd = Path.cwd().resolve()
    cmd = build_printe_cmd(combo, args, workdir, base_cwd)

    print(f"[RUN-ONE] combo_index={args.combo_index} -> {dname}")
    print("  " + " ".join(cmd))

    completed = subprocess.run(cmd, cwd=str(workdir))
    raise SystemExit(completed.returncode)


def main():
    """Entry point: dispatch to subcommand or --run-one mode."""
    if "--run-one" in sys.argv:
        args = parse_run_one_args()
        run_one_combo(args)
        return

    args = parse_args()

    if args.command == "init":
        cmd_init(args)
    elif args.command == "harvest":
        cmd_harvest(args)
    elif args.command == "next":
        cmd_next(args)
    elif args.command == "map":
        direction_map.run(args)  # matplotlib loads only here
    else:
        raise SystemExit("Usage: printe-grid {init|harvest|next|map}. Use --help for details.")


if __name__ == "__main__":
    main()
