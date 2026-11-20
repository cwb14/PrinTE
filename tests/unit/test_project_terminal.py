"""project_terminal signals a size breach to PrinTE.sh through its exit code:
10 = confidently above --mxgs, 11 = confidently below --mngs, 0 = keep going."""

import re
import subprocess
import sys

import pytest


def run(*args):
    return subprocess.run(
        [sys.executable, "-m", "printe.project_terminal", *(str(a) for a in args)],
        capture_output=True, text=True,
    )


BOUNDS = ("--clamp-lo", 1, "--clamp-hi", 10_000_000_000)


def test_exit_10_when_growing_past_the_maximum():
    p = run("--iters", "0,1,2,3", "--sizes", "100,140,190,260", "--target", 10,
            "--mxgs", 250, *BOUNDS)
    assert p.returncode == 10, p.stdout + p.stderr


def test_exit_11_when_shrinking_past_the_minimum():
    p = run("--iters", "0,1,2,3", "--sizes", "260,190,140,100", "--target", 10,
            "--mngs", 110, *BOUNDS)
    assert p.returncode == 11, p.stdout + p.stderr


def test_exit_0_while_inside_the_band():
    p = run("--iters", "0,1,2,3", "--sizes", "200,201,199,200", "--target", 10,
            "--mxgs", 400, "--mngs", 100, *BOUNDS)
    assert p.returncode == 0, p.stdout + p.stderr


def test_exit_0_when_there_is_too_little_data_to_fit():
    p = run("--iters", "0", "--sizes", "100", "--target", 10, "--mxgs", 50, *BOUNDS)
    assert p.returncode == 0


def test_no_breach_when_the_last_step_moved_back_toward_the_band():
    # over the max, but shrinking again - not a confident breach
    p = run("--iters", "0,1,2,3", "--sizes", "100,400,380,300", "--target", 10,
            "--mxgs", 250, *BOUNDS)
    assert p.returncode == 0, p.stdout + p.stderr


def test_breach_lines_give_sizes_in_bp_and_still_match_the_harvest():
    from printe.grid.guided_search import _TERM_TOO_LARGE_RE, _TERM_TOO_SMALL_RE
    up = run("--iters", "0,1,2,3", "--sizes", "100,140,190,260", "--target", 10,
             "--mxgs", 250, *BOUNDS).stdout
    down = run("--iters", "0,1,2,3", "--sizes", "260,190,140,100", "--target", 10,
               "--mngs", 110, *BOUNDS).stdout
    for out, term in ((up, _TERM_TOO_LARGE_RE), (down, _TERM_TOO_SMALL_RE)):
        assert "bytes" not in out and " bp)" in out, out
        assert term.search(out), out


# The lines the grid harvest parses: the projection, the bound line that gives the
# direction (no calibrated interval is computed for a hard breach), and the stop line.
BREACH_UP = [
    "Projection (iter 3, n=4, 40% observed, R²=0.9996): point=2403, empirical 95% PI=[2403..2403]",
    "Empirical PI lower bound not computed (hard breach); the observed size exceeds maximum (250 bp).",
    "Confidently above target (hard breach). Stopping at iteration 3.",
]
BREACH_DOWN = [
    "Projection (iter 3, n=4, 40% observed, R²=0.9996): point=10, empirical 95% PI=[10..10]",
    "Empirical PI upper bound not computed (hard breach); the observed size is below minimum (110 bp).",
    "Confidently below target (hard breach). Stopping at iteration 3.",
]


def test_breach_keeps_its_lines_and_adds_the_observed_size():
    up = run("--iters", "0,1,2,3", "--sizes", "100,140,190,260", "--target", 10,
             "--mxgs", 250, *BOUNDS).stdout.splitlines()
    down = run("--iters", "0,1,2,3", "--sizes", "260,190,140,100", "--target", 10,
               "--mngs", 110, *BOUNDS).stdout.splitlines()
    assert up[:3] == BREACH_UP
    assert up[3:] == ["Observed genome size at iteration 3: 260 bp, up from 190 bp (maximum 250 bp)."]
    assert down[:3] == BREACH_DOWN
    assert down[3:] == [
        "Observed genome size at iteration 3: 100 bp, down from 140 bp (minimum 110 bp)."]


def test_harvest_reads_the_same_projection_and_direction(tmp_path):
    from printe.grid.guided_search import parse_last_projection
    log = tmp_path / "pipeline.log"
    log.write_text(run("--iters", "0,1,2,3", "--sizes", "100,140,190,260", "--target", 10,
                       "--mxgs", 250, *BOUNDS).stdout)
    parsed = parse_last_projection(log)
    expected = {"point": 2403, "r2": 0.9996, "pi_lo": 2403, "pi_hi": 2403, "direction": "too_large"}
    assert {key: parsed.get(key) for key in expected} == expected


@pytest.mark.parametrize("sizes, bound, code", [
    # past the maximum and still growing, while the fit over all four sizes falls (to 12 bp)
    ("1000,200,240,260", ("--mxgs", 250), 10),
    # below the minimum and still shrinking, while the fit rises (to 4,482 bp)
    ("20,200,160,100", ("--mngs", 110), 11),
], ids=["above", "below"])
def test_a_breach_never_claims_a_size_on_the_wrong_side_of_its_bound(sizes, bound, code):
    from printe.grid.guided_search import _TERM_TOO_LARGE_RE, _TERM_TOO_SMALL_RE
    p = run("--iters", "0,1,2,3", "--sizes", sizes, "--target", 10, *bound, *BOUNDS)
    assert p.returncode == code, p.stdout + p.stderr
    point = int(re.search(r"point=(\d+)", p.stdout).group(1))
    assert (point < bound[1]) if code == 10 else (point > bound[1]), p.stdout  # the old false case
    for a, b in re.findall(r"\((\d+) bp\) exceeds maximum \((\d+) bp\)", p.stdout):
        assert int(a) > int(b), p.stdout
    for a, b in re.findall(r"\((\d+) bp\) is below minimum \((\d+) bp\)", p.stdout):
        assert int(a) < int(b), p.stdout
    term = _TERM_TOO_LARGE_RE if code == 10 else _TERM_TOO_SMALL_RE
    assert term.search(p.stdout), p.stdout


@pytest.mark.parametrize("sizes, bound, code", [
    ("100,140,190,260", ("--mxgs", 250), 10),
    ("260,190,140,100", ("--mngs", 110), 11),
    ("1000,200,240,260", ("--mxgs", 250), 10),
    ("20,200,160,100", ("--mngs", 110), 11),
], ids=["above", "below", "above_fit_falls", "below_fit_rises"])
def test_a_hard_breach_prints_the_stop_line_and_exit_code_the_grid_reads(sizes, bound, code):
    # the grid harvest takes a hard-breach run's direction from this line and the exit code
    p = run("--iters", "0,1,2,3", "--sizes", sizes, "--target", 10, *bound, *BOUNDS)
    assert p.returncode == code, p.stdout + p.stderr
    side = "above" if code == 10 else "below"
    assert f"Confidently {side} target (hard breach). Stopping at iteration 3." in p.stdout.splitlines()
