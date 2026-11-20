"""The R scripts in R/ parse, print their usage, and the ones that take a tree run on a tiny one."""
import os
import shutil
import subprocess
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[2]
R_DIR = ROOT / "R"
SCRIPTS = sorted(R_DIR.glob("*.R"))
# plot_divergence.R takes positional files only and has no --help; with no arguments it
# prints its usage line and stops.
HAS_HELP = [p for p in SCRIPTS if p.name != "plot_divergence.R"]

pytestmark = [pytest.mark.needs_r,
              pytest.mark.skipif(shutil.which("Rscript") is None, reason="needs Rscript on PATH")]


def _rscript(*args, cwd=None):
    env = {**os.environ, "PYTHONPATH": str(ROOT / "src")}
    return subprocess.run(["Rscript", *map(str, args)], cwd=cwd, env=env,
                          capture_output=True, text=True)


@pytest.mark.parametrize("script", SCRIPTS, ids=lambda p: p.name)
def test_script_parses(script):
    r = _rscript("-e", f'invisible(parse("{script}"))')
    assert r.returncode == 0, r.stderr


@pytest.mark.parametrize("script", HAS_HELP, ids=lambda p: p.name)
def test_help_prints_usage(script):
    r = _rscript(script, "--help")
    assert r.returncode == 0, r.stderr
    assert "Usage" in r.stdout, r.stdout


def test_plot_divergence_without_arguments_prints_usage():
    r = _rscript(R_DIR / "plot_divergence.R")
    assert r.returncode != 0 and "Usage: Rscript plot_divergence.R" in r.stderr


def test_ltr_phylo_draws_a_tree(tmp_path):
    (tmp_path / "t.nwk").write_text("((uniq1#a:1,uniq2#a:1):1,(shared1#b:1,other:1):1);\n")
    r = _rscript(R_DIR / "LTR_phylo.R", "t.nwk", "t.pdf", cwd=tmp_path)
    assert r.returncode == 0, r.stderr
    assert (tmp_path / "t.pdf").read_bytes()[:4] == b"%PDF"
    assert sorted(p.name for p in tmp_path.iterdir()) == ["t.nwk", "t.pdf"]
