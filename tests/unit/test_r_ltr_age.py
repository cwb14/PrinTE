"""R/ancestral_reconstruction_ltr_age.R: it refuses options it does not know, refuses an
--abrev file that maps two tips to one name, needs nothing beside it, and every R script's
usage names only files that exist."""
import os
import re
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[2]
SCRIPT = ROOT / "R" / "ancestral_reconstruction_ltr_age.R"
FLAGS = ["--newick", "--suffix", "--summary_path", "--abrev", "--bins", "--bin_max",
         "--python", "--tree_pdf", "--node_map", "--max_tips_sig", "--pdist_col"]

pytestmark = [pytest.mark.needs_r,
              pytest.mark.skipif(shutil.which("Rscript") is None, reason="needs Rscript on PATH")]


def _fixture(tmp_path):
    """Three tips A, B, C, each with a results table whose p_dist column holds a few ages."""
    (tmp_path / "tree.nwk").write_text("((A:1,B:1):1,C:2):0;\n")
    for tip, ages in (("A", (0.01, 0.02, 0.05)), ("B", (0.02, 0.03)), ("C", (0.04,))):
        rows = [f"c1:{i}-{i + 100}#LTR/Copia/Ale\t100\t{p}\tfam" for i, p in enumerate(ages)]
        (tmp_path / f"{tip}_t.tsv").write_text("#seq_id\tseq_len\tp_dist\tfamily\n" + "\n".join(rows) + "\n")
    return tmp_path


def _run(cwd, *args, script=SCRIPT):
    env = {**os.environ, "PYTHONPATH": str(ROOT / "src")}
    return subprocess.run(["Rscript", str(script), "--newick", "tree.nwk", "--suffix", "_t.tsv",
                           "--bins", "5", "--bin_max", "0.1", "--python", sys.executable, *args],
                          cwd=cwd, env=env, capture_output=True, text=True)


def test_valid_call_writes_its_tables(tmp_path):
    r = _run(_fixture(tmp_path), "--max_tips_sig", "2")
    assert r.returncode == 0, r.stderr
    for name in ("ancestral_summary_totals.tsv", "ancestral_summary_bins.tsv", "node_map.tsv",
                 "tree_with_node_ids.pdf"):
        assert (tmp_path / name).stat().st_size > 0, name


@pytest.mark.parametrize("extra", [["--bogus", "1"], ["--bins=10"], ["--max_tips_sig", "2", "--nodemap", "x"]])
def test_unknown_option_stops_and_lists_the_valid_ones(tmp_path, extra):
    r = _run(_fixture(tmp_path), *extra)
    assert r.returncode != 0
    assert "Unknown option" in r.stderr
    assert all(flag in r.stderr for flag in FLAGS), r.stderr
    assert not (tmp_path / "ancestral_summary_totals.tsv").exists()


@pytest.mark.parametrize("extra", [["--max_tips_sig", "--bogus"], ["--abrev", "--bogus", "x"],
                                   ["--max_tips_sig", "--bogus", "--abrev"]])
def test_unknown_option_in_a_value_position_is_named(tmp_path, extra):
    """An unknown option placed where a value belongs is refused as an unknown option, not
    taken as that value."""
    r = _run(_fixture(tmp_path), *extra)
    assert r.returncode != 0
    assert "Unknown option" in r.stderr and "--bogus" in r.stderr, r.stderr
    assert not (tmp_path / "ancestral_summary_totals.tsv").exists()


def test_abrev_mapping_two_tips_to_one_name_stops(tmp_path):
    d = _fixture(tmp_path)
    (d / "abrev.tsv").write_text("A\tSame\nB\tSame\nC\tGamma\n")
    r = _run(d, "--abrev", "abrev.tsv")
    assert r.returncode != 0
    assert "same full name" in r.stderr, r.stderr
    assert not (d / "ancestral_summary_totals.tsv").exists()


def test_abrev_with_distinct_names_runs(tmp_path):
    d = _fixture(tmp_path)
    (d / "abrev.tsv").write_text("A\tAlpha\nB\tBeta\nC\tGamma\n")
    r = _run(d, "--abrev", "abrev.tsv")
    assert r.returncode == 0, r.stderr
    assert "Alpha" in (d / "node_map.tsv").read_text()


def test_script_needs_nothing_beside_it(tmp_path):
    """A copy of the script alone in an empty folder gives the same tables as the one in R/."""
    d = _fixture(tmp_path)
    lone = tmp_path / "lone"
    lone.mkdir()
    shutil.copy(SCRIPT, lone / SCRIPT.name)
    tables = ("ancestral_summary_totals.tsv", "ancestral_summary_bins.tsv", "node_map.tsv")
    assert _run(d).returncode == 0
    expected = {n: (d / n).read_bytes() for n in tables}
    for n in tables:
        (d / n).unlink()
    r = _run(d, script=lone / SCRIPT.name)
    assert r.returncode == 0, r.stderr
    assert {n: (d / n).read_bytes() for n in tables} == expected


@pytest.mark.parametrize("script", sorted(p for p in (ROOT / "R").glob("*.R")
                                          if p.name != "plot_divergence.R"), ids=lambda p: p.name)
def test_usage_names_only_files_that_exist(script):
    """Every script or module file a usage text points to is in the repository."""
    r = subprocess.run(["Rscript", f"R/{script.name}", "--help"], capture_output=True, text=True,
                       cwd=ROOT, env={**os.environ, "PYTHONPATH": str(ROOT / "src")})
    assert r.returncode == 0, r.stderr
    repo_files = [p.relative_to(ROOT).as_posix() for sub in ("R", "src", "scripts")
                  for p in (ROOT / sub).rglob("*") if p.suffix in (".R", ".py", ".sh")]
    named = set(re.findall(r"[\w./-]+\.(?:R|py|sh)\b", r.stdout))
    assert named, "the usage text names no file, so the check is not testing anything"
    missing = [n for n in named if not any(f == n or f.endswith("/" + n) for f in repo_files)]
    assert not missing, f"{script.name} usage names {missing}"
