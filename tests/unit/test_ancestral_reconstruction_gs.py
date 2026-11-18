"""R/ancestral_reconstruction_gs.R: --highlight is checked before anything is written, and the
color bar under a tree less than 1 tall keeps a length (one significant digit)."""
import re
import shutil
import subprocess
import zlib
from pathlib import Path

import pytest

SCRIPT = Path(__file__).resolve().parents[2] / "R" / "ancestral_reconstruction_gs.R"

pytestmark = [pytest.mark.needs_r,
              pytest.mark.skipif(shutil.which("Rscript") is None or shutil.which("samtools") is None,
                                 reason="needs Rscript and samtools on PATH")]


def _run(tmp_path, newick, *args):
    """The script on a tree whose tips' genomes are 10, 20, 30 ... Mb (their .fai indexes)."""
    (tmp_path / "tree.nwk").write_text(newick + "\n")
    for i, tip in enumerate(re.findall(r"[(,](\w+):", newick), 1):
        (tmp_path / f"{tip}.fa").write_text(">c\nACGT\n")
        (tmp_path / f"{tip}.fa.fai").write_text(f"c\t{i * 10_000_000}\t3\t4\t5\n")
    return subprocess.run(["Rscript", str(SCRIPT), "--newick", "tree.nwk", "--suffix", ".fa",
                           "--out", "gs", *args], cwd=tmp_path, capture_output=True, text=True)


def _pdf_text(path):
    """The text an R pdf() drew: its content streams inflated, kerning gaps dropped."""
    text = ""
    for stream in re.findall(rb"stream\r?\n(.*?)endstream", path.read_bytes(), re.S):
        try:
            text += zlib.decompress(stream).decode("latin-1")
        except zlib.error:
            continue
    return re.sub(r"\)\s*-?[\d.]+\s*\(", "", text)


@pytest.mark.parametrize("bad,why", [("A,Nope", "not in the tree: Nope"),
                                     ("A,A", "two different tips"),
                                     ("A", "two comma-separated tip labels")])
def test_highlight_is_checked_before_anything_is_written(tmp_path, bad, why):
    r = _run(tmp_path, "(A:2,(B:1,C:1):1):0;", "--highlight", bad)
    assert r.returncode != 0 and why in r.stderr, r.stderr
    assert not list(tmp_path.glob("gs.*")), "a table or PDF was written before the check"


def test_bar_of_a_young_tree(tmp_path):
    r = _run(tmp_path, "(A:0.34,(B:0.2,C:0.2):0.14):0;", "--highlight", "A,B")
    assert r.returncode == 0, r.stderr
    assert "(Bar length = 0.3 million years)" in _pdf_text(tmp_path / "gs.contMap.pdf")
