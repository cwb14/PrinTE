"""printe-grid map: every harvested run drawn at its insertion and deletion rate, by direction,
from the training_data.tsv that harvest writes; a table without its columns is refused in one
line."""

import subprocess
import sys

from printe.grid import direction_map

HEADER = "round\tins\tdel\tsr\tk\tgenome_size\tsource\tdirection\tr2\tpi_lo\tpi_hi\tweight\r\n"
ROWS = [("1e-12", "1e-11", "completed", "hit"), ("3e-12", "2e-13", "completed", "too_large"),
        ("5e-11", "4e-13", "projected", "too_large"), ("2e-13", "8e-11", "projected", "too_small"),
        ("4e-12", "6e-12", "projected", "continuing")]


def _training(path, rows=ROWS):
    path.write_text(HEADER + "".join(f"0\t{i}\t{d}\t5\t0\t1000\t{src}\t{way}\t\t\t\t1.0\r\n"
                                     for i, d, src, way in rows))   # CRLF, as harvest writes
    return path


def _map(cwd, *args):
    return subprocess.run([sys.executable, "-m", "printe.grid.guided_search", "map", *args],
                          cwd=cwd, capture_output=True, text=True)


def test_map_draws_each_run_by_its_direction(tmp_path):
    _training(tmp_path / "training_data.tsv")
    r = _map(tmp_path)
    assert r.returncode == 0, r.stderr
    assert r.stdout.strip() == ("Wrote direction_map.pdf: 5 runs, 2 too_large, 1 hit, "
                                "1 too_small, 1 continuing")
    assert (tmp_path / "direction_map.pdf").read_bytes().startswith(b"%PDF")


def test_map_counts_directions_and_skips_rows_without_rates(tmp_path):
    rows = [*ROWS, ("0", "1e-11", "completed", "hit"), ("x", "1e-11", "completed", "hit")]
    runs = direction_map.read_runs(_training(tmp_path / "t.tsv", rows))
    assert len(runs) == 5
    counts = direction_map.draw(runs, tmp_path / "m.svg")
    assert counts == {"too_large": 2, "hit": 1, "too_small": 1, "continuing": 1}
    svg = (tmp_path / "m.svg").read_text()
    assert "Insertion rate (per bp per generation)" in svg and "not finished" in svg


def test_map_refuses_a_table_without_harvests_columns(tmp_path):
    (tmp_path / "cm.tsv").write_text("insertion_rate\tdeletion_rate\tComposite\n1e-12\t1e-11\t0.3\n")
    r = _map(tmp_path, "--input", "cm.tsv")
    assert r.returncode == 1 and "Traceback" not in r.stderr
    assert r.stderr.strip() == (
        "printe-grid map: error: cm.tsv has no ins, del, direction column(s); printe-grid map "
        "needs ins, del, direction, as printe-grid harvest writes them to training_data.tsv in "
        "the search folder")
    r = _map(tmp_path)
    assert r.returncode == 1 and r.stderr.strip() == (
        "printe-grid map: error: there is no training_data.tsv here; run printe-grid harvest "
        "in the search folder first, or pass --input")
