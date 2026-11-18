"""The napkin check compares predicted and actual genome size in bp."""

import gzip
from pathlib import Path

from printe.estimate_genome_size import (
    BYTES_PER_BP,
    genome_size_bp,
    read_actual_trajectory,
    run_check,
)

PRINTE_SH = Path(__file__).resolve().parents[2] / "PrinTE.sh"
EST_COLS = ["ins", "del", "sr", "k", "step", "iter", "pred_size_bp", "pred_size_bytes"]


def _estimate(path, bp_by_iter):
    lines = ["\t".join(EST_COLS)]
    for it, bp in bp_by_iter.items():
        lines.append("\t".join(["1e-9", "1e-9", "50", "1", "10", str(it), str(bp),
                                str(round(bp * BYTES_PER_BP))]))
    path.write_text("\n".join(lines) + "\n")


def test_check_pct_err_zero_when_bp_agree(tmp_path):
    est, traj = tmp_path / "e.tsv", tmp_path / "t.tsv"
    _estimate(est, {1: 1000, 2: 2000})
    traj.write_text("iteration\tgenome_size_bp\n1\t1000\n2\t2000\n")
    rows = run_check(est, traj, tmp_path / "c.tsv")
    assert [r["pct_err"] for r in rows] == ["0.00", "0.00"]
    header = (tmp_path / "c.tsv").read_text().splitlines()[0].split("\t")
    assert "pred_size_bp" in header and "actual_size_bp" in header
    assert not any("bytes" in c for c in header)


def test_legacy_bytes_trajectory_is_converted_to_bp(tmp_path):
    traj = tmp_path / "t.tsv"
    traj.write_text("iteration\tgenome_size_bytes\n1\t1220\n")
    assert read_actual_trajectory(traj) == {1: 1200}


def test_start_size_is_bases_not_bytes(tmp_path):
    fa = tmp_path / "g.fa.gz"
    with gzip.open(fa, "wt") as f:
        f.write(">c\n" + "A" * 60 + "\n" + "A" * 40 + "\n")
    assert genome_size_bp(fa) == 100


def test_trajectory_header_says_bp():
    assert r"iteration\tgenome_size_bp" in PRINTE_SH.read_text()
