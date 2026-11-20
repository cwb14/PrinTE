"""scan_results judges a finished run by its genome size in bp, not by file bytes."""

import subprocess
import sys


def _fasta(path, n, width=60):
    seq = "A" * n
    path.write_text(">chr1\n" + "".join(seq[i:i + width] + "\n" for i in range(0, n, width)))


def test_ballpark_uses_bp(tmp_path):
    for ins, n in (("1e-11", 6000), ("2e-11", 9000)):
        d = tmp_path / f"insertion_rates_{ins}_deletion_rates_1e-12_solo_ratio_50_length_bias_1"
        d.mkdir()
        _fasta(d / "gen100_final.fasta", n)
        (d / "pipeline.log").write_text("Pipeline started at Tue\nPipeline completed at Tue\n")
    # 6000 bp sits 1.7% below its file size, so only a bp count lands it within 1% of 6000
    assert (tmp_path / next(tmp_path.glob("insertion_rates_1e-11*")) / "gen100_final.fasta"
            ).stat().st_size > 6000 * 1.01
    out = subprocess.run([sys.executable, "-m", "printe.grid.scan_results", "--target-size", "6000",
                          "--ball-pct", "1", "--dir", str(tmp_path)],
                         capture_output=True, text=True, check=True).stdout
    ballpark = out.split("BALLPARK", 1)[1]
    assert "count = 1" in ballpark and "min = 1e-11  max = 1e-11" in ballpark, out
