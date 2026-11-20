"""aggregate_napkin: one calibration table from every run's napkin file, never mixing tables
whose columns differ (older runs wrote sizes in bytes, newer ones in bp)."""

import subprocess
import sys

RUN = "insertion_rates_{}_deletion_rates_1e-9_solo_ratio_50_length_bias_1"
BYTES = ("ins\tdel\tsr\tk\tstep\titer\tpred_size_bytes\tactual_size_bytes\tpct_err\n"
         "1e-9\t1e-9\t50\t1\t10\t1\t1017\t1017\t0.00\n")
BP = ("ins\tdel\tsr\tk\tstep\titer\tpred_size_bp\tactual_size_bp\tpct_err\n"
      "{}\t1e-9\t50\t1\t10\t1\t1000\t1000\t0.00\n")


def _runs(root, tables):
    for ins, text in tables.items():
        d = root / RUN.format(ins)
        d.mkdir()
        (d / "napkin_check.tsv").write_text(text)


def _aggregate(root):
    return subprocess.run([sys.executable, "-m", "printe.grid.aggregate_napkin", "--run-dir",
                           str(root), "--out", str(root / "calibration.tsv")],
                          capture_output=True, text=True)


def test_tables_with_other_columns_are_refused(tmp_path):
    _runs(tmp_path, {"1e-9": BYTES, "2e-9": BP.format("2e-9")})
    r = _aggregate(tmp_path)
    assert r.returncode != 0 and "Traceback" not in r.stderr
    assert RUN.format("1e-9") in r.stderr and RUN.format("2e-9") in r.stderr
    assert "pred_size_bytes" in r.stderr and "estimate_genome_size --check" in r.stderr
    assert not (tmp_path / "calibration.tsv").exists()


def test_tables_with_the_same_columns_are_merged(tmp_path):
    _runs(tmp_path, {"1e-9": BP.format("1e-9"), "2e-9": BP.format("2e-9")})
    r = _aggregate(tmp_path)
    assert r.returncode == 0, r.stderr
    lines = (tmp_path / "calibration.tsv").read_text().splitlines()
    assert lines[0] == "dir\t" + BP.splitlines()[0]
    assert [line.split("\t")[0] for line in lines[1:]] == [RUN.format("1e-9"), RUN.format("2e-9")]
