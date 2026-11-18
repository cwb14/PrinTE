import csv
import math
import subprocess
import sys

from printe.grid import build_composite_matrix as bcm

HEADER = "#seq_id\tseq_len\tstatus\tltr5_start\tltr5_end\tltr3_start\tltr3_end\tp_dist\n"
REF_ROWS = [("c1:1-5000#LTR/Copia", 5000, 0.01), ("c1:6000-13000#LTR/Gypsy", 7000, 0.03),
            ("c1:14000-20000#LTR/Gypsy", 6000, 0.05)]
OTHER_ROWS = [("c1:1-5000#LTR/Copia", 5000, 0.20), ("c1:6000-15000#LTR/Gypsy", 9000, 0.22)]


def _tsv(path, rows):
    path.write_text(HEADER + "".join(
        f"{n}\t{length}\tpass\t1\t2\t3\t{length}\t{p}\n" for n, length, p in rows))


def _build(tmp_path):
    _tsv(tmp_path / "ref.tsv", REF_ROWS)
    (tmp_path / "ref.fa.fai").write_text("c1\t100000\t5\t60\t61\n")
    sims = {
        "insertion_rates_1e-11_deletion_rates_1e-12_solo_ratio_50_length_bias_1": REF_ROWS,
        "insertion_rates_2e-11_deletion_rates_1e-12_solo_ratio_50_length_bias_1": OTHER_ROWS,
    }
    for name, rows in sims.items():
        d = tmp_path / name
        d.mkdir()
        (d / "gen100_final.fasta.fai").write_text(
            "c1\t100000\t5\t60\t61\n" if rows is REF_ROWS else "c1\t60000\t5\t60\t61\n")
        _tsv(d / "gen100_LTR_depth0_clean_ltr.tsv", rows)


ARGS = ["--ref-tsv", "ref.tsv", "--ref-fasta", "ref.fa.fai",
        "--gen-prefix", "gen100_final.fasta.fai",
        "--exp-tsv-name", "gen100_LTR_depth0_clean_ltr.tsv",
        "--dist-metric", "rms", "--alphas", "0", "0", "10", "1",
        "--pdist-col", "p_dist", "--output", "out.tsv", "--threads", "1"]


def _check(tmp_path):
    with open(tmp_path / "out.tsv") as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    assert len(rows) == 2
    by_ins = {r["insertion_rate"]: r for r in rows}
    assert set(by_ins) == {"1e-11", "2e-11"}
    for r in rows:
        assert r["deletion_rate"] == "1e-12"
        assert r["solo_ratio"] == "50"
        assert r["length_bias"] == "1"
        assert math.isfinite(float(r["Composite"]))
    assert float(by_ins["1e-11"]["Composite"]) == 0.0
    assert float(by_ins["2e-11"]["Composite"]) > 0.0


def test_score_runs_comparisons_in_process_tree(tmp_path, monkeypatch):
    _build(tmp_path)
    monkeypatch.chdir(tmp_path)
    bcm.main(ARGS)
    _check(tmp_path)


def test_score_console_module_entry(tmp_path):
    _build(tmp_path)
    subprocess.run([sys.executable, "-m", "printe.grid.build_composite_matrix", *ARGS],
                   cwd=tmp_path, check=True, capture_output=True)
    _check(tmp_path)


def test_default_compare_command_runs_module():
    job = ("d", "1", "1", "50", "1", "e.fa", "e.tsv", bcm.build_parser().get_default("compare_script"),
           "r.tsv", "r.fa", "rms", [0, 0, 10, 1], "p_dist")
    cmd = bcm.build_compare_cmd(job)
    assert cmd[:3] == [sys.executable, "-m", "printe.grid.compare_genomes"]


def test_compare_script_override_runs_path():
    job = ("d", "1", "1", "50", "1", "e.fa", "e.tsv", "/x/custom.py",
           "r.tsv", "r.fa", "rms", [0, 0, 10, 1], "p_dist")
    assert bcm.build_compare_cmd(job)[:2] == [sys.executable, "/x/custom.py"]


def _score(tmp_path, *extra):
    return subprocess.run([sys.executable, "-m", "printe.grid.build_composite_matrix", *ARGS, *extra],
                          cwd=tmp_path, capture_output=True, text=True)


def test_score_exits_nonzero_when_no_run_can_be_scored(tmp_path):
    _build(tmp_path)
    for d in tmp_path.glob("insertion_rates_*"):     # tables without an age column
        (d / "gen100_LTR_depth0_clean_ltr.tsv").write_text("#seq_id\tseq_len\nc1:1-10\t10\n")
    r = _score(tmp_path)
    assert r.returncode != 0
    assert "none of the 2 runs could be scored: 2 failed" in r.stderr
    assert "Traceback" not in r.stderr
    assert not (tmp_path / "out.tsv").exists()


def test_score_exits_nonzero_when_every_row_would_be_imputed(tmp_path):
    _build(tmp_path)
    for d in tmp_path.glob("insertion_rates_*"):
        (d / "gen100_LTR_depth0_clean_ltr.tsv").unlink()
    r = _score(tmp_path)
    assert r.returncode != 0
    assert "none of the 2 runs could be scored" in r.stderr
    assert "gen100_LTR_depth0_clean_ltr.tsv" in r.stderr
    assert not (tmp_path / "out.tsv").exists()


def test_score_imputes_a_missing_run_when_others_score(tmp_path):
    _build(tmp_path)
    next(tmp_path.glob("insertion_rates_2e-11*/gen100_LTR_depth0_clean_ltr.tsv")).unlink()
    r = _score(tmp_path)
    assert r.returncode == 0, r.stderr
    with open(tmp_path / "out.tsv") as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    assert len(rows) == 2
    imputed = [row for row in rows if row["exp_genome_size"] == "0"]
    assert len(imputed) == 1 and imputed[0]["insertion_rate"] == "2e-11"


def test_score_stops_at_once_on_an_unreadable_reference(tmp_path):
    _build(tmp_path)
    (tmp_path / "ref.tsv").write_text("#seq_id\tseq_len\tidentity\nc1:1-10\t10\t0.9\n")
    r = _score(tmp_path)
    assert r.returncode != 0
    assert "ref.tsv" in r.stderr and "p_dist" in r.stderr
    assert "failed for" not in r.stderr          # stopped before any run was compared
    assert not (tmp_path / "out.tsv").exists()


SYNLTR_HEADER = "#name\tLTR_len\taln_len\tsubs\tti\ttv\traw_d\traw_T\n"


def test_score_reads_synltr_tables_by_default(tmp_path):
    """1.0.3's docs scored synLTR *_r1_ltr.tsv tables (age in raw_d, column 7); the default
    --pdist-col auto still reads them."""
    def synltr(path, rows):
        path.write_text(SYNLTR_HEADER + "".join(
            f"{n}\t200\t190\t1\t1\t0\t{p}\t1\n" for n, _length, p in rows))
    _build(tmp_path)
    synltr(tmp_path / "ref.tsv", REF_ROWS)
    for d in tmp_path.glob("insertion_rates_*"):
        rows = REF_ROWS if d.name.startswith("insertion_rates_1e-11") else OTHER_ROWS
        synltr(d / "gen100_LTR_depth0_clean_ltr.tsv", rows)
    args = [a for a in ARGS]
    i = args.index("--pdist-col")
    del args[i:i + 2]
    r = subprocess.run([sys.executable, "-m", "printe.grid.build_composite_matrix", *args],
                       cwd=tmp_path, capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    _check(tmp_path)
