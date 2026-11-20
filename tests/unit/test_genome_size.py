"""Genome size is counted in bases, from a FASTA or its .fai index."""

import argparse
import os
from pathlib import Path

import pytest

from printe.grid.grid_utils import genome_bp
from printe.grid.guided_search import harvest_results

PRINTE_SH = Path(__file__).resolve().parents[2] / "PrinTE.sh"


def _write_fasta(path, lengths, width=60):
    with open(path, "w") as f:
        for i, n in enumerate(lengths):
            f.write(f">chr{i}\n")
            seq = "A" * n
            for j in range(0, n, width):
                f.write(seq[j:j + width] + "\n")


def test_genome_bp_counts_bases_not_bytes(tmp_path):
    fa = tmp_path / "g.fa"
    _write_fasta(fa, [150, 70])
    assert genome_bp(fa) == 220
    assert fa.stat().st_size != 220


def test_genome_bp_reads_fai(tmp_path):
    fai = tmp_path / "g.fa.fai"
    fai.write_text("c1\t100\t5\t60\t61\nc2\t50\t120\t60\t61\n")
    assert genome_bp(fai) == 150
    assert genome_bp(str(fai)) == 150


def test_genome_bp_uses_fresh_fai_beside_fasta(tmp_path):
    fa = tmp_path / "g.fa"
    _write_fasta(fa, [150, 70])
    fai = tmp_path / "g.fa.fai"
    fai.write_text("c1\t100\t5\t60\t61\nc2\t50\t120\t60\t61\n")
    os.utime(fa, (1000, 1000))
    os.utime(fai, (2000, 2000))
    assert genome_bp(fa) == 150


def test_genome_bp_ignores_stale_fai(tmp_path):
    fa = tmp_path / "g.fa"
    _write_fasta(fa, [150, 70])
    fai = tmp_path / "g.fa.fai"
    fai.write_text("c1\t100\t5\t60\t61\nc2\t50\t120\t60\t61\n")
    os.utime(fai, (1000, 1000))
    os.utime(fa, (2000, 2000))
    assert genome_bp(fa) == 220


def _finished(d):
    (d / "pipeline.log").write_text("Pipeline started at Tue\nPipeline completed at Tue\n")


def test_harvest_labels_out_of_band_finished_run(tmp_path):
    for name, n in [
        ("insertion_rates_1e-9_deletion_rates_1e-9_solo_ratio_50_length_bias_1", 1000),
        ("insertion_rates_2e-9_deletion_rates_1e-9_solo_ratio_50_length_bias_1", 2000),
    ]:
        d = tmp_path / name
        d.mkdir()
        _write_fasta(d / "gen100_final.fasta", [n])
        _finished(d)
    rows = harvest_results(tmp_path, ge=100, mngs=900, mxgs=1100, current_round=0)
    assert {r["direction"] for r in rows} == {"hit", "too_large"}
    assert {r["genome_size"] for r in rows} == {1000, 2000}
    assert all(r["source"] == "completed" for r in rows)


def test_harvest_labels_too_small_finished_run(tmp_path):
    d = tmp_path / "insertion_rates_1e-9_deletion_rates_1e-9_solo_ratio_50_length_bias_1"
    d.mkdir()
    _write_fasta(d / "gen100_final.fasta", [500])
    _finished(d)
    rows = harvest_results(tmp_path, ge=100, mngs=900, mxgs=1100, current_round=0)
    assert [r["direction"] for r in rows] == ["too_small"]


def test_early_stop_uses_bases_not_file_bytes():
    src = PRINTE_SH.read_text()
    start = src.index('fasta="gen${current_gen}_final.fasta"')
    block = src[start:start + 800]
    assert 'stat -c%s "$fasta"' not in block
    assert 'stat -f%z "$fasta"' not in block
    assert "tr -d '\\n\\r' | wc -c" in src


def test_harvest_summary_counts_hits_by_band(tmp_path, monkeypatch, capsys):
    from printe.grid import guided_search

    runs = tmp_path / "runs"
    runs.mkdir()
    for name, n in [
        ("insertion_rates_1e-9_deletion_rates_1e-9_solo_ratio_50_length_bias_1", 1000),
        ("insertion_rates_2e-9_deletion_rates_1e-9_solo_ratio_50_length_bias_1", 500),
    ]:
        d = runs / name
        d.mkdir()
        _write_fasta(d / "gen100_final.fasta", [n])
        _finished(d)
    work = tmp_path / "work"
    work.mkdir()
    monkeypatch.chdir(work)
    guided_search.cmd_harvest(argparse.Namespace(
        run_dir=str(runs), ge=100, mngs=900, mxgs=1100))
    out = capsys.readouterr().out
    assert "1 hit" in out
    assert "1 too_small" in out
    assert "0 too_large" in out


def test_genome_bp_refuses_an_empty_fai(tmp_path):
    fai = tmp_path / "g.fa.fai"
    fai.write_text("")
    with pytest.raises(ValueError, match="empty") as e:
        genome_bp(fai)
    assert str(fai) in str(e.value)


def test_genome_bp_refuses_a_malformed_fai_line(tmp_path):
    fai = tmp_path / "g.fa.fai"
    fai.write_text("c1\t100\t5\t60\t61\nc2_truncated\n")
    with pytest.raises(ValueError, match="line 2") as e:
        genome_bp(fai)
    assert str(fai) in str(e.value)
    fai.write_text("c1\tlots\t5\t60\t61\n")
    with pytest.raises(ValueError, match="line 1"):
        genome_bp(fai)
