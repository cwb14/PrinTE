"""purge_intermediates: what it deletes, and a summary that says finished / stopped early
(a "hit" is a run that finished inside the size band, which purge cannot know)."""
import subprocess
import sys

DONE = "Pipeline started at Tue\nPipeline completed at Tue\n"
STOPPED = ("Pipeline started at Tue\nConfidently above target. Stopping at generation 5.\n"
           "Pipeline completed at Tue\n")


def _run_dir(root, ins):
    d = root / f"insertion_rates_{ins}_deletion_rates_1e-12_solo_ratio_50_length_bias_5"
    d.mkdir()
    return d


def test_purge_summary_and_files(tmp_path):
    finished, stopped, running = (_run_dir(tmp_path, x) for x in ("1e-11", "2e-11", "3e-11"))
    for d, log in ((finished, DONE), (stopped, STOPPED), (running, "Pipeline started at Tue\n")):
        (d / "pipeline.log").write_text(log)
        (d / "gen5_final.fasta").write_text(">c\nACGT\n")
    (finished / "gen10_final.fasta").write_text(">c\nACGTACGT\n")
    (finished / "gen10_final.bed").write_text("c\t0\t4\n")

    r = subprocess.run([sys.executable, "-m", "printe.grid.purge_intermediates",
                        "--run-dir", str(tmp_path), "--ge", "10", "--execute"],
                       capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    assert "Scanned:   1 finished, 1 stopped early, 1 in-progress (skipped)" in r.stdout
    assert " hit" not in r.stdout and "failed" not in r.stdout
    assert (finished / "gen10_final.fasta").exists() and (finished / "gen10_final.bed").exists()
    assert not (finished / "gen5_final.fasta").exists()
    assert not (stopped / "gen5_final.fasta").exists()
    assert (running / "gen5_final.fasta").exists()
    assert all((d / "pipeline.log").exists() for d in (finished, stopped, running))
