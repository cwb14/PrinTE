"""log_to_report turns pipeline.log into the per-generation pipeline.report table.
The phrasings below are what PrinTE.sh's steps actually print."""

import subprocess
import sys


def build(tmp_path, log_text):
    log = tmp_path / "pipeline.log"
    log.write_text(log_text)
    out = tmp_path / "pipeline.report"
    proc = subprocess.run(
        [sys.executable, "-m", "printe.util.log_to_report", "-in", str(log), "-out", str(out)],
        capture_output=True, text=True,
    )
    assert proc.returncode == 0, proc.stderr
    return [ln for ln in out.read_text().splitlines() if ln.strip()]


LOG = (
    "Total TE insertions performed: 4 (Nested: 1, Non-nested: 3)\n"
    "Calculated number of TE excisions: 2\n"
    "Selected 2 removal events\n"
    "Updated FASTA written to gen100_final.fasta\n"
    "Total TE insertions performed: 6 (Nested: 2, Non-nested: 4)\n"
    "Calculated number of TE excisions: 1\n"
    "Selected 1 removal events\n"
    "Updated FASTA written to gen200_final.fasta\n"
)


def test_one_row_per_sampled_generation(tmp_path):
    rows = build(tmp_path, LOG)
    assert len(rows) >= 3  # header plus two generations


def test_generations_appear_in_order(tmp_path):
    body = "\n".join(build(tmp_path, LOG))
    assert "100" in body and "200" in body
    assert body.index("100") < body.index("200")


def test_insertion_counts_are_carried_through(tmp_path):
    body = "\n".join(build(tmp_path, LOG))
    assert "4" in body and "6" in body


def test_empty_log_does_not_crash(tmp_path):
    build(tmp_path, "")


def _gen(gen, ins, calc, sel):
    return (f"Total TE insertions performed: {ins} (Nested: 0, Non-nested: {ins})\n"
            f"Calculated number of TE excisions: {calc}\n"
            f"Selected {sel} removal events\n"
            f"Updated FASTA written to gen{gen}_final.fasta\n")


def _rows(lines):
    return [ln.split("\t") for ln in lines[1:]]


def test_rows_come_from_every_segment_of_a_resumed_log(tmp_path):
    log = (_gen(100, 4, 2, 2) + _gen(200, 6, 1, 1)
           + "=== Resumed at Tue ===\n" + _gen(300, 8, 3, 3))
    assert [r[0] for r in _rows(build(tmp_path, log))] == ["100", "200", "300"]


def test_a_generation_redone_after_a_resume_keeps_the_later_row(tmp_path):
    # the first segment wrote gen 300 and then crashed; the resumed run redid it
    log = (_gen(100, 4, 2, 2) + _gen(200, 6, 1, 1) + _gen(300, 99, 9, 9)
           + "=== Resumed at Tue ===\n" + _gen(300, 8, 3, 3))
    rows = _rows(build(tmp_path, log))
    assert [r[0] for r in rows] == ["100", "200", "300"]
    assert rows[2] == ["300", "8(0/8)", "3", "3"]


def test_rows_are_written_in_generation_order(tmp_path):
    log = _gen(300, 8, 3, 3) + "=== Resumed at Tue ===\n" + _gen(100, 4, 2, 2) + _gen(200, 6, 1, 1)
    assert [r[0] for r in _rows(build(tmp_path, log))] == ["100", "200", "300"]


def test_a_missing_log_is_an_error(tmp_path):
    proc = subprocess.run(
        [sys.executable, "-m", "printe.util.log_to_report",
         "-in", str(tmp_path / "nope.log"), "-out", str(tmp_path / "pipeline.report")],
        capture_output=True, text=True,
    )
    assert proc.returncode != 0
    assert "nope.log" in proc.stdout + proc.stderr
    assert not (tmp_path / "pipeline.report").exists()
