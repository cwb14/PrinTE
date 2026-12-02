"""printe-benchmark (printe.util.bedtools): overlap scoring of PASS/SCN calls against a BED."""
import gzip
import re
import subprocess
import sys

import pytest

from printe.util import bedtools


def run(tmp_path, pred_text, bed_text, *extra, pred_name="calls.pass.list"):
    pred = tmp_path / pred_name
    bed = tmp_path / "truth.bed"
    pred.write_text(pred_text)
    bed.write_text(bed_text)
    return subprocess.run(
        [sys.executable, "-m", "printe.util.bedtools", "-pass_scn", str(pred),
         "-bed", str(bed), *extra],
        capture_output=True, text=True,
    )


def overlap_counts(stdout):
    m = re.search(r"Overlapping entries: (\d+) \((\d+) unique\)", stdout)
    assert m, stdout
    return int(m.group(1)), int(m.group(2))


def bed_line(chrom, start, end, name="TE1#LTR/Copia"):
    return f"{chrom}\t{start}\t{end}\t{name}\tNA\t+\n"


def scn_line(start, end, chrom):
    cols = [str(start), str(end), str(end - start + 1), "1", "10", "10", "1", "10",
            "10", "0.95", "0", chrom]
    return " ".join(cols) + "\n"


def test_call_overlapping_nothing_is_not_a_hit_at_default_r(tmp_path):
    proc = run(tmp_path, "chr1:5001..5400\n", bed_line("chr1", 99, 200))
    assert proc.returncode == 0, proc.stderr
    assert overlap_counts(proc.stdout) == (0, 0)


def test_one_bp_overlap_is_a_hit_at_default_r(tmp_path):
    proc = run(tmp_path, "chr1:200..400\n", bed_line("chr1", 99, 200))
    assert proc.returncode == 0, proc.stderr
    assert overlap_counts(proc.stdout) == (1, 1)


def test_pass_coordinates_are_one_based_closed(tmp_path):
    # BED 99-200 (0-based half-open) is bp 100..200 (1-based closed)
    proc = run(tmp_path, "chr1:100..200\n", bed_line("chr1", 99, 200), "-r", "1.0")
    assert proc.returncode == 0, proc.stderr
    assert overlap_counts(proc.stdout) == (1, 1)


def test_pass_dash_separator_and_annotation_suffix(tmp_path):
    proc = run(tmp_path, "chr1:100-200#LTR/Gypsy\n", bed_line("chr1", 99, 200), "-r", "1.0")
    assert overlap_counts(proc.stdout) == (1, 1)


def test_scn_coordinates_are_one_based_closed(tmp_path):
    proc = run(tmp_path, scn_line(100, 200, "chr1"), bed_line("chr1", 99, 200),
               "-r", "1.0", pred_name="calls.scn")
    assert proc.returncode == 0, proc.stderr
    assert overlap_counts(proc.stdout) == (1, 1)


def test_reversed_pass_coordinates_are_normalized(tmp_path):
    proc = run(tmp_path, "chr1:200..100\n", bed_line("chr1", 99, 200), "-r", "1.0")
    assert overlap_counts(proc.stdout) == (1, 1)


def test_call_is_credited_to_best_reciprocal_truth(tmp_path):
    truth = bed_line("chr1", 0, 1000, "FIRST#LTR/Copia") + bed_line("chr1", 500, 1500, "BEST#LTR/Copia")
    proc = run(tmp_path, "chr1:501..1500\n", truth, "-r", "0.1", "-print", "overlapping")
    assert proc.returncode == 0, proc.stderr
    assert overlap_counts(proc.stdout) == (1, 1)
    assert "BEST#" in proc.stdout
    assert "FIRST#" not in proc.stdout


def test_precision_recall_on_small_set(tmp_path):
    truth = bed_line("chr1", 99, 200) + bed_line("chr1", 999, 1200) + bed_line("chr2", 0, 100)
    calls = "chr1:100..200\nchr1:1000..1200\nchr1:9000..9100\n"
    proc = run(tmp_path, calls, truth, "-r", "0.9")
    assert overlap_counts(proc.stdout) == (2, 2)
    assert "Precision = 0.6667" in proc.stdout
    assert "Recall    = 0.6667" in proc.stdout


def test_unreadable_input_stops_with_message(tmp_path):
    bed = tmp_path / "truth.bed"
    bed.write_text(bed_line("chr1", 0, 100))
    proc = subprocess.run(
        [sys.executable, "-m", "printe.util.bedtools", "-pass_scn", str(tmp_path / "missing.scn"),
         "-bed", str(bed)], capture_output=True, text=True)
    assert proc.returncode != 0
    assert "missing.scn" in proc.stderr
    assert "Traceback" not in proc.stderr


def test_scn_with_fewer_than_twelve_columns_stops_with_message(tmp_path):
    line = " ".join(["100", "200", "101", "1", "10", "10", "1", "10", "10", "0.9", "chr1"]) + "\n"
    proc = run(tmp_path, line, bed_line("chr1", 99, 200), pred_name="calls.scn")
    assert proc.returncode != 0
    assert "12" in proc.stderr
    assert "Overlapping entries" not in proc.stdout


def test_input_without_any_record_stops(tmp_path):
    proc = run(tmp_path, "# nothing here\n", bed_line("chr1", 99, 200))
    assert proc.returncode != 0
    assert "no" in proc.stderr.lower()


def test_help_states_convention_and_names_no_missing_script():
    proc = subprocess.run([sys.executable, "-m", "printe.util.bedtools", "-h"],
                          capture_output=True, text=True)
    assert proc.returncode == 0
    assert "extract_intact_LTR" not in proc.stdout
    assert "1-based" in proc.stdout
    assert "0-based" in proc.stdout


def test_dead_parsers_are_gone():
    assert not hasattr(bedtools, "parse_scn")
    assert not hasattr(bedtools, "parse_pass")


def test_printe_intact_keeps_only_intact_ltr_records(tmp_path):
    truth = (bed_line("chr1", 99, 200, "A#LTR/Copia")
             + bed_line("chr1", 999, 1200, "B_FRAG#LTR/Copia")
             + bed_line("chr1", 2000, 2100, "gene1")
             + bed_line("chr1", 3000, 3100, "C#DNA/DTA"))
    proc = run(tmp_path, "chr1:100..200\n", truth, "--printe-intact", "-r", "1.0")
    assert proc.returncode == 0, proc.stderr
    assert "1 intact LTR-RT entries" in proc.stdout
    assert overlap_counts(proc.stdout) == (1, 1)


@pytest.mark.parametrize("a,b,expected", [
    ((0, 100), (100, 200), (0.0, 0.0)),
    ((0, 100), (50, 150), (0.5, 0.5)),
])
def test_reciprocal_overlap(a, b, expected):
    assert bedtools.reciprocal_overlap(*a, *b) == expected


def brute_force_matches(calls, truths, r):
    """Every call against every truth on its chromosome: the call goes to the truth with the
    best reciprocal overlap (the first of equals in start order), if both overlaps reach r."""
    calls_by, truths_by = {}, {}
    for idx, (chrom, start, end, _) in enumerate(calls):
        calls_by.setdefault(chrom, []).append((start, end, idx))
    for idx, (chrom, start, end, _) in enumerate(truths):
        truths_by.setdefault(chrom, []).append((start, end, idx))
    for rows in list(calls_by.values()) + list(truths_by.values()):
        rows.sort(key=lambda x: x[0])
    matched_calls, matched_truths, truth_to_calls = set(), set(), {}
    for chrom, rows in calls_by.items():
        for s, e, i in rows:
            best, best_score = None, 0.0
            for bs, be, j in truths_by.get(chrom, []):
                ro_c, ro_t = bedtools.reciprocal_overlap(s, e, bs, be)
                if ro_c <= 0 or ro_c < r or ro_t < r:
                    continue
                if min(ro_c, ro_t) > best_score:
                    best, best_score = j, min(ro_c, ro_t)
            if best is not None:
                matched_calls.add(i)
                matched_truths.add(best)
                truth_to_calls.setdefault(best, []).append(i)
    return matched_calls, matched_truths, truth_to_calls


def random_intervals(rng, n, chroms, span, max_len):
    out = []
    for _ in range(n):
        chrom = rng.choice(chroms)
        start = rng.randrange(span)
        end = start + rng.choice([0, 1, rng.randrange(1, max_len), rng.randrange(1, 20 * max_len)])
        out.append((chrom, start, end, f"{chrom}:{start}-{end}"))
    return out


@pytest.mark.parametrize("seed", range(12))
def test_indexed_best_match_equals_the_all_pairs_search(seed):
    """The per-chromosome index (truths by start, with the running maximum of their ends)
    only skips truths that cannot overlap a call, so every match and its order are those of
    comparing each call with every truth: nested, overlapping, duplicated and empty truths,
    calls on chromosomes without truths, and every -r."""
    import random
    rng = random.Random(seed)
    truths = random_intervals(rng, rng.randrange(1, 300), ["c1", "c2", "c3"], 5000, 200)
    truths += [truths[k] for k in rng.sample(range(len(truths)), min(10, len(truths)))]
    calls = random_intervals(rng, rng.randrange(1, 300), ["c1", "c2", "c4"], 5000, 200)
    calls = [c for c in calls if c[2] > c[1]]
    for r in (0.0, 0.1, 0.5, 0.9, 1.0):
        got = bedtools.best_matches(calls, truths, r)
        want = brute_force_matches(calls, truths, r)
        assert (got[0], got[1], dict(got[2])) == want, (seed, r)


# ---- output a user can load, and mistakes that would otherwise score silently -------------

def test_unique_bed_writes_a_loadable_bed_and_the_summary_to_stderr(tmp_path):
    missed = bed_line("chr1", 999, 1200, "MISSED#LTR/Gypsy")
    proc = run(tmp_path, "chr1:100..200\n", bed_line("chr1", 99, 200) + missed,
               "-r", "0.9", "-print", "unique-bed")
    assert proc.returncode == 0, proc.stderr
    assert proc.stdout == missed
    assert "Recall    = 0.5000" in proc.stderr


def test_unique_input_writes_the_false_calls_as_given(tmp_path):
    proc = run(tmp_path, "chr1:100..200\tLTR_peel_cols\nchr1:9000..9100\tmore\n",
               bed_line("chr1", 99, 200), "-r", "0.9", "-print", "unique-input")
    assert proc.returncode == 0, proc.stderr
    assert proc.stdout == "chr1:9000..9100\tmore\n"
    assert "Precision = 0.5000" in proc.stderr


def test_warns_when_no_call_is_on_a_sequence_of_the_answer_key(tmp_path):
    proc = run(tmp_path, "Chr1:100..200\n", bed_line("chr1", 99, 200), "-r", "0.9")
    assert proc.returncode == 0, proc.stderr
    assert "Chr1" in proc.stderr and "chr1" in proc.stderr and "rename" in proc.stderr


def test_no_warning_when_the_sequence_names_match(tmp_path):
    proc = run(tmp_path, "chr1:5000..5100\n", bed_line("chr1", 99, 200), "-r", "0.9")
    assert "rename" not in proc.stderr


def test_track_and_browser_lines_are_not_calls(tmp_path):
    calls = "track name=mytool:1..\nbrowser position chr1:1-100\nchr1:100..200\n"
    proc = run(tmp_path, calls, bed_line("chr1", 99, 200), "-r", "0.9")
    assert proc.returncode == 0, proc.stderr
    assert overlap_counts(proc.stdout) == (1, 1)


def test_a_first_record_that_is_neither_pass_nor_scn_is_quoted(tmp_path):
    proc = run(tmp_path, "\n# header\nmy call at chr1 100 200\n", bed_line("chr1", 99, 200))
    assert proc.returncode != 0
    assert "line 3" in proc.stderr and "my call at chr1 100 200" in proc.stderr


@pytest.mark.parametrize("r", ["90", "-0.1", "1.5", "nan"])
def test_r_outside_0_to_1_is_refused_with_the_fraction_to_write(tmp_path, r):
    # -r 90 meant 90%: as a fraction it can never be reached, so every call would score false
    proc = run(tmp_path, "chr1:100..200\n", bed_line("chr1", 99, 200), "-r", r)
    assert proc.returncode != 0
    assert proc.stderr.startswith("Error: -r") and "-r 0.9" in proc.stderr, proc.stderr
    assert proc.stderr.count("\n") == 1, proc.stderr
    assert "Overlapping entries" not in proc.stdout


@pytest.mark.parametrize("which", ["calls", "bed", "both"])
@pytest.mark.parametrize("suffix", [".gz", ""])
def test_gzipped_inputs_are_read_whatever_their_name(tmp_path, which, suffix):
    pred, bed = tmp_path / "calls.pass.list", tmp_path / "truth.bed"
    texts = {pred: "chr1:100..200\nchr1:9000..9100\n", bed: bed_line("chr1", 99, 200)}
    args = {}
    for path, text in texts.items():
        if which == "both" or (path == pred) == (which == "calls"):
            path = path.with_name(path.name + suffix)
            with gzip.open(path, "wt") as fh:
                fh.write(text)
        else:
            path.write_text(text)
        args["pred" if "calls" in path.name else "bed"] = path
    for intact in ((), ("--printe-intact",)):
        proc = subprocess.run([sys.executable, "-m", "printe.util.bedtools", "-pass_scn",
                               str(args["pred"]), "-bed", str(args["bed"]), "-r", "0.9", *intact],
                              capture_output=True, text=True)
        assert proc.returncode == 0, proc.stderr
        assert overlap_counts(proc.stdout) == (1, 1)
        assert "Precision = 0.5000" in proc.stdout


@pytest.mark.parametrize("flag", ["-pass_scn", "-bed"])
def test_a_binary_input_is_named_not_a_traceback(tmp_path, flag):
    pred, bed = tmp_path / "calls.pass.list", tmp_path / "truth.bed"
    pred.write_text("chr1:100..200\n")
    bed.write_text(bed_line("chr1", 99, 200))
    bad = pred if flag == "-pass_scn" else bed
    bad.write_bytes(b"\x89PNG\r\n\x1a\n\xff\xfe\x00\x01binary")
    proc = subprocess.run([sys.executable, "-m", "printe.util.bedtools", "-pass_scn", str(pred),
                           "-bed", str(bed)], capture_output=True, text=True)
    assert proc.returncode != 0
    assert "Traceback" not in proc.stderr, proc.stderr
    assert proc.stderr.startswith(f"Error: {bad}"), proc.stderr
