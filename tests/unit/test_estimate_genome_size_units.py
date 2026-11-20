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


# The table this module carried before it read cutpaste_common.TSD_RULES (expected TSD length
# per insertion, bp): every family must keep its value.
OLD_TSD_MEANS = {
    ("ltr", "copia"): 5.0, ("ltr", "gypsy"): 5.0, ("ltr", "solo"): 5.0, ("ltr", "ty3"): 5.0,
    ("ltr", "unknown"): 5.0, ("ltr", "crm"): 5.0, ("ltr", "trim"): 5.0,
    ("dna", "harbinger"): 3.0, ("dna", "mariner"): 2.0,
    ("dnaauto", "helitron"): 0.0, ("dna", "helitron"): 0.0, ("dnanona", "helitron"): 0.0,
    ("mite", "stow"): 6.0, ("mite", "tourist"): 6.0,
    ("sine", "trna"): 12.5, ("sine", "unknown"): 12.5,
    ("line", "l1"): 12.5, ("line", "unknown"): 12.5, ("line", "rte"): 12.5,
    ("dnaauto", "cacta"): 3.0, ("dna", "cacta"): 3.0, ("dnanona", "cacta"): 3.0,
    ("dna", "hat"): 6.5, ("dnanona", "hat"): 6.5, ("dnaauto", "hat"): 6.5,
    ("dnaauto", "mudr"): 8.5, ("dnanona", "mule"): 8.5, ("dna", "mudr"): 8.5,
    ("dnaauto", "mule"): 8.5,
    ("dna", "dta"): 6.5, ("mite", "dta"): 6.5,
    ("dna", "dtc"): 3.0, ("mite", "dtc"): 3.0,
    ("dna", "dth"): 6.0, ("mite", "dth"): 6.0,
    ("dna", "dtm"): 8.5, ("mite", "dtm"): 8.5,
    ("dna", "dtt"): 6.0, ("mite", "dtt"): 6.0,
    ("dnaauto", "cactg"): 3.0, ("dnaauto", "mle"): 6.0,
    ("dnaauto", "pile"): 6.0, ("dnaauto", "pole"): 6.0,
    ("dnanona", "cactg"): 3.0, ("dnanona", "mle"): 6.0, ("dnanona", "muletir"): 8.5,
    ("dnanona", "pile"): 6.0, ("dnanona", "pole"): 6.0,
    ("dnanona", "tourist"): 6.0, ("dnanona", "unknown"): 6.0,
    ("dna", "mutator"): 8.5, ("dna", "tc1_mariner"): 6.0, ("dna", "unknown"): 6.0,
}


def test_expected_tsd_lengths_are_the_midpoints_of_the_inserter_rules():
    from printe import cutpaste_common as cc
    from printe.estimate_genome_size import expected_tsd_length
    assert set(OLD_TSD_MEANS) == set(cc.TSD_RULES)
    for (c, s), (lo, hi) in cc.TSD_RULES.items():
        assert expected_tsd_length(c, s) == (lo + hi) / 2 == OLD_TSD_MEANS[(c, s)]
        assert expected_tsd_length(c.upper(), s.title()) == (lo + hi) / 2
    assert expected_tsd_length("Weird", "family") == cc.DEFAULT_TSD == 5.0
    assert expected_tsd_length("", "") == 5.0


def test_rate_options_say_per_bp_per_generation():
    import subprocess
    import sys
    out = subprocess.run([sys.executable, "-m", "printe.estimate_genome_size", "--help"],
                         capture_output=True, text=True, check=True).stdout
    assert " ".join(out.split()).count("per bp per generation (PrinTE passes -F)") == 2


def test_expected_tsd_lengths_follow_the_inserter_table(monkeypatch):
    from printe import cutpaste_common as cc
    from printe.estimate_genome_size import expected_tsd_length
    monkeypatch.setitem(cc.TSD_RULES, ("dna", "newfamily"), (4, 9))
    assert expected_tsd_length("DNA", "NewFamily") == 6.5
