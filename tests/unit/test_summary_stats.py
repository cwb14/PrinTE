"""summary_stats bins LTR-RT ages for the ancestral reconstruction; printe-track1 burnin-args
bins a living genome's ages the same way, through bin_counts."""

import subprocess
import sys

from printe.grid.summary_stats import bin_counts

VALUES = "0\n0.0\n5e-8\n0.00005\n0.003\n0.0031\n0.05\n0.149\n0.15\n0.16\nNA\n\n# note\n"
# printed by summary_stats before bin_counts was split out of it
GOLDEN = (
    "# total_values_read\t10\n"
    "# total_values_used_(<=bin_max)\t9\n"
    "# bin_index\tbin_start\tbin_end\tcount\n"
    "0\t0.0000000\t0.0000000\t2\n"
    "1\t0.0000001\t0.0375001\t4\n"
    "2\t0.0375001\t0.0750000\t1\n"
    "3\t0.0750000\t0.1125000\t0\n"
    "4\t0.1125000\t0.1500000\t2\n"
)


def test_summary_stats_prints_what_it_always_printed():
    p = subprocess.run([sys.executable, "-m", "printe.grid.summary_stats", "--bins", "5",
                        "--bin_max", "0.15", "--input", "-"],
                       input=VALUES, capture_output=True, text=True, check=True)
    assert p.stdout == GOLDEN


def test_bin_counts_puts_zeros_in_bin_0_and_leaves_out_values_above_the_maximum():
    bins = bin_counts([0, 0.0, 5e-8, 0.00005, 0.003, 0.0031, 0.05, 0.149, 0.15], 5, 0.15)
    assert [c for _, _, c in bins] == [2, 4, 1, 0, 2]
    assert bins[0][:2] == (0.0, 0.0) and bins[1][0] == 1e-7 and abs(bins[-1][1] - 0.15) < 1e-12
    # a value above bin_max is not counted
    assert sum(c for _, _, c in bin_counts([0.16, 0.2], 5, 0.15)) == 0
