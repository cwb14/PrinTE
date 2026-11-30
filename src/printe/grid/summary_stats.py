#!/usr/bin/env python3

import argparse
import sys


def parse_args():
    parser = argparse.ArgumentParser(
        description="Bin values and report total count per bin."
    )
    parser.add_argument(
        "--bins",
        type=int,
        required=True,
        help="Total number of bins (>= 2). Bin 0 is always 0.0000000–0.0000000."
    )
    parser.add_argument(
        "--bin_max",
        type=float,
        required=True,
        help="Maximum value to consider; values larger than this are ignored."
    )
    parser.add_argument(
        "--input",
        required=True,
        help="Input file with one value per line, or '-' for stdin."
    )
    return parser.parse_args()


def read_values(path, bin_max):
    if path == "-":
        fh = sys.stdin
    else:
        fh = open(path)

    vals = []
    total_read = 0

    for line in fh:
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        try:
            v = float(line)
        except ValueError:
            continue

        total_read += 1
        if v <= bin_max:
            vals.append(v)

    if fh is not sys.stdin:
        fh.close()

    return vals, total_read


NONZERO_START = 0.0000001


def bin_counts(values, bins, bin_max):
    """[(bin_start, bin_end, count)] of the values: bin 0 holds the exact zeros, the other
    bins - 1 split (NONZERO_START, bin_max] evenly (a value below NONZERO_START goes to
    bin 1, one at bin_max to the last). Values above bin_max are not counted."""
    width = (bin_max - NONZERO_START) / (bins - 1) if bin_max > NONZERO_START else 0.0
    counts = [0] * bins
    for v in values:
        if v > bin_max:
            continue
        if v == 0.0:
            idx = 0
        elif width <= 0:
            idx = bins - 1
        elif v < NONZERO_START:
            idx = 1
        else:
            idx = min(int((v - NONZERO_START) / width) + 1, bins - 1)
        counts[idx] += 1
    out = [(0.0, 0.0, counts[0])]
    for i in range(1, bins):
        if width > 0:
            out.append((NONZERO_START + (i - 1) * width, NONZERO_START + i * width, counts[i]))
        else:
            out.append((NONZERO_START, NONZERO_START, counts[i]))
    return out


def main():
    args = parse_args()

    if args.bins < 2:
        sys.stderr.write("ERROR: --bins must be at least 2.\n")
        sys.exit(1)

    values, total_read = read_values(args.input, args.bin_max)

    print(f"# total_values_read\t{total_read}")
    print(f"# total_values_used_(<=bin_max)\t{len(values)}")
    print("# bin_index\tbin_start\tbin_end\tcount")
    for i, (start, end, count) in enumerate(bin_counts(values, args.bins, args.bin_max)):
        print(f"{i}\t{start:.7f}\t{end:.7f}\t{count}")


if __name__ == "__main__":
    main()
