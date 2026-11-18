#!/usr/bin/env python3
"""Plots for the Arabidopsis tutorial. Runs inside the PrinTE image:

  ages  every LTR-RT's age (p-distance between its two LTRs), one row per species,
        and each species' cumulative age distribution
  fit   the fit map of the full search (every run, plus your own runs), and the
        best fit's LTR-RT ages next to the target species'

Ages are read from the column named p_dist; a table without that header is refused.
"""
import argparse
import csv
import os
import re
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.ticker import FuncFormatter, LogLocator, MaxNLocator, NullFormatter  # noqa: E402

MM = 1 / 25.4  # inches per mm
OKABE_ITO = ["#0072B2", "#D55E00", "#009E73", "#CC79A7", "#E69F00", "#56B4E9", "#F0E442", "#000000"]
TARGET_COLOR, BEST_COLOR, YOURS_COLOR = "#0072B2", "#D55E00", "#CC79A7"
plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Liberation Sans", "DejaVu Sans"],
    "font.size": 7,
    "axes.labelsize": 7,
    "xtick.labelsize": 6.5,
    "ytick.labelsize": 6.5,
    "legend.fontsize": 6.5,
    "axes.linewidth": 0.6,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "pdf.fonttype": 42,
})


class PlotError(Exception):
    """Bad input; the message is shown to the user."""


def log(msg):
    print(msg, file=sys.stderr)


def species_name(path):
    name = Path(path).name
    for suffix in ("_depth0_clean_ltr.tsv", ".tsv"):
        if name.endswith(suffix):
            return name[: -len(suffix)]
    return name


def read_ages(path):
    """p_dist of every LTR-RT in an LTRquest table, found by its header name."""
    try:
        f = open(path)
    except OSError as e:
        raise PlotError(f"cannot read {path}: {e.strerror}") from None
    with f:
        header = f.readline().rstrip("\n").split("\t")
        if not header[0].startswith("#"):
            raise PlotError(f"{path}: no '#' header line. Expected an LTRquest "
                            "*_depth0_clean_ltr.tsv table; refusing to guess the age column.")
        names = [h.lstrip("#").strip() for h in header]
        if "p_dist" not in names:
            raise PlotError(f"{path}: the header has no p_dist column "
                            f"(columns: {', '.join(names)})")
        col = names.index("p_dist")
        ages = []
        for n, line in enumerate(f, 2):
            if not line.strip() or line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            value = fields[col] if col < len(fields) else ""
            if value in ("", "NA", "NaN", "nan"):
                continue
            try:
                age = float(value)
            except ValueError:
                raise PlotError(f"{path}: line {n}: p_dist '{value}' is not a number") from None
            if not 0 <= age <= 1:
                raise PlotError(f"{path}: line {n}: p_dist {age:g} is outside 0-1")
            ages.append(age)
    return np.array(ages)


def read_composite(path):
    """Rows of a printe-score matrix that compared a real genome (imputed rows dropped)."""
    need = ("insertion_rate", "deletion_rate", "solo_ratio", "length_bias",
            "exp_genome_size", "Composite")
    try:
        with open(path) as f:
            reader = csv.DictReader(f, delimiter="\t")
            missing = [c for c in need if c not in (reader.fieldnames or [])]
            if missing:
                raise PlotError(f"{path}: not a printe-score matrix (missing {', '.join(missing)})")
            rows = list(reader)
    except OSError as e:
        raise PlotError(f"cannot read {path}: {e.strerror}") from None
    try:
        real = [r for r in rows if float(r["exp_genome_size"]) > 0]
        for r in real:
            for c in ("insertion_rate", "deletion_rate", "Composite"):
                r[c] = float(r[c])
    except ValueError as e:
        raise PlotError(f"{path}: {e}") from None
    return real, len(rows) - len(real)


def ecdf(ax, ages, color, label):
    x = np.sort(ages)
    y = np.arange(1, len(x) + 1) / max(len(x), 1)
    ax.step(np.r_[0, x], np.r_[0, y], where="post", color=color, lw=1.1, label=label)


def sci(x):
    """1e-09 -> 1e-9"""
    return re.sub(r"e([+-])0*(\d)", lambda m: "e" + m.group(1).replace("+", "") + m.group(2), f"{x:g}")


def log_ticks(axis, lo, hi):
    """Labeled ticks on a log axis: round values when the data span under a decade,
    1-2-5 steps under two decades, decades beyond."""
    if lo > 0 and hi / lo < 10:
        axis.set_major_locator(MaxNLocator(nbins=4))
    elif lo > 0 and hi / lo < 100:
        axis.set_major_locator(LogLocator(base=10, subs=(1, 2, 5)))
    axis.set_major_formatter(FuncFormatter(lambda v, _: sci(v)))
    axis.set_minor_formatter(NullFormatter())


def age_axis(ax, mut_rate, gen_time):
    """Top axis in millions of years: age = p-distance / (2 x mutation rate) generations."""
    if not mut_rate:
        return
    factor = gen_time / (2 * mut_rate) / 1e6
    top = ax.secondary_xaxis("top", functions=(lambda p: p * factor, lambda t: t / factor))
    top.set_xlabel(f"approx. age, million years (μ = {sci(mut_rate)}/bp/generation)")


def letter(fig, ax, text):
    box = ax.get_position()
    fig.text(box.x0 - 0.06, box.y1 + 0.01, text, fontweight="bold", fontsize=9, va="bottom")


def save(fig, out):
    """Write the figure under a temporary name, then rename it, so a half-written
    image never sits under the final name."""
    out = Path(out)
    tmp = out.with_name(out.name + ".tmp")
    fig.savefig(tmp, format=out.suffix.lstrip(".") or "png", dpi=200)
    plt.close(fig)
    os.replace(tmp, out)


def cmd_ages(args):
    data = [(species_name(t), read_ages(t)) for t in args.ltr_tables]
    if len(data) > len(OKABE_ITO):
        log(f"warning: {len(data)} species but {len(OKABE_ITO)} colors; colors repeat")
    colors = [OKABE_ITO[i % len(OKABE_ITO)] for i in range(len(data))]
    xmax = max([a.max() for _, a in data if len(a)] + [0.01]) * 1.03

    rows = len(data)
    fig = plt.figure(figsize=(180 * MM, (55 + 9 * rows) * MM))
    grid = fig.add_gridspec(2, 1, height_ratios=[9 * rows, 45], hspace=0.12,
                            left=0.14, right=0.97, top=0.86, bottom=0.11)
    ax_a = fig.add_subplot(grid[0])
    ax_b = fig.add_subplot(grid[1], sharex=ax_a)
    rng = np.random.default_rng(1)
    for i, ((name, ages), color) in enumerate(zip(data, colors)):
        y = i + rng.uniform(-0.32, 0.32, len(ages))
        ax_a.scatter(ages, y, s=3, color=color, alpha=0.55, linewidths=0, rasterized=True)
        ecdf(ax_b, ages, color, name)
        if args.verbose:
            log(f"{name}: {len(ages)} LTR-RTs, median p-distance "
                f"{np.median(ages) if len(ages) else float('nan'):.4f}")
    ax_a.set_yticks(range(rows), [f"{n}  (n = {len(a)})" for n, a in data])
    ax_a.set_ylim(rows - 0.5, -0.5)
    ax_a.tick_params(axis="x", labelbottom=False)
    ax_a.spines["left"].set_visible(False)
    ax_a.tick_params(axis="y", length=0)
    age_axis(ax_a, args.mut_rate, args.gen_time)
    ax_b.set_xlim(0, xmax)
    ax_b.set_ylim(0, 1.02)
    ax_b.set_xlabel("p-distance between the two LTRs")
    ax_b.set_ylabel("cumulative fraction\nof LTR-RTs")
    ax_b.legend(frameon=False, loc="lower right")
    letter(fig, ax_a, "A")
    letter(fig, ax_b, "B")
    save(fig, args.output)
    print(f"wrote {args.output}: {', '.join(f'{n} {len(a)}' for n, a in data)} LTR-RTs")
    return 0


def cmd_fit(args):
    full, imputed = read_composite(args.composite)
    if not full:
        raise PlotError(f"{args.composite}: no scored runs")
    if imputed:
        log(f"{args.composite}: {imputed} run(s) without a re-annotated genome left out")
    yours = read_composite(args.yours)[0] if args.yours else []
    target = species_name(args.ref_tsv)
    ref_ages, best_ages = read_ages(args.ref_tsv), read_ages(args.best_tsv)
    best = min(full, key=lambda r: r["Composite"])

    fig = plt.figure(figsize=(180 * MM, 78 * MM))
    grid = fig.add_gridspec(1, 2, width_ratios=[1.15, 1], wspace=0.42,
                            left=0.09, right=0.97, top=0.82, bottom=0.17)
    ax_a, ax_b = fig.add_subplot(grid[0]), fig.add_subplot(grid[1])

    x = np.array([r["insertion_rate"] for r in full])
    y = np.array([r["deletion_rate"] for r in full])
    score = np.array([r["Composite"] for r in full])
    dots = ax_a.scatter(x, y, c=score, cmap="viridis_r", s=12, linewidths=0, alpha=0.9,
                        label=f"{args.composite_label} (n = {len(full)})")
    if yours:
        ax_a.scatter([r["insertion_rate"] for r in yours], [r["deletion_rate"] for r in yours],
                     marker="D", s=30, facecolors="none", edgecolors=YOURS_COLOR, linewidths=1.1,
                     label=f"your runs (n = {len(yours)})")
    ax_a.scatter([best["insertion_rate"]], [best["deletion_rate"]], marker="*", s=110,
                 facecolors="none", edgecolors="black", linewidths=0.9, label="best fit")
    ax_a.set_xscale("log")
    ax_a.set_yscale("log")
    xs = np.r_[x, [r["insertion_rate"] for r in yours]]
    ys = np.r_[y, [r["deletion_rate"] for r in yours]]
    log_ticks(ax_a.xaxis, xs.min(), xs.max())
    log_ticks(ax_a.yaxis, ys.min(), ys.max())
    ax_a.set_xlabel("insertion rate (per bp per generation)")
    ax_a.set_ylabel("deletion rate (per bp per generation)")
    bar = fig.colorbar(dots, ax=ax_a, pad=0.02, fraction=0.06)
    bar.set_label("fit score (lower = closer)")
    bar.outline.set_linewidth(0.5)
    ax_a.legend(frameon=False, loc="upper left", bbox_to_anchor=(0, 1.22), ncol=3,
                handletextpad=0.2, columnspacing=0.8)

    ecdf(ax_b, ref_ages, TARGET_COLOR, f"{target} (n = {len(ref_ages)})")
    ecdf(ax_b, best_ages, BEST_COLOR, f"best fit (n = {len(best_ages)})")
    for ages, color, y0 in ((ref_ages, TARGET_COLOR, -0.05), (best_ages, BEST_COLOR, -0.11)):
        ax_b.plot(ages, np.full(len(ages), y0), "|", color=color, ms=4, mew=0.5, alpha=0.6)
    xmax = max([a.max() for a in (ref_ages, best_ages) if len(a)] + [0.01]) * 1.03
    ax_b.set_xlim(0, xmax)
    ax_b.set_ylim(-0.15, 1.02)
    ax_b.set_yticks([0, 0.25, 0.5, 0.75, 1])
    ax_b.set_xlabel("p-distance between the two LTRs")
    ax_b.set_ylabel("cumulative fraction of LTR-RTs")
    ax_b.legend(frameon=False, loc="lower right", bbox_to_anchor=(1, 0.08))
    age_axis(ax_b, args.mut_rate, args.gen_time)
    letter(fig, ax_a, "A")
    letter(fig, ax_b, "B")
    save(fig, args.output)

    print(f"best fit: insertion rate {sci(best['insertion_rate'])}, deletion rate "
          f"{sci(best['deletion_rate'])} per bp per generation; solo-LTR {best['solo_ratio']}%; "
          f"length bias {best['length_bias']}")
    print(f"{'':12s}{target:>14s}{'best fit':>14s}")
    for label, ref, exp in (("LTR-RTs", "ref_ltr_rt_count", "exp_ltr_rt_count"),
                            ("LTR-RT bp", "ref_cumulative_length", "exp_cumulative_length"),
                            ("genome bp", "ref_genome_size", "exp_genome_size")):
        print(f"{label:12s}{int(float(best[ref])):>14,d}{int(float(best[exp])):>14,d}")
    for r in sorted(yours, key=lambda r: r["Composite"]):
        rank = 1 + int((score < r["Composite"]).sum())
        print(f"your run (insertion {sci(r['insertion_rate'])}, deletion {sci(r['deletion_rate'])}): "
              f"score {r['Composite']:.4g}, would rank {rank} of {len(full) + 1} in the full search")
    print(f"wrote {args.output}")
    return 0


def build_parser():
    ap = argparse.ArgumentParser(prog="plots.py", description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)

    def add(name, help_, func):
        p = sub.add_parser(name, help=help_, description=help_)
        p.add_argument("-v", "--verbose", action="store_true", help="print per-table details")
        p.add_argument("--mut-rate", type=float, default=None,
                       help="substitutions per bp per generation; adds an age axis in million years")
        p.add_argument("--gen-time", type=float, default=1.0,
                       help="years per generation, for the age axis (default 1)")
        p.add_argument("-o", "--output", required=True, help="output image (.png or .pdf)")
        p.set_defaults(func=func)
        return p

    p = add("ages", "Every LTR-RT's age per species, and each species' age distribution.", cmd_ages)
    p.add_argument("--ltr-tables", required=True, nargs="+",
                   help="LTRquest <species>_depth0_clean_ltr.tsv tables, one per species")
    p = add("fit", "Fit map of the full search plus your runs; best fit vs target ages.", cmd_fit)
    p.add_argument("--composite", required=True, help="printe-score matrix of the full search")
    p.add_argument("--composite-label", default="full search",
                   help="name of those runs in the key (default: full search)")
    p.add_argument("--yours", help="printe-score matrix of your own runs (optional)")
    p.add_argument("--ref-tsv", required=True, help="LTRquest table of the target species")
    p.add_argument("--best-tsv", required=True, help="LTRquest table of the best-fitting run")
    return ap


def main(argv=None):
    args = build_parser().parse_args(argv)
    try:
        return args.func(args)
    except PlotError as e:
        print(f"plots.py {args.cmd}: error: {e}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    sys.exit(main())
