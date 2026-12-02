"""
printe-grid map: where every run of a search ended, over insertion x deletion rate.

Reads the training_data.tsv that printe-grid harvest writes (one row per run: ins, del,
sr, k, genome_size, source, direction) and draws each run at its insertion and deletion
rate (log axes), coloured and shaped by its direction: too_large, hit (ended inside the
size band) or too_small. A filled mark is a run that finished; an open one was judged on
its last projection (source "projected"): stopped early, or not finished when harvested. The two other settings (solo-LTR %,
length bias) are not shown: runs at one point of the map can differ in them.
"""

import csv
import math
from pathlib import Path

# direction -> (legend label, colour, marker). Okabe-Ito colours (safe for colour-blind
# readers), and a shape per direction so print in grey still tells them apart.
STYLE = {
    "too_large": ("too large", "#D55E00", "^"),
    "hit": ("hit, in the size band", "#009E73", "o"),
    "too_small": ("too small", "#0072B2", "v"),
    "continuing": ("still running", "#999999", "X"),
}
NEEDED = ("ins", "del", "direction")


def read_runs(path) -> list[dict]:
    """The rows of a training_data.tsv with numeric, positive rates. Raises ValueError,
    in one line, for a table without the columns harvest writes."""
    path = Path(path)
    with open(path, newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        missing = [c for c in NEEDED if c not in (reader.fieldnames or [])]
        if missing:
            raise ValueError(
                f"{path} has no {', '.join(missing)} column(s); printe-grid map needs "
                f"{', '.join(NEEDED)}, as printe-grid harvest writes them to "
                "training_data.tsv in the search folder")
        runs, bad = [], 0
        for row in reader:
            try:
                ins, dele = float(row["ins"]), float(row["del"])
            except (TypeError, ValueError):
                bad += 1
                continue
            if not (ins > 0 and dele > 0 and math.isfinite(ins) and math.isfinite(dele)):
                bad += 1
                continue
            runs.append({"ins": ins, "del": dele, "direction": (row["direction"] or "").strip(),
                         "source": (row.get("source") or "").strip()})
    if bad:
        print(f"printe-grid map: skipped {bad} row(s) of {path} without two positive rates")
    return runs


def draw(runs: list[dict], output) -> dict:
    """Draw the map to output (PDF, SVG or PNG by its suffix); returns runs per direction."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D

    plt.rcParams.update({"font.size": 8, "axes.labelsize": 8, "legend.fontsize": 7,
                         "xtick.labelsize": 7, "ytick.labelsize": 7, "pdf.fonttype": 42,
                         "svg.fonttype": "none"})
    fig, ax = plt.subplots(figsize=(5.0, 3.4))
    counts = {}
    handles = []
    other = [d for d in sorted({r["direction"] for r in runs}) if d not in STYLE]
    for direction in [*STYLE, *other]:
        label, colour, marker = STYLE.get(direction, (direction or "unknown", "#000000", "s"))
        group = [r for r in runs if r["direction"] == direction]
        if not group:
            continue
        counts[direction] = len(group)
        for finished in (True, False):
            pts = [r for r in group if (r["source"] != "projected") == finished]
            if pts:
                # a thin white ring keeps overlapping filled marks apart
                ax.scatter([r["ins"] for r in pts], [r["del"] for r in pts], s=24,
                           marker=marker, zorder=3 if finished else 4,
                           linewidths=0.5 if finished else 1.0,
                           facecolors=colour if finished else "none",
                           edgecolors="white" if finished else colour)
        handles.append(Line2D([], [], linestyle="", marker=marker, markersize=6,
                              color=colour, label=f"{label} ({len(group)})"))
    if any(r["source"] == "projected" for r in runs):
        handles += [Line2D([], [], linestyle="", marker="o", markersize=6, color="#444444",
                           label="filled: finished"),
                    Line2D([], [], linestyle="", marker="o", markersize=6, color="#444444",
                           markerfacecolor="none", label="open: projected (stopped\nearly, or not finished)")]
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("Insertion rate (per bp per generation)")
    ax.set_ylabel("Deletion rate (per bp per generation)")
    ax.grid(True, which="major", color="#dddddd", linewidth=0.5, zorder=0)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    ax.legend(handles=handles, loc="upper left", bbox_to_anchor=(1.02, 1.0), frameon=False,
              borderaxespad=0, handletextpad=0.4)
    fig.tight_layout()
    fig.savefig(output, dpi=300)
    plt.close(fig)
    return counts


DESCRIPTION = ("Draw every harvested run at its insertion and deletion rate (log axes), coloured "
               "and shaped by its direction: too_large, hit (ended inside the size band) or "
               "too_small. Filled marks finished; open marks were judged on their last projection "
               "(stopped early, or not finished when harvested).")


def add_arguments(parser) -> None:
    """The options of printe-grid map (and python -m printe.grid.direction_map)."""
    parser.add_argument("--input", "-i", default="training_data.tsv",
                        help="Table printe-grid harvest wrote (default: training_data.tsv).")
    parser.add_argument("--output", "-o", default="direction_map.pdf",
                        help="Figure to write; PDF, SVG or PNG by its suffix "
                             "(default: direction_map.pdf).")


def run(args) -> None:
    """printe-grid map --input training_data.tsv --output direction_map.pdf"""
    source = Path(args.input)
    if not source.is_file():
        raise SystemExit(f"printe-grid map: error: there is no {source} here; run "
                         "printe-grid harvest in the search folder first, or pass --input")
    try:
        runs = read_runs(source)
    except ValueError as e:
        raise SystemExit(f"printe-grid map: error: {e}") from None
    if not runs:
        raise SystemExit(f"printe-grid map: error: {source} holds no runs to draw")
    counts = draw(runs, args.output)
    print(f"Wrote {args.output}: {len(runs)} runs, "
          + ", ".join(f"{n} {d}" for d, n in counts.items()))


def main(argv=None) -> None:
    import argparse
    parser = argparse.ArgumentParser(prog="printe-grid map", description=DESCRIPTION)
    add_arguments(parser)
    run(parser.parse_args(argv))


if __name__ == "__main__":
    main()
