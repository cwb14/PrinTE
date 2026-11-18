#!/usr/bin/env python3
"""Plots for the Arabidopsis tutorial, in the forms and style of the PrinTE paper's Fig. 7
(Nature Communications 2026). Runs inside the PrinTE image:

  ages  each species' LTR divergence (p-distance between an LTR-RT's two LTRs), one
        histogram per species on a shared axis, as Fig. 7b-d
  fit   the fit to the target species, as Fig. 7: the dated tree colored by genome size
        with the ancestor circled (a), the ancestor's LTR divergence (b), the score
        landscape over insertion and deletion rate (c), the target's LTR divergence
        against the best fit's (d), the best fit's settings with the best 5% of runs (e-h)

LTR divergence is read from the column named p_dist; a table without that header is refused.
"""
import argparse
import contextlib
import os
import re
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib import font_manager  # noqa: E402
from matplotlib.collections import LineCollection  # noqa: E402
from matplotlib.colors import hsv_to_rgb  # noqa: E402
from matplotlib.ticker import FormatStrFormatter, MaxNLocator, NullFormatter  # noqa: E402
from scipy.interpolate import griddata  # noqa: E402
from scipy.spatial import QhullError  # noqa: E402

# ---- the paper's style (ncomms_style.py, make_fig7.py) ---------------------------------
MM = 1 / 25.4                     # inches per mm
DPI = 300
FONTS = ("Arial", "Liberation Sans", "DejaVu Sans")   # the first one installed is used
FS_LETTER = 10.4                  # bold lower-case letters: 8 pt x 1.3, as published
FS_LABEL, FS_TICK, FS_LEGEND, FS_CBAR = 7.0, 6.0, 6.0, 6.0
FS_TITLE = 6.5                    # the target's name above the landscape
FS_TREE = 5.95                    # tree text: R pointsize 7 x cex 0.85
TARGET_COLOR = "#4477AA"          # Fig. 7's blue: the target, its ancestor, its best fit
OTHER_COLORS = ("#228833", "#AA3377", "#EE6677", "#CCBB44", "#66CCEE", "#BBBBBB")
REF_COLOR, STAR_COLOR = "#888888", "#FFD700"
DOT_S, DOT_FC, DOT_EC, DOT_LW = 2.5, "white", "#303030", 0.3   # swarm dots
SWARM_HALF = 0.30                 # widest swarm offset (bar width 0.7)
XLABEL = "LTR divergence (p-distance)"
XMAX = 0.25                       # the paper's common divergence axis
MATH_SCRIPT_SCALE = 0.84          # super/subscripts stay >= 5 pt under 6-pt ticks
LETTER_DY = 5.2 / 72              # letter baseline above its axes (inches)

# ---- the tree, as phytools contMap draws Fig. 7a (lengths in points) -------------------
CONTMAP_RES = 200                 # color steps over the tree height (contMap res)
TREE_LW, BAR_LW = 1.8, 1.5        # R lwd 2.4 and 2.0
CIRCLE_MS, CIRCLE_MEW = 4.1, 0.75  # ancestor circle: R pch 21, cex 1.3, lwd 1
TIP_DX, TIP_DY = 1.95, -1.05      # tip label start and baseline, from the tip
TIP_PITCH = 1.3 * FS_TREE         # least distance between tips: their labels never overlap
BAR_GAP = 11.8                    # lowest tip -> color bar
ABOVE_BAR, BELOW_BAR = 3.3, -6.2  # baselines of the words above and below the bar
LEGEND_TITLE = "Genome Size (Mb)"
BAR_UNIT = "million years"        # unit of the tree's branch lengths

# ---- `fit` page (inches): Fig. 7's panel sizes ----------------------------------------
FIG_W = 180 * MM
X_LEFT, X_RIGHT = 0.50, FIG_W - 0.05     # left edge of c; right edge of b and h
CB_PAD, CB_W, CB_TO_K2P, PAIR_GAP = 0.04, 0.06, 0.87, 0.56
PANEL_W = ((X_RIGHT - X_LEFT - PAIR_GAP) / 2 - (CB_PAD + CB_W + CB_TO_K2P)) / 2   # c and d
X_D = X_LEFT + PANEL_W + CB_PAD + CB_W + CB_TO_K2P
X_E = X_D + PANEL_W + PAIR_GAP           # left edge of b and e (Fig. 7's second pair)
Q_GAP = 0.48
Q_W = (X_RIGHT - X_E - 3 * Q_GAP) / 4
ROW_H, B_H = 1.45, 1.15                  # heights of c-h and of b (the top row: more for many tips)
TOP_PAD, ROW_GAP, BOTTOM_PAD = 0.22, 0.58, 0.42   # BOTTOM_PAD: more for a long target name
TREE_X0, TREE_X1 = 0.156, 3.05          # root, and the color bar's end at most
TIP_ABOVE_B = 3.0 / 72                   # top tip above b's top
LETTER_X = 0.03                          # letters a and c
DX_K2P, DX_Q = 0.40, 0.44                # letter left of b and d, of e-h

# ---- `ages` page (inches): Fig. 7b-d's panel sizes -----------------------------------
AGES_W, AGES_LEFT, AGES_RIGHT = 89 * MM, 0.47, 0.06
AGES_H, AGES_GAP, AGES_TOP, AGES_BOTTOM = 0.52, 0.17, 0.20, 0.36


class PlotError(Exception):
    """Bad input; the message is shown to the user."""


def log(msg):
    print(msg, file=sys.stderr)


# ---- style and output -------------------------------------------------------------------
def pick_font():
    """The first of FONTS installed. matplotlib's font list is a cache that the image and
    the host may share, so a font missing from it is also looked for among this system's
    font files and registered for this run only, in path order: with two copies of a font
    installed, every run then draws with the same one."""
    fm = font_manager.fontManager
    for name in FONTS:
        key = name.lower().replace(" ", "")
        if not any(f.name == name and os.path.isfile(f.fname) for f in fm.ttflist):
            for path in sorted(font_manager.findSystemFonts()):
                stem = Path(path).name.lower().replace(" ", "")
                if stem.startswith(key) and "narrow" not in stem:
                    with contextlib.suppress(OSError, RuntimeError, ValueError):
                        fm.addfont(path)
        if any(f.name == name and os.path.isfile(f.fname) for f in fm.ttflist):
            return name
    return FONTS[-1]  # DejaVu Sans ships with matplotlib


def setup_style():
    """ncomms_style.use(): 7-pt labels, 6-pt ticks and legends, 0.6-pt axes, no top or
    right spines, TrueType text, one font for text and math. Returns the font."""
    font = pick_font()
    plt.rcParams.update({
        "font.family": "sans-serif", "font.sans-serif": [font],
        "mathtext.fontset": "custom", "mathtext.rm": font, "mathtext.it": f"{font}:italic",
        "mathtext.bf": f"{font}:bold", "mathtext.sf": font, "mathtext.cal": font,
        "mathtext.default": "regular",
        "pdf.fonttype": 42, "ps.fonttype": 42, "svg.fonttype": "none",
        "font.size": 7, "axes.titlesize": 7, "axes.labelsize": 7,
        "xtick.labelsize": 6, "ytick.labelsize": 6,
        "legend.fontsize": 6, "legend.title_fontsize": 6,
        "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6,
        "xtick.minor.width": 0.4, "ytick.minor.width": 0.4,
        "xtick.major.size": 2.5, "ytick.major.size": 2.5,
        "lines.linewidth": 1.0, "lines.markersize": 3, "patch.linewidth": 0.5,
        "legend.frameon": False, "axes.spines.top": False, "axes.spines.right": False,
        "figure.dpi": 150,
    })
    # The paper's two mathtext tweaks touch matplotlib's private API: only where it exists.
    try:
        import matplotlib._mathtext as mathtext
    except ImportError:
        return font
    if hasattr(mathtext, "SHRINK_FACTOR"):
        mathtext.SHRINK_FACTOR = MATH_SCRIPT_SCALE
    if hasattr(getattr(mathtext, "TruetypeFonts", None), "get_xheight"):
        def get_xheight(self, fontname, fontsize, dpi):  # the drawn 'x', not the font table
            return self.get_metrics(fontname, plt.rcParams["mathtext.default"], "x",
                                    fontsize, dpi).iceberg
        mathtext.TruetypeFonts.get_xheight = get_xheight
    return font


def add_axes_in(fig, x0, y0, w, h):
    """Axes from inch coordinates (origin bottom-left)."""
    fw, fh = fig.get_size_inches()
    return fig.add_axes([x0 / fw, y0 / fh, w / fw, h / fh])


def panel_letter(fig, x_in, top_in, letter):
    """Bold lower-case letter at x_in, its baseline LETTER_DY above top_in."""
    fw, fh = fig.get_size_inches()
    fig.text(x_in / fw, (top_in + LETTER_DY) / fh, letter, fontsize=FS_LETTER,
             fontweight="bold", ha="left", va="baseline")


def align_ylabels(fig, axes):
    """Line up the y labels of axes stacked in one column at the leftmost one
    (fig.align_ylabels skips axes not made by subplots)."""
    fig.canvas.draw()
    x = min(ax.yaxis.label.get_position()[0] for ax in axes)
    for ax in axes:
        box = ax.get_window_extent()
        ax.yaxis.set_label_coords((x - box.x0) / box.width, 0.5)


def ylabel_within_axes(ax):
    """Keep the y label centered on its axes, as in the paper, unless a wider fallback font
    makes it taller than the axes: then lower it so it clears the panel letter above."""
    renderer = ax.figure.canvas.get_renderer()
    box = ax.get_window_extent(renderer)
    over = ax.yaxis.label.get_window_extent(renderer).y1 - box.y1
    if over > 0:
        ax.yaxis.label.set_y(0.5 - over / box.height)


def save(fig, out):
    """Write the figure under a temporary name, then rename it, so a half-written
    image never sits under the final name."""
    out = Path(out)
    fmt = out.suffix.lstrip(".").lower() or "png"
    if fmt not in fig.canvas.get_supported_filetypes():
        plt.close(fig)
        raise PlotError(f"{out}: unknown image type '.{fmt}' (use .png or .pdf)")
    tmp = out.with_name(out.name + ".tmp")
    try:
        fig.savefig(tmp, format=fmt, dpi=DPI)
        os.replace(tmp, out)
    except OSError as e:
        raise PlotError(f"cannot write {out}: {e.strerror}") from None
    finally:
        plt.close(fig)
        tmp.unlink(missing_ok=True)


def sci(x):
    """1e-09 -> 1e-9"""
    return re.sub(r"e([+-])0*(\d)", lambda m: "e" + m.group(1).replace("+", "") + m.group(2), f"{x:g}")


# ---- tables -----------------------------------------------------------------------------
def species_name(path):
    """Atha_depth0_clean_ltr.tsv -> Atha"""
    return re.sub(r"(_depth0_clean_ltr)?\.tsv$", "", Path(path).name)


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


def read_table(path, need, what):
    """A tab-separated table with a header holding the columns `need`."""
    try:
        df = pd.read_csv(path, sep="\t")
    except OSError as e:
        raise PlotError(f"cannot read {path}: {e.strerror}") from None
    except (pd.errors.ParserError, pd.errors.EmptyDataError, UnicodeDecodeError) as e:
        raise PlotError(f"{path}: not a tab-separated table ({e})") from None
    missing = [c for c in need if c not in df.columns]
    if missing:
        raise PlotError(f"{path}: not {what} (no column {', '.join(missing)})")
    return df


Q_PARAMS = ("insertion_rate", "deletion_rate", "solo_ratio", "length_bias")


def read_composite(path):
    """A printe-score table; Composite is the score (lower = closer)."""
    df = read_table(path, (*Q_PARAMS, "exp_genome_size", "Composite"), "a printe-score table")
    for c in (*Q_PARAMS, "exp_genome_size", "Composite"):
        df[c] = pd.to_numeric(df[c], errors="coerce")
    return df


def best_fit(df):
    """The lowest Composite among scored runs. printe-score gives a run without an LTR-RT
    table exp_genome_size 0 and an imputed score (the worst): such a run is not scored."""
    if df.empty:
        raise PlotError("the score table holds no runs, so there is no best fit")
    scored = df[(df.exp_genome_size > 0) & df.Composite.notna()]
    if scored.empty:
        raise PlotError("no run was scored (exp_genome_size is 0 in every row: no run had an "
                        "LTR-RT table, so every score is imputed), so there is no best fit")
    return scored.loc[scored.Composite.idxmin()]


# ---- the tree (Fig. 7a) -------------------------------------------------------------------
class Node:
    def __init__(self, parent=None):
        self.parent, self.children = parent, []
        self.name, self.length, self.x, self.y = "", None, 0.0, 0.0
        if parent is not None:
            parent.children.append(self)

    def preorder(self):
        """This node and all below it, each node before its children, in Newick order."""
        out, stack = [], [self]
        while stack:
            node = stack.pop()
            out.append(node)
            stack.extend(reversed(node.children))
        return out

    def tips(self):
        return [n for n in self.preorder() if not n.children]


def parse_newick(text):
    """A Newick tree: labels, branch lengths, nested parentheses, ':0;' on the root. Sets each
    node's x (distance from the root) and y as phytools draws it: tips at 1..n in Newick
    order, the first at the bottom; a node midway between its outer children."""
    tokens = re.findall(r"[(),;]|:[^(),;]*|[^(),;:]+", "".join(text.split()))
    if tokens.count(";") != 1 or tokens[-1] != ";":
        raise PlotError("not a Newick tree (it must end in one ';')")
    root = node = Node()
    for tok in tokens[:-1]:
        if tok == "(":                       # the node's first child
            node = Node(node)
        elif tok in ",)" and node.parent is None:
            raise PlotError(f"Newick: unbalanced parentheses (a '{tok}' outside them)")
        elif tok == ",":                     # the next child of the same parent
            node = Node(node.parent)
        elif tok == ")":
            node = node.parent
        elif tok[0] == ":":
            try:
                node.length = float(tok[1:])
            except ValueError:
                raise PlotError(f"Newick: branch length '{tok[1:]}' is not a number") from None
        else:
            node.name = tok
    if node is not root:
        raise PlotError("Newick: unbalanced parentheses (a '(' never closed)")
    tips = root.tips()
    names = [t.name for t in tips]
    if len(tips) < 2 or not all(names):
        raise PlotError("Newick: the tree needs two or more tips, each with a label")
    if len(set(names)) < len(names):
        raise PlotError("Newick: tip labels must be unique")
    for node in root.preorder()[1:]:
        if node.length is None:
            raise PlotError("Newick: every branch needs a length (a dated tree)")
        node.x = node.parent.x + node.length
    if max(t.x for t in tips) <= 0:
        raise PlotError("Newick: the tree has no length")
    for i, tip in enumerate(tips, 1):
        tip.y = float(i)
    for node in reversed(root.preorder()):
        if node.children:
            node.y = (node.children[0].y + node.children[-1].y) / 2
    return root


def mrca(root, names):
    """The most recent common ancestor of the tips `names`."""
    tips = {t.name: t for t in root.tips()}
    missing = [n for n in names if n not in tips]
    if missing:
        raise PlotError(f"tip(s) {', '.join(missing)} not in the tree (tips: {', '.join(tips)})")
    node = tips[names[0]]
    while not set(names) <= {t.name for t in node.tips()}:
        node = node.parent
    return node


def listed_tips(node):
    """The tips under node in the order phytools getDescendants lists them (a node's
    children, then each inner child's descendants); Step 4 names a node by the first two."""
    out, stack = [], [node]
    while stack:
        n = stack.pop()
        out.extend(n.children)
        stack.extend(reversed([c for c in n.children if c.children]))
    return [n.name for n in out if not n.children]


def tip_sizes(root, fai_dir):
    """Genome size (bp) of each tip: column 2 of <fai_dir>/<tip>.fa.fai, summed."""
    sizes = {}
    for tip in root.tips():
        path = Path(fai_dir) / f"{tip.name}.fa.fai"
        try:
            with open(path) as f:
                sizes[tip] = float(sum(int(line.split("\t")[1]) for line in f if line.strip()))
        except OSError as e:
            raise PlotError(f"cannot read {path}, the genome index of tip {tip.name}: {e.strerror}") from None
        except (IndexError, ValueError):
            raise PlotError(f"{path}: not a FASTA index (.fai)") from None
    return sizes


def node_sizes(root, path):
    """bp_est of every internal node, from Step 4's ancestral_genome_sizes.tsv. Its node
    column numbers the nodes as R does (tips 1..n in Newick order, then internal nodes in
    preorder) and representative_tips names each node's first two tips (listed_tips); a
    row must fit this tree on both counts."""
    df = read_table(path, ("node", "representative_tips", "bp_est"),
                    "an ancestral_genome_sizes.tsv table")
    n_tips = len(root.tips())
    internal = [n for n in root.preorder() if n.children]
    sizes = {}
    for _, row in df.iterrows():
        try:
            k = int(row["node"]) - n_tips - 1
        except (TypeError, ValueError):
            raise PlotError(f"{path}: node '{row['node']}' is not a node number") from None
        bp = pd.to_numeric(row["bp_est"], errors="coerce")
        if not np.isfinite(bp) or bp <= 0:
            raise PlotError(f"{path}: node {row['node']}: bp_est '{row['bp_est']}' is not a "
                            "size above 0")
        node = internal[k] if 0 <= k < len(internal) else None
        tips = [t.strip() for t in str(row["representative_tips"]).strip("()").split(",")]
        if node is None or tips != listed_tips(node)[:2]:
            raise PlotError(f"{path}: node {row['node']} {row['representative_tips']} is not a "
                            "node of this tree; was the table made from it?")
        sizes[node] = float(bp)
    missing = [n for n in internal if n not in sizes]
    if missing:
        raise PlotError(f"{path}: no size for the node(s) above " + "; ".join(
            ", ".join(listed_tips(n)) for n in missing))
    return sizes


def rainbow(n=1001, start=0.0, end=0.7):
    """R's rainbow(n, start, end), contMap's palette: hue start -> end at full saturation
    and value, so the smallest value is red and the largest blue."""
    return hsv_to_rgb(np.column_stack([np.linspace(start, end, n), np.ones(n), np.ones(n)]))


def bar_length(height):
    """The color bar's length, as Step 4's tree gives it: the tree height rounded to a whole
    number, or for a tree under 1 tall to one significant digit (0.34 -> 0.3). A whole
    number comes back as an int, so it prints without a decimal point."""
    n = round(height) if height >= 1 else float(f"{height:.1g}")
    return int(n) if n == round(n) else n


def draw_tree(ax, root, values, ancestor):
    """phytools contMap (Fig. 7a) in ax: each branch colored from its parent's value to its
    own, each vertical connector in the parent's color, the color bar N long under the
    lowest tip, and the ancestor circled. Returns N (bar_length)."""
    palette = rainbow()
    lo, hi = min(values.values()), max(values.values())

    def color(v):
        return palette[int(round((v - lo) / (hi - lo) * (len(palette) - 1)))] if hi > lo else palette[0]

    tips = root.tips()
    height = max(t.x for t in tips)
    n_bar = bar_length(height)
    steps = np.linspace(0, height, CONTMAP_RES + 1)
    segments, colors = [], []
    for node in root.preorder()[1:]:
        t0, t1, v0, v1 = node.parent.x, node.x, values[node.parent], values[node]
        if t1 <= t0:
            continue
        cuts = [t0, *steps[(steps > t0) & (steps < t1)], t1]
        for a, b in zip(cuts[:-1], cuts[1:]):
            segments.append([(a, node.y), (b, node.y)])
            colors.append(color(v0 + (v1 - v0) * ((a + b) / 2 - t0) / (t1 - t0)))
    for node in root.preorder():
        if node.children:
            segments.append([(node.x, node.children[0].y), (node.x, node.children[-1].y)])
            colors.append(color(values[node]))
    ax.add_collection(LineCollection(segments, colors=colors, linewidths=TREE_LW,
                                     capstyle="projecting", clip_on=False))
    for tip in tips:
        ax.annotate(tip.name, (tip.x, tip.y), xytext=(TIP_DX, TIP_DY), textcoords="offset points",
                    ha="left", va="baseline", fontsize=FS_TREE, fontstyle="italic",
                    annotation_clip=False)
    ax.plot([ancestor.x], [ancestor.y], marker="o", ms=CIRCLE_MS, mfc=TARGET_COLOR,
            mec="black", mew=CIRCLE_MEW, zorder=5, clip_on=False)

    # the axes run from the color bar (bottom) to the top tip; the bar sits BAR_GAP below y = 1
    height_pt = ax.get_position().height * ax.figure.get_size_inches()[1] * 72
    bar_y = 1 - BAR_GAP / ((height_pt - BAR_GAP) / (len(tips) - 1))
    ax.set_ylim(bar_y, len(tips))
    ax.set_xlim(0, max(height, n_bar))
    ax.set_axis_off()
    xs = np.linspace(0, n_bar, len(palette) + 1)
    ax.add_collection(LineCollection([[(a, bar_y), (b, bar_y)] for a, b in zip(xs[:-1], xs[1:])],
                                     colors=palette, linewidths=BAR_LW, capstyle="projecting",
                                     clip_on=False))
    words = ((n_bar / 2, ABOVE_BAR, LEGEND_TITLE), (0, ABOVE_BAR, f"{int(round(lo / 1e6)):,}"),
             (n_bar, ABOVE_BAR, f"{int(round(hi / 1e6)):,}"),
             (n_bar / 2, BELOW_BAR, f"Bar length = {n_bar} {BAR_UNIT}"))
    for x, dy, text in words:
        ax.annotate(text, (x, bar_y), xytext=(0, dy), textcoords="offset points", ha="center",
                    va="baseline", fontsize=FS_TREE, annotation_clip=False)
    return n_bar


# ---- divergence histograms (Fig. 7b-d, f) -------------------------------------------
def fd_bin_count(data, xmin, xmax):
    """Tightened Freedman-Diaconis bin count, clamped to [20, 200]."""
    n = data.size
    if n < 2:
        return 20
    q75, q25 = np.percentile(data, [75, 25])
    iqr = q75 - q25
    span = xmax - xmin
    if span <= 0:
        return 20
    if iqr > 0:
        nb = max(1, int(np.ceil(span / (1.0 * iqr * n ** (-1.0 / 3.0)))))
    else:
        nb = max(1, int(np.ceil(1.0 + np.log2(n))))
    return max(20, min(nb, 200))


def read_ancestor_bins(path, tip_names):
    """Step 4's reconstructed LTR divergence histogram of the node above `tip_names`: its
    bin_count rows, counts rounded and negatives set to 0. Returns starts, ends, counts."""
    df = read_table(path, ("stat_type", "descendant_tips", "bin_start", "bin_end", "est"),
                    "an ancestral_summary_bins.tsv table")
    rows = df[(df.stat_type == "bin_count") & df.descendant_tips.map(
        lambda s: {t.strip() for t in str(s).split(";")} == set(tip_names))]
    if rows.empty:
        raise PlotError(f"{path}: no bin_count rows for the ancestor of {', '.join(sorted(tip_names))}")
    values = rows[["bin_start", "bin_end", "est"]].apply(pd.to_numeric, errors="coerce").to_numpy(float)
    if not np.isfinite(values).all():
        raise PlotError(f"{path}: a bin_start, bin_end or est of the ancestor's bin_count rows "
                        "is not a number")
    starts, ends, est = values[np.argsort(values[:, 0], kind="stable")].T
    return starts, ends, np.maximum(np.round(est), 0)


def merge_zero_bins(starts, ends, counts):
    """Fold each zero-width bin (start == end: copies whose two LTRs are identical) into the
    next bin (or the last), so its copies show; the total count is kept."""
    keep = ends > starts
    if not keep.any():
        raise PlotError("the ancestor's divergence histogram has no bin of nonzero width")
    into = np.minimum(np.cumsum(keep) - keep, keep.sum() - 1)   # each bin's place among those kept
    merged_starts = starts[keep].copy()
    np.minimum.at(merged_starts, into, starts)
    return merged_starts, ends[keep], np.bincount(into, weights=counts, minlength=keep.sum())


def histogram_axes(ax, show_x):
    """Fig. 7b-d's axes: Count, three y ticks, x label only on the bottom panel."""
    if show_x:
        ax.set_xlabel(XLABEL, fontsize=FS_LABEL)
    else:
        ax.tick_params(axis="x", labelbottom=False)
    ax.set_ylabel("Count", fontsize=FS_LABEL, labelpad=2)
    ax.yaxis.set_major_locator(MaxNLocator(nbins=3))
    ax.tick_params(labelsize=FS_TICK)
    ax.legend(fontsize=FS_LEGEND, loc="upper right", handlelength=1.0,
              borderpad=0.1, borderaxespad=0.1)


def plot_k2p_bins(ax, starts, ends, counts, color, label, xmax, show_x):
    """Pre-binned divergence histogram (Fig. 7b-d)."""
    edges = np.concatenate([starts, [ends[-1]]])
    x_lo = float(starts.min())
    pad = 0.02 * (xmax - x_lo)
    ax.hist(0.5 * (starts + ends), bins=edges, weights=counts, alpha=0.55,
            color=color, edgecolor="white", linewidth=0.2, label=label)
    ax.set_xlim(min(x_lo - pad, -pad), xmax + pad)
    histogram_axes(ax, show_x)


def plot_k2p_counts(ax, ref, sim, sim_color, xmax):
    """Reference vs simulated divergence histogram, raw counts (Fig. 7f)."""
    all_vals = np.concatenate([ref, sim])
    x_lo = float(all_vals.min()) if all_vals.size else 0.0
    x_hi = max(float(xmax), x_lo + 1e-6)
    pad = 0.02 * (x_hi - x_lo)
    lo, hi = min(x_lo - pad, -pad), x_hi + pad
    nb = fd_bin_count(all_vals, lo, hi)
    ax.hist(ref, bins=nb, range=(lo, hi), alpha=0.55, color=REF_COLOR, linewidth=0,
            label="Reference")
    ax.hist(sim, bins=nb, range=(lo, hi), alpha=0.55, color=sim_color, linewidth=0,
            label="Simulated")
    ax.set_xlim(lo, hi)
    ax.set_xlabel(XLABEL, fontsize=FS_LABEL)
    ax.set_ylabel("Count", fontsize=FS_LABEL, labelpad=2)
    ax.tick_params(labelsize=FS_TICK)
    ax.legend(fontsize=FS_LEGEND, loc="upper right", handlelength=1.0,
              borderpad=0.1, borderaxespad=0.1)


# ---- the score landscape (Fig. 7e) ------------------------------------------------------
def plot_contour(ax, df, best, top, zoom_decades=2.0, ceiling_pct=50.0,
                 levels=18, grid_res=180, log_eps=1e-300):
    """Composite landscape over log10(insertion) x log10(deletion), interpolated over every
    row (runs not scored carry their imputed score, the worst). The view: zoom_decades
    around the best fit, widened to every best-5% run, clipped to the data. Returns the
    contour set and the window; PlotError with fewer than 3 scored runs (as Step 10's fit
    maps) or if the rows cannot span a landscape."""
    scored = int(((df.exp_genome_size > 0) & df.Composite.notna()).sum())
    if scored < 3:
        raise PlotError(f"{scored} scored run(s) (exp_genome_size > 0), too few for a landscape (3 needed)")
    df = df.loc[(df.insertion_rate > 0) & (df.deletion_rate > 0) & df.Composite.notna()]
    if len(df) < 3:
        raise PlotError(f"{len(df)} run(s) with both rates > 0, too few for a landscape")
    x_full = np.log10(np.maximum(df.insertion_rate.to_numpy(float), log_eps))
    y_full = np.log10(np.maximum(df.deletion_rate.to_numpy(float), log_eps))
    z_full = df.Composite.to_numpy(float)
    bx = np.log10(max(float(best["insertion_rate"]), log_eps))
    by = np.log10(max(float(best["deletion_rate"]), log_eps))
    top = top.loc[(top.insertion_rate > 0) & (top.deletion_rate > 0)]
    tx = np.r_[bx, np.log10(top.insertion_rate.to_numpy(float))]
    ty = np.r_[by, np.log10(top.deletion_rate.to_numpy(float))]
    x_lo = max(x_full.min(), min(bx - zoom_decades, tx.min()))
    x_hi = min(x_full.max(), max(bx + zoom_decades, tx.max()))
    y_lo = max(y_full.min(), min(by - zoom_decades, ty.min()))
    y_hi = min(y_full.max(), max(by + zoom_decades, ty.max()))
    if x_hi <= x_lo or y_hi <= y_lo:
        raise PlotError("the runs span a single insertion or deletion rate, so no landscape")
    Xi, Yi = np.meshgrid(np.linspace(x_lo, x_hi, grid_res), np.linspace(y_lo, y_hi, grid_res))
    pts = np.column_stack((x_full, y_full))
    try:
        Zi = griddata(pts, z_full, (Xi, Yi), method="linear")
    except (QhullError, ValueError):
        raise PlotError("the runs lie on one line in the rate plane, so no landscape") from None
    nan = np.isnan(Zi)
    if nan.any():
        Zi[nan] = griddata(pts, z_full, (Xi[nan], Yi[nan]), method="nearest")
    z_min, z_max = float(np.nanmin(Zi)), float(np.nanmax(Zi))
    if z_min == z_max:
        z_max = z_min + 1e-6
    if ceiling_pct and 0 < ceiling_pct < 100:
        z_top = max(min(float(np.percentile(z_full, ceiling_pct)), z_max), z_min + 1e-6)
    else:
        z_top = z_max
    Zi = np.minimum(Zi, z_top)
    cf = ax.contourf(Xi, Yi, Zi, levels=np.linspace(z_min, z_top, levels), cmap="viridis_r")
    if x_lo <= bx <= x_hi and y_lo <= by <= y_hi:
        ax.plot(bx, by, marker="*", markersize=8, markerfacecolor=STAR_COLOR,
                markeredgecolor="black", markeredgewidth=0.5, zorder=10, clip_on=False)
    ax.set_xlim(x_lo, x_hi)
    ax.set_ylim(y_lo, y_hi)
    ax.xaxis.set_major_locator(MaxNLocator(nbins=4))
    ax.set_xlabel(r"$\log_{10}$(insertion rate, bp$^{-1}$ gen$^{-1}$)", fontsize=FS_LABEL)
    ax.set_ylabel(r"$\log_{10}$(deletion rate, bp$^{-1}$ gen$^{-1}$)", fontsize=FS_LABEL,
                  labelpad=2)
    ax.tick_params(labelsize=FS_TICK)
    ylabel_within_axes(ax)
    for s in ax.spines.values():          # filled field: keep the full frame
        s.set_visible(True)
    return cf, (x_lo, x_hi, y_lo, y_hi, z_min, z_top)


def contour_colorbar(fig, cf, cax):
    cb = fig.colorbar(cf, cax=cax)
    cb.set_label("Composite score", fontsize=FS_CBAR, labelpad=2)
    cb.ax.tick_params(labelsize=FS_CBAR, width=0.5, length=2)
    cb.locator = MaxNLocator(nbins=5)
    cb.formatter = FormatStrFormatter("%.2f")
    cb.update_ticks()
    cb.outline.set_linewidth(0.5)


# ---- the best fit's settings (Fig. 7m-p) ------------------------------------------------
Q_PARAM_LABELS = (r"Insertion rate (bp$^{-1}$ gen$^{-1}$)",
                  r"Deletion rate (bp$^{-1}$ gen$^{-1}$)", "Solo LTR rate (%)", "Length bias")
Q_PARAM_LOG = (True, True, False, False)
Q_TOP_PCT = 5.0
Q_TICK_LABEL = dict(fontsize=FS_TICK, rotation=45, ha="right", rotation_mode="anchor")   # Fig. 7m-p


def q_load_summary(df):
    """Fig. 7m-p's best-5% set: Composite <= its 5th percentile over all rows, then the runs
    not scored (exp_genome_size == 0: no LTR-RT table, score imputed) dropped."""
    df = df.dropna(subset=["Composite", *Q_PARAMS])
    if df.empty:
        raise PlotError("the score table has no complete row")
    threshold = float(df["Composite"].quantile(Q_TOP_PCT / 100.0))
    top = df[df["Composite"] <= threshold]
    top = top[top["exp_genome_size"].fillna(0) != 0]
    if top.empty:
        raise PlotError("none of the best 5% of runs was scored (exp_genome_size 0: score imputed)")
    return top


def swarm_offsets(ax, x0, values, seed):
    """Horizontal offsets (data units) for a beeswarm strip at x = x0.

    Greedy swarm in display space (marker diameter from DOT_S): each point,
    in value order, takes the offset closest to x0 that does not overlap an
    already placed point, within +/-SWARM_HALF. Points that cannot fit (dense
    ties) get a seeded uniform jitter inside the same band."""
    fig = ax.figure
    pt = 72.0 / fig.dpi
    vals = np.asarray(values, float)
    disp = ax.transData.transform(np.column_stack([np.full(vals.size, x0), vals]))
    y = disp[:, 1] * pt
    unit = (ax.transData.transform([[x0 + 1, vals[0]]])[0, 0] - disp[0, 0]) * pt
    d = np.sqrt(DOT_S) * 1.05                 # marker diameter (pt) + margin
    lim = SWARM_HALF * unit
    cands = [0.0]
    for k in range(1, int(lim / (d / 2)) + 1):
        cands += [k * d / 2, -k * d / 2]
    rng = np.random.default_rng(seed)
    placed_x, placed_y = [], []
    offs = np.zeros(vals.size)
    for i in np.argsort(y, kind="stable"):
        px, py = np.asarray(placed_x), np.asarray(placed_y)
        near = np.abs(py - y[i]) < d if py.size else np.zeros(0, bool)
        chosen = None
        for c in cands:
            if not near.any() or np.all((px[near] - c) ** 2 + (py[near] - y[i]) ** 2 >= d * d):
                chosen = c
                break
        if chosen is None:
            chosen = rng.uniform(-lim, lim)
        offs[i] = chosen
        placed_x.append(chosen)
        placed_y.append(y[i])
    return offs / unit


def plot_panel_q(axes, label, best, top):
    """Fig. 7m-p for one target: a bar at the best fit, whiskers from the minimum to the
    maximum of the best-5% runs (top), every best-5% run a dot. Insertion and deletion
    rate share one log axis."""
    rates = top[["insertion_rate", "deletion_rate"]].to_numpy(float)
    best_rates = np.array([best["insertion_rate"], best["deletion_rate"]], float)
    shared_bottom = (rates[rates > 0].min() if (rates > 0).any()
                     else best_rates[best_rates > 0].min()) / 10.0
    shared_top = float(rates.max()) * 3.0
    err_kw = dict(ecolor="black", lw=0.6, capthick=0.6, zorder=4)
    for j, (ax, p, ylabel, logy) in enumerate(zip(axes, Q_PARAMS, Q_PARAM_LABELS, Q_PARAM_LOG)):
        # sorted, so overlapping dots stack the same way whatever the order of the table's rows
        # (printe-score writes them as its runs finish)
        h, vals = float(best[p]), np.sort(top[p].to_numpy(float))
        yerr = np.clip([[h - vals.min()], [vals.max() - h]], 0.0, None)
        if logy:
            ax.bar(0, h - shared_bottom, bottom=shared_bottom, color=TARGET_COLOR, edgecolor="black",
                   linewidth=0.4, width=0.7, yerr=yerr, capsize=2, error_kw=err_kw, zorder=2)
            ax.set_yscale("log")
            ax.set_ylim(shared_bottom, shared_top)
            ax.yaxis.set_minor_formatter(NullFormatter())   # decades only, as in the paper
        else:
            ax.bar(0, h, color=TARGET_COLOR, edgecolor="black", linewidth=0.4,
                   width=0.7, yerr=yerr, capsize=2, error_kw=err_kw, zorder=2)
            y_top = max(float(vals.max()), h)
            ax.set_ylim(0.0, y_top * 1.15 if y_top > 0 else 1.0)
        ax.set_xlim(-0.6, 0.6)
        ax.scatter(swarm_offsets(ax, 0, vals, seed=1000 + j), vals, s=DOT_S, facecolor=DOT_FC,
                   edgecolor=DOT_EC, linewidth=DOT_LW, zorder=5, clip_on=False)
        ax.set_xticks([0], [label], **Q_TICK_LABEL)
        ax.set_ylabel(ylabel, fontsize=FS_LABEL, labelpad=2)
        ax.tick_params(labelsize=FS_TICK)
        ax.grid(True, axis="y", linestyle=":", linewidth=0.4, alpha=0.5, zorder=0)
        ax.set_axisbelow(True)


# ---- ages --------------------------------------------------------------------------------
def cmd_ages(args):
    data = [(species_name(t), read_ages(t)) for t in args.ltr_tables]
    names = [n for n, _ in data]
    if args.target is not None and args.target not in names:
        raise PlotError(f"--target {args.target} is not one of the tables' species ({', '.join(names)})")
    if args.xmax <= 0:
        raise PlotError("--xmax must be above 0")
    others = iter(OTHER_COLORS * len(names))           # Fig. 7's Tol order, repeated if need be
    colors = [TARGET_COLOR if n == args.target else next(others) for n in names]
    pooled = np.concatenate([a for _, a in data])
    pad = 0.02 * args.xmax
    lo, hi = -pad, args.xmax + pad
    edges = np.linspace(lo, hi, fd_bin_count(pooled, lo, hi) + 1)

    n = len(data)
    fig_h = AGES_TOP + n * AGES_H + (n - 1) * AGES_GAP + AGES_BOTTOM
    fig = plt.figure(figsize=(AGES_W, fig_h))
    axes = []
    for i, ((name, ages), color) in enumerate(zip(data, colors)):
        top = fig_h - AGES_TOP - i * (AGES_H + AGES_GAP)
        ax = add_axes_in(fig, AGES_LEFT, top - AGES_H, AGES_W - AGES_LEFT - AGES_RIGHT, AGES_H)
        ax.hist(ages, bins=edges, alpha=0.55, color=color, edgecolor="white",
                linewidth=0.2, label=name)
        ax.set_xlim(lo, hi)
        histogram_axes(ax, show_x=(i == n - 1))
        axes.append(ax)
        if i < 26:                                        # a species past the 26th: no letter
            panel_letter(fig, AGES_LEFT - DX_K2P, top, "abcdefghijklmnopqrstuvwxyz"[i])
        if args.verbose:
            log(f"{name}: {len(ages)} LTR-RTs, {int((ages > args.xmax).sum())} beyond {args.xmax:g}")
    align_ylabels(fig, axes)
    if args.verbose:
        log(f"{len(edges) - 1} bins of width {edges[1] - edges[0]:.5f} from {lo:g} to {hi:g}")
    save(fig, args.output)
    print(f"wrote {args.output}: {', '.join(f'{n} {len(a)}' for n, a in data)} LTR-RTs")
    return 0


# ---- fit -----------------------------------------------------------------------------------
def load_fit(args):
    """Everything `fit` draws, read and checked before any drawing."""
    try:
        text = Path(args.tree).read_text()
    except OSError as e:
        raise PlotError(f"cannot read {args.tree}: {e.strerror}") from None
    root = parse_newick(text)
    if len(set(args.ancestor)) != 2:
        raise PlotError("--ancestor needs two different tips")
    ancestor = mrca(root, args.ancestor)
    if args.target not in {t.name for t in root.tips()}:
        raise PlotError(f"--target {args.target} is not a tip of the tree")
    values = {**tip_sizes(root, args.fai_dir), **node_sizes(root, args.sizes)}
    raw = read_ancestor_bins(args.bins, [t.name for t in ancestor.tips()])
    df = read_composite(args.composite)
    best = best_fit(df)
    return dict(root=root, ancestor=ancestor, values=values, raw_bins=raw,
                bins=merge_zero_bins(*raw), df=df, best=best, top=q_load_summary(df),
                counts=best_counts(best, args.composite),
                ref=read_ages(args.ref_tsv), sim=read_ages(args.best_tsv))


COUNT_ROWS = (("LTR-RTs", "ref_ltr_rt_count", "exp_ltr_rt_count"),
              ("LTR-RT bp", "ref_cumulative_length", "exp_cumulative_length"),
              ("genome bp", "ref_genome_size", "exp_genome_size"))


def best_counts(best, path):
    """The printed table: the target's and the best fit's LTR-RT count, LTR-RT bp and genome
    size, for each pair of columns the score table has."""
    rows = []
    for label, ref, exp in COUNT_ROWS:
        if ref in best.index and exp in best.index:
            values = [pd.to_numeric(best[c], errors="coerce") for c in (ref, exp)]
            if not np.isfinite(values).all():
                raise PlotError(f"{path}: the best fit's {ref} or {exp} is not a number")
            rows.append((label, *map(int, values)))
    return rows


def text_size(fig, text, **kw):
    """Width and height (inches) of text as it would be drawn."""
    t = fig.text(0, 0, text, **kw)
    box = t.get_window_extent(renderer=fig.canvas.get_renderer())
    t.remove()
    return box.width / fig.dpi, box.height / fig.dpi


def fit_figure(d, target, xmax):
    """Fig. 7's design for one target. Top: the tree (a) and the ancestor's divergence (b);
    below: the landscape (c), the target against the best fit (d), the settings (e-h).
    Returns the figure and what was drawn, for -v."""
    fig = plt.figure(figsize=(FIG_W, 1.0))          # its height is set once the text is measured
    tips = d["root"].tips()
    # The top row grows with the tips so that their labels never overlap; the bottom margin
    # holds the target's name, which e-h write at 45 degrees below their axes
    top_h = max(B_H, (BAR_GAP + (len(tips) - 1) * TIP_PITCH) / 72 - TIP_ABOVE_B)
    drop = text_size(fig, target, **Q_TICK_LABEL, va="top")[1]
    tick = plt.rcParams["xtick.major.size"] + plt.rcParams["xtick.major.pad"]
    row_y0 = max(BOTTOM_PAD, drop + (tick + 3) / 72)
    fig_h = TOP_PAD + top_h + ROW_GAP + ROW_H + row_y0
    fig.set_size_inches(FIG_W, fig_h)
    b_top = fig_h - TOP_PAD
    row_top = row_y0 + ROW_H
    shown = {}

    # a: the tree from its top tip down to the color bar, level with b's x axis (lower when
    # many tips need room); the tip labels end before b's letter
    labels = max(text_size(fig, t.name, fontsize=FS_TREE, fontstyle="italic")[0] for t in tips)
    tree_x1 = max(min(TREE_X1, X_E - DX_K2P - 0.10 - labels - TIP_DX / 72), TREE_X0 + 1.0)
    ax_a = add_axes_in(fig, TREE_X0, b_top - top_h, tree_x1 - TREE_X0, top_h + TIP_ABOVE_B)
    shown["bar"] = draw_tree(ax_a, d["root"], d["values"], d["ancestor"])
    panel_letter(fig, LETTER_X, b_top, "a")

    # b: the ancestor's LTR divergence, above e-h
    ax_b = add_axes_in(fig, X_E, b_top - B_H, X_RIGHT - X_E, B_H)
    plot_k2p_bins(ax_b, *d["bins"], TARGET_COLOR, "Ancestor", xmax, show_x=True)
    panel_letter(fig, X_E - DX_K2P, b_top, "b")

    # c: the landscape, its color bar and the target's name
    ax_c = add_axes_in(fig, X_LEFT, row_y0, PANEL_W, ROW_H)
    try:
        cf, shown["window"] = plot_contour(ax_c, d["df"], d["best"], d["top"])
    except PlotError as e:
        log(f"plots.py fit: no landscape (panel c left blank): {e}")
        ax_c.remove()
    else:
        contour_colorbar(fig, cf, add_axes_in(fig, X_LEFT + PANEL_W + CB_PAD, row_y0, CB_W, ROW_H))
        panel_letter(fig, LETTER_X, row_top, "c")
        fig.text(X_LEFT / FIG_W, (row_top + 5.9 / 72) / fig_h, target, fontsize=FS_TITLE,
                 fontstyle="italic", ha="left", va="baseline")

    # d: the target's LTR-RTs against the best fit's
    ax_d = add_axes_in(fig, X_D, row_y0, PANEL_W, ROW_H)
    plot_k2p_counts(ax_d, d["ref"], d["sim"], TARGET_COLOR, xmax)
    panel_letter(fig, X_D - DX_K2P, row_top, "d")

    # e-h: the best fit's settings, with the best-5% runs
    xs = [X_E + j * (Q_W + Q_GAP) for j in range(4)]
    plot_panel_q([add_axes_in(fig, x, row_y0, Q_W, ROW_H) for x in xs], target, d["best"], d["top"])
    for x, letter in zip(xs, "efgh"):
        panel_letter(fig, x - DX_Q, row_top, letter)
    return fig, shown


def cmd_fit(args):
    if args.xmax <= 0:
        raise PlotError("--xmax must be above 0")
    d = load_fit(args)
    yours = read_composite(args.yours) if args.yours else None   # printed, never drawn
    best, df, top = d["best"], d["df"], d["top"]
    fig, shown = fit_figure(d, args.target, args.xmax)
    save(fig, args.output)

    if args.verbose:
        log(f"font {plt.rcParams['font.sans-serif'][0]}; bar = {shown['bar']} {BAR_UNIT}")
        for node in d["root"].preorder():
            name = "(" + ", ".join(listed_tips(node)) + ")" if node.children else node.name
            log(f"  {name}: {d['values'][node]:,.0f} bp" + ("  <- ancestor" * (node is d["ancestor"])))
        raw, merged = d["raw_bins"][2], d["bins"][2]
        log(f"ancestor: {raw.sum():,.0f} LTR-RTs in {len(raw)} bins, {raw[0]:,.0f} in the first; "
            f"{len(merged)} bins drawn, the first holding {merged[0]:,.0f}")
        log(f"{len(df)} runs, {int((df.exp_genome_size == 0).sum())} not scored "
            "(no LTR-RT table, score imputed)")
        if "window" in shown:
            log("landscape: log10 insertion {:.2f} to {:.2f}, log10 deletion {:.2f} to {:.2f}; "
                "color {:.3f} to {:.3f}".format(*shown["window"]))
        log(f"best 5%: {len(top)} runs")
        for p in Q_PARAMS:
            log(f"  {p}: best {best[p]:g}, range {top[p].min():g} to {top[p].max():g}")
        for name, ages in ((args.target, d["ref"]), ("best fit", d["sim"])):
            log(f"{name}: {ages.size} LTR-RTs, {int((ages > args.xmax).sum())} beyond {args.xmax:g}")

    print(f"best fit: insertion rate {sci(best['insertion_rate'])}, deletion rate "
          f"{sci(best['deletion_rate'])} per bp per generation; solo-LTR {best['solo_ratio']:g}%; "
          f"length bias {best['length_bias']:g}")
    print(f"{'':12s}{args.target:>14s}{'best fit':>14s}")
    for label, ref, exp in d["counts"]:
        print(f"{label:12s}{ref:>14,d}{exp:>14,d}")
    if yours is not None:                 # rank = 1 + the scored runs of --composite below it
        scores = df.Composite[df.exp_genome_size > 0].to_numpy(float)
        for _, r in yours[yours.exp_genome_size > 0].sort_values("Composite", kind="stable").iterrows():
            rank = 1 + int((scores < r.Composite).sum())
            print(f"your run (insertion {sci(r.insertion_rate)}, deletion {sci(r.deletion_rate)}): "
                  f"score {r.Composite:.4g}, would rank {rank} of {len(scores) + 1} in the full search")
    print(f"wrote {args.output}")
    return 0


def build_parser():
    ap = argparse.ArgumentParser(prog="plots.py", description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)

    def add(name, help_, func):
        p = sub.add_parser(name, help=help_, description=help_)
        p.add_argument("--xmax", type=float, default=XMAX,
                       help=f"right end of the divergence axis (default {XMAX:g})")
        p.add_argument("-o", "--output", required=True, help="output image (.png or .pdf)")
        p.add_argument("-v", "--verbose", action="store_true", help="print what is drawn")
        p.set_defaults(func=func)
        return p

    p = add("ages", "LTR divergence histogram of each species, stacked on one axis.", cmd_ages)
    p.add_argument("--ltr-tables", required=True, nargs="+", metavar="TSV",
                   help="LTRquest <species>_depth0_clean_ltr.tsv tables, one per species")
    p.add_argument("--target", metavar="TIP", help="species drawn in blue (optional)")
    p = add("fit", "The fit to the target species, in the design of the paper's Fig. 7.", cmd_fit)
    p.add_argument("--tree", required=True, help="dated Newick tree (branch lengths in million years)")
    p.add_argument("--sizes", required=True,
                   help="Step 4's ancestral_genome_size.ancestral_genome_sizes.tsv")
    p.add_argument("--fai-dir", required=True, help="folder with <tip>.fa.fai of every tip")
    p.add_argument("--bins", required=True, help="Step 4's ancestral_summary_bins.tsv")
    p.add_argument("--ancestor", required=True, nargs=2, metavar="TIP",
                   help="two tips whose common ancestor the runs start from")
    p.add_argument("--target", required=True, metavar="TIP", help="the species fitted")
    p.add_argument("--composite", required=True, help="printe-score table of the runs")
    p.add_argument("--yours", metavar="TSV", help="printe-score table of your own runs; their "
                   "scores and ranks are printed, not drawn (optional)")
    p.add_argument("--ref-tsv", required=True, help="LTRquest table of the target species")
    p.add_argument("--best-tsv", required=True, help="LTRquest table of the best-fitting run")
    return ap


def main(argv=None):
    args = build_parser().parse_args(argv)
    setup_style()
    try:
        return args.func(args)
    except PlotError as e:
        print(f"plots.py {args.cmd}: error: {e}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    sys.exit(main())
