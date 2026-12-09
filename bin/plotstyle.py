"""Shared figure style: one palette for every figure in the pipeline.
Target species use validated categorical slots 1-3; non-targets recede to greys."""
import matplotlib as mpl

TARGET_COLORS = {"V_parahaemolyticus": "#257de0", "V_vulnificus": "#f47230", "V_cholerae": "#00b894"}
ROLE_COLORS = {"near_neighbour": "#9c9c9c", "background": "#d6d6d6"}
# toxin markers inherit the colour of their host species
MARKER_HOST = {"ctxA": "V_cholerae", "tdh": "V_parahaemolyticus", "trh": "V_parahaemolyticus"}
SEQ_CMAP = "Blues"
TEXT, TEXT2 = "#191919", "#666666"


def apply_style():
    mpl.rcParams.update({
        "font.family": "DejaVu Sans", "font.size": 9, "axes.titlesize": 10.5,
        "axes.titleweight": "bold", "axes.labelcolor": TEXT2, "axes.edgecolor": "#bbbbbb",
        "axes.spines.top": False, "axes.spines.right": False, "axes.grid": False,
        "xtick.color": TEXT2, "ytick.color": TEXT2, "legend.frameon": False,
        "figure.facecolor": "white", "savefig.bbox": "tight", "savefig.facecolor": "white",
    })


def label_fmt(label):
    """V_parahaemolyticus -> V. parahaemolyticus ; Escherichia_coli -> E. coli"""
    g, _, s = label.partition("_")
    if not s:
        return label
    return f"{g[0]}. {s}" if len(g) > 1 else f"{g}. {s}"


def color_for(label, role=None):
    if label in TARGET_COLORS:
        return TARGET_COLORS[label]
    if label in MARKER_HOST:
        return TARGET_COLORS[MARKER_HOST[label]]
    return ROLE_COLORS.get(role or "near_neighbour", "#9c9c9c")
