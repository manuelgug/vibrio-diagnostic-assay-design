#!/usr/bin/env python3
"""Draw the workflow as a metro map -> docs/img/metro_map.{png,svg}"""
import os
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch

BLUE, ORANGE, AQUA, VIOLET, TEXT, TEXT2 = "#257de0", "#f47230", "#00b894", "#6a4ce2", "#191919", "#666666"
LW = 7
Y_TOX, Y_MAIN, Y_PHY, Y_MLST = 1.75, 0.0, -1.35, -2.55

fig, ax = plt.subplots(figsize=(17, 6.6))
ax.set_xlim(-1.0, 15.3); ax.set_ylim(-4.2, 3.4); ax.axis("off")


def line(x0, x1, y, c):
    ax.plot([x0, x1], [y, y], c=c, lw=LW, solid_capstyle="round", zorder=1)


def station(x, y, c=TEXT, r=0.13):
    ax.add_patch(plt.Circle((x, y), r, fc="white", ec=TEXT, lw=2, zorder=3))


def pill(x, y0, y1, w=0.34):
    ax.add_patch(FancyBboxPatch((x - w / 2, y0 - w / 2), w, (y1 - y0) + w, boxstyle=f"round,pad=0,rounding_size={w/2}",
                                fc="white", ec=TEXT, lw=2, zorder=3))


def label(x, y, title, tool, where="above"):
    if where == "above":
        ax.text(x, y + 0.72, title, ha="center", va="bottom", fontsize=10, fontweight="bold", color=TEXT, zorder=4)
        ax.text(x, y + 0.32, tool, ha="center", va="bottom", fontsize=8.3, color=TEXT2, style="italic", zorder=4)
    else:
        ax.text(x, y - 0.32, title, ha="center", va="top", fontsize=10, fontweight="bold", color=TEXT, zorder=4)
        ax.text(x, y - 0.72, tool, ha="center", va="top", fontsize=8.3, color=TEXT2, style="italic", zorder=4)


X = dict(gen=0, qc=1.8, pan=3.6, disc=5.4, cons=7.2, design=9.0, pcr=10.8, ev=12.6, rep=14.4)
line(-0.2, X["disc"], Y_TOX, VIOLET)
line(X["gen"], X["rep"], Y_MAIN, BLUE)
line(X["pan"], X["ev"], Y_PHY, AQUA)
line(X["qc"], X["ev"], Y_MLST, ORANGE)

for k, t, tool, w in [("gen", "Genome collection", "NCBI Datasets API", "above"),
                      ("cons", "Masked consensus", "MAFFT, >= 99 % identity", "below"),
                      ("design", "Primer + probe design", "primer3-py (TaqMan rules)", "above"),
                      ("pcr", "In-silico PCR", "BLAST + NN thermodynamics", "below"),
                      ("rep", "HTML report", "tables + figures", "below")]:
    station(X[k], Y_MAIN); label(X[k], Y_MAIN, t, tool, w)
pill(X["qc"], Y_MLST, Y_MAIN); label(X["qc"], Y_MAIN, "Species QC", "skani ANI >= 95 %")
pill(X["pan"], Y_PHY, Y_MAIN); label(X["pan"], Y_MAIN, "Pan-genome", "MMseqs2 on PGAP CDS")
pill(X["disc"], Y_MAIN, Y_TOX); label(X["disc"], Y_TOX, "Target discovery", "specificity rules + random forest")
pill(X["ev"], Y_MLST, Y_MAIN); label(X["ev"], Y_MAIN, "Evaluation", "ranking · grid · multiplex · mock")

station(-0.2, Y_TOX); label(-0.2, Y_TOX, "Toxin genes", "ctxA · tdh · trh")
for x, t, tool in [(6.0, "Core genes", "80 single-copy"), (8.2, "Gene alignments", "MAFFT"),
                   (10.4, "ML phylogeny", "IQ-TREE 2, GTR+G")]:
    station(x, Y_PHY); label(x, Y_PHY, t, tool, "below")
station(7.2, Y_MLST); label(7.2, Y_MLST, "7-locus MLST", "mlst / PubMLST schemes", "below")

# section brackets
for x0, x1, name in [(-0.8, 2.5, "1 · Genomes & QC"), (2.9, 6.1, "2 · Target discovery"),
                     (6.5, 9.7, "3 · Assay design"), (10.1, 13.3, "4 · In-silico validation"),
                     (13.7, 15.1, "5 · Report")]:
    ax.plot([x0, x1], [-3.75, -3.75], c="#cccccc", lw=1.2)
    ax.text((x0 + x1) / 2, -3.88, name, ha="center", va="top", fontsize=9, color=TEXT2, fontweight="bold")

# legend
for i, (c, t) in enumerate([(BLUE, "species assays"), (VIOLET, "toxin assays"), (AQUA, "phylogeny"),
                            (ORANGE, "sequence typing")]):
    ax.plot([7.0 + i * 2.1, 7.4 + i * 2.1], [3.1, 3.1], c=c, lw=LW, solid_capstyle="round")
    ax.text(7.55 + i * 2.1, 3.1, t, va="center", fontsize=9, color=TEXT)

os.makedirs(os.path.join(os.path.dirname(__file__), "img"), exist_ok=True)
for ext in ("png", "svg"):
    fig.savefig(os.path.join(os.path.dirname(__file__), "img", f"metro_map.{ext}"), dpi=200, bbox_inches="tight",
                facecolor="white")
