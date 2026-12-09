#!/usr/bin/env python3
"""Draw the bench protocol + result-interpretation figure for the selected panel.

Oligos, amplicon sizes and expected performance are read from the pipeline outputs, so the figure
always matches results/. Reaction chemistry and cycling are standard TaqMan starting conditions
consistent with the design constraints (primer Tm 58-62.5 C, probe +6-10 C, 60 C anneal/extend);
they are a starting point for bench optimisation, not pipeline outputs.

usage: python docs/make_protocol_figure.py [results_dir] [out.png]
"""
import os, sys
import pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, Circle, FancyArrowPatch

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "bin"))
from plotstyle import apply_style, label_fmt, color_for, TEXT, TEXT2  # noqa: E402

RES = sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, "..", "results")
OUT = sys.argv[2] if len(sys.argv) > 2 else os.path.join(HERE, "img", "assay_protocol.png")
CARD, EDGE, MUTED = "#f7f7f7", "#d9d9d9", "#b5b5b5"

apply_style()
panel = pd.read_csv(f"{RES}/evaluate_assays/panel.tsv", sep="\t")
perf = pd.read_csv(f"{RES}/evaluate_assays/assay_performance.tsv", sep="\t").set_index("assay_id")
panel = panel.join(perf[["n_target", "n_nontarget", "TP", "FP"]], on="assay_id")
chan = [f"{t}-{c}" for t, c in zip(panel.tube, panel.channel)]


def name(t):
    if t.startswith("V_"):
        return label_fmt(t)
    return t


def txt(ax, x, y, s, size=9, color=TEXT, weight="normal", style="normal", **kw):
    return ax.text(x, y, s, fontsize=size, color=color, fontweight=weight, style=style, **kw)


def card(ax, x, y, w, h, num, title):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0,rounding_size=0.12", fc=CARD, ec=EDGE, lw=1))
    ax.add_patch(Circle((x + 0.32, y + h - 0.32), 0.19, fc=TEXT, ec="none"))
    txt(ax, x + 0.32, y + h - 0.33, str(num), 10, "white", "bold", ha="center", va="center")
    txt(ax, x + 0.62, y + h - 0.33, title, 11.5, TEXT, "bold", va="center")


def arrow(ax, x0, x1, y):
    ax.add_patch(FancyArrowPatch((x0, y), (x1, y), arrowstyle="-|>", mutation_scale=16, color=MUTED, lw=1.6))


def rich(ax, x, y, parts, size=10, weight="bold", color=TEXT):
    """Draw text pieces side by side; parts = [(text, italic?), ...]. Species names stay italic."""
    r = ax.figure.canvas.get_renderer()
    for t, it in parts:
        h = txt(ax, x, y, t, size, color, weight, "italic" if it else "normal", va="center")
        bb = h.get_window_extent(renderer=r).transformed(ax.transData.inverted())
        x = bb.x1


def lines(ax, x, y, rows, step=0.28, size=9.5):
    for k, row in enumerate(rows):
        t, muted = row if isinstance(row, tuple) else (row, False)
        txt(ax, x, y - step * k, t, size, TEXT2 if muted else TEXT, va="top")


W, H = 18.0, 12.6
fig = plt.figure(figsize=(W, H))
ax = fig.add_axes([0, 0, 1, 1]); ax.set_xlim(0, W); ax.set_ylim(0, H); ax.axis("off")

txt(ax, 0.35, H - 0.45, "Bench protocol: 6 targets in 2 wells, one real-time PCR run", 17, weight="bold", va="top")
txt(ax, 0.35, H - 0.95, "Oligos and expected performance come from this pipeline (results/evaluate_assays/panel.tsv); "
    "reaction and cycling conditions are standard TaqMan starting points to optimise at the bench.",
    10, TEXT2, va="top")

# ---------------------------------------------------------------- row 1: workflow cards
top, ch = H - 1.35, 3.9
y0 = top - ch
ws = [3.1, 3.1, 5.4, 4.2]
xs = [0.35]
for w in ws[:-1]:
    xs.append(xs[-1] + w + 0.5)
for i in range(3):
    arrow(ax, xs[i] + ws[i] + 0.05, xs[i + 1] - 0.05, y0 + ch / 2)
body = y0 + ch - 0.85

card(ax, xs[0], y0, ws[0], ch, 1, "Enrich")
lines(ax, xs[0] + 0.25, body, ["25 g seafood + 225 mL alkaline", "peptone water (APW)", "",
                                "Incubate per the reference", "method (ISO 21872-1 or", "FDA BAM ch. 9)", "",
                                ("Enrichment lifts low counts", True), ("above the assay's LoD", True)])

card(ax, xs[1], y0, ws[1], ch, 2, "Extract DNA")
lines(ax, xs[1] + 0.25, body, ["1 mL of enrichment", "", "Boil-lysis (10 min, 100 °C)", "or a column kit", "",
                                "Process an extraction blank", "alongside the samples", "",
                                "5 µL template per well"])

card(ax, xs[2], y0, ws[2], ch, 3, "Set up 2 wells per sample")
for tube, x in (("A", xs[2] + 0.25), ("B", xs[2] + 2.75)):
    txt(ax, x, body, f"Well {tube}", 10.5, weight="bold", va="top")
    for k, (_, r) in enumerate(panel[panel.tube == tube].iterrows()):
        yy = body - 0.52 - 0.48 * k
        ax.add_patch(FancyBboxPatch((x, yy - 0.13), 0.16, 0.26, boxstyle="round,pad=0,rounding_size=0.04",
                                    fc=color_for(r.target), ec="none"))
        txt(ax, x + 0.26, yy, r.channel, 9, TEXT2, va="center", family="DejaVu Sans Mono")
        txt(ax, x + 0.86, yy + 0.04, name(r.target), 9.5, style="italic" if r.target.startswith("V_") else "normal",
            va="center")
        nsets = len(str(r.F).split(" / "))
        amp = str(r.amplicon_len).replace(" / ", "/")
        txt(ax, x + 0.86, yy - 0.17, f"{amp} bp" + (f" · {nsets} primer sets" if nsets > 1 else ""), 7.5,
            TEXT2, va="center")
lines(ax, xs[2] + 0.25, y0 + 1.12,
      ["20 µL: 10 µL 2× probe master mix (~3 mM Mg²⁺),",
       "primers 400 nM each, probes 200 nM, 5 µL DNA",
       ("Controls every run: no-template, extraction blank, positive", True),
       ("(synthetic 6-amplicon DNA). Add an internal amplification", True),
       ("control in a 4th dye (e.g. Cy5); not designed here.", True)], step=0.22, size=8.8)

card(ax, xs[3], y0, ws[3], ch, 4, "Run real-time PCR")
pa = fig.add_axes([(xs[3] + 0.35) / W, (y0 + 1.3) / H, (ws[3] - 0.6) / W, 1.75 / H])
px = [0, 0.3, 0.5, 1.5, 1.9, 2.1, 3.3, 3.5, 3.8, 4.0, 4.8]
py = [25, 25, 95, 95, 95, 60, 60, 95, 95, 60, 60]
pa.axvspan(1.5, 3.5, color="#ebebeb", lw=0, zorder=0)
pa.plot(px, py, color=TEXT, lw=1.6, solid_joinstyle="round")
pa.plot([4.85, 5.15], [60, 60], color=TEXT, lw=1.6, ls=(0, (1, 2)))
pa.scatter([2.7, 4.4], [60, 60], s=42, color=TEXT, zorder=3)
pa.set_ylim(12, 118); pa.set_xlim(-0.1, 5.2); pa.axis("off")
pa.text(1.0, 99, "95 °C\n2 min", ha="center", va="bottom", fontsize=8.5, color=TEXT)
pa.text(1.7, 99, "95 °C\n15 s", ha="center", va="bottom", fontsize=8.5, color=TEXT)
pa.text(2.7, 52, "60 °C\n60 s", ha="center", va="top", fontsize=8.5, color=TEXT)
pa.text(2.5, 16, "× 40 cycles", ha="center", va="bottom", fontsize=9, color=TEXT, fontweight="bold")
lines(ax, xs[3] + 0.25, y0 + 1.15,
      ["● read FAM / HEX / ROX at 60 °C", "Positive: sigmoid curve with Ct ≤ cut-off",
       ("Ct cut-off from the bench LoD study", True), ("~1 h on a fast-cycling instrument", True)],
      step=0.24, size=8.8)

# ---------------------------------------------------------------- row 2 left: interpretation matrix
by = y0 - 0.5
txt(ax, 0.35, by, "5  Read the result", 13, weight="bold", va="top")
txt(ax, 3.35, by - 0.06, "● positive     ○ negative     – either / not used", 9.5, TEXT2, va="top")
V = [("V. parahaemolyticus", True)]
rules = [  # channel pattern (A-FAM, A-HEX, A-ROX, B-FAM, B-HEX, B-ROX), call, note
    ("+--...", V + [(", no tdh / trh", False)], "the common, mostly non-pathogenic form"),
    ("++-...", [("pathogenic ", False)] + V + [(" (tdh+)", False)], "thermostable direct haemolysin"),
    ("+.+...", [("pathogenic ", False)] + V + [(" (trh+)", False)], "tdh and trh can occur together"),
    ("...+..", [("V. vulnificus", True)], "no virulence marker: treat any as hazardous"),
    ("....++", [("toxigenic ", False), ("V. cholerae", True), (" (ctxA+)", False)], "cholera toxin gene: escalate"),
    ("....+-", [("non-toxigenic ", False), ("V. cholerae", True)], "ctxA absent"),
    ("-+....", [("tdh from a non-target host", False)], "e.g. G. hollisae, V. mimicus: isolate, identify"),
    ("....-+", [("ctxA from a non-cholerae host", False)], "e.g. CTXφ+ V. mimicus: isolate, identify"),
    ("------", [("none of the targets detected", False)], "valid only if every control passes"),
]
gx0, dx, dy = 0.6, 0.48, 0.44
gy0 = by - 1.55
for j, (c, (_, r)) in enumerate(zip(chan, panel.iterrows())):
    x = gx0 + dx * j
    ax.add_patch(FancyBboxPatch((x - 0.09, gy0 - 0.09), 0.18, 0.18, boxstyle="round,pad=0,rounding_size=0.03",
                                fc=color_for(r.target), ec="none"))
    txt(ax, x - 0.05, gy0 + 0.2, name(r.target), 8.5, ha="left", va="bottom", rotation=40, rotation_mode="anchor",
        style="italic" if r.target.startswith("V_") else "normal")
    txt(ax, x, gy0 - 0.17, c.replace("-", "\n"), 7.5, TEXT2, ha="center", va="top", family="DejaVu Sans Mono")
row0 = gy0 - 0.85
for i, (pat, call, note) in enumerate(rules):
    y = row0 - dy * i
    if i % 2 == 0:
        ax.add_patch(FancyBboxPatch((0.3, y - dy / 2), 10.5, dy, boxstyle="square,pad=0", fc="#f5f5f5", ec="none"))
    for j, sym in enumerate(pat):
        x = gx0 + dx * j
        if sym == "+":
            ax.add_patch(Circle((x, y), 0.12, fc=color_for(panel.target.iloc[j]), ec="white", lw=1))
        elif sym == "-":
            ax.add_patch(Circle((x, y), 0.1, fc="white", ec=MUTED, lw=1.2))
        else:
            ax.plot([x - 0.07, x + 0.07], [y, y], color="#c8c8c8", lw=1.5, solid_capstyle="round")
    rich(ax, gx0 + dx * 6 + 0.1, y, call, 9.8)
    txt(ax, 7.3, y, note, 8.6, TEXT2, va="center")
txt(ax, 0.35, row0 - dy * len(rules) + 0.02,
    "A species and a toxin signal in one sample show co-occurrence, not that the same cell carries both: "
    "confirm on an isolate when it matters.", 8.6, TEXT2, va="top", style="italic")

# ---------------------------------------------------------------- row 2 right: expected results
rx0 = 11.3
txt(ax, rx0, by, f"6  What to expect (in silico, {int(panel.n_target.iloc[0] + panel.n_nontarget.iloc[0])} genomes)",
    13, weight="bold", va="top")
hy = by - 0.65
cols = [rx0, rx0 + 2.75, rx0 + 4.65]
for x, h in zip(cols, ["channel", "targets detected", "non-targets positive"]):
    txt(ax, x, hy, h, 8.5, TEXT2, va="center")
ax.plot([rx0, W - 0.35], [hy - 0.2, hy - 0.2], color=EDGE, lw=1)
for i, (_, r) in enumerate(panel.iterrows()):
    y = hy - 0.52 - 0.36 * i
    ax.add_patch(FancyBboxPatch((rx0, y - 0.09), 0.18, 0.18, boxstyle="round,pad=0,rounding_size=0.03",
                                fc=color_for(r.target), ec="none"))
    lbl = name(r.target) if r.target.startswith("V_") else f"{r.target} carriers"
    txt(ax, rx0 + 0.3, y, lbl, 9.5, style="italic" if r.target.startswith("V_") else "normal", va="center")
    inc = r.TP / r.n_target * 100
    txt(ax, cols[1], y, f"{r.TP}/{r.n_target}  ({'100' if r.TP == r.n_target else f'{inc:.1f}'} %)", 9.5,
        weight="bold" if r.TP == r.n_target else "normal", va="center")
    txt(ax, cols[2], y, f"{r.FP}/{r.n_nontarget}", 9.5, weight="bold" if r.FP == 0 else "normal", va="center")
ny = hy - 0.52 - 0.36 * len(panel) + 0.1
ax.plot([rx0, W - 0.35], [ny, ny], color=EDGE, lw=1)
tr = panel[panel.target == "trh"].iloc[0] if (panel.target == "trh").any() else None
notes = [
    ("Answer per sample", "species of all three vibrios + tdh / trh / ctxA status"),
    ("Turnaround", "same day after enrichment: 2 wells, one run"),
    ("Cross-reaction", "none predicted against 10 near-neighbour Vibrio spp."),
    ("", "and 10 seafood / enteric background taxa"),
    ("Robustness", "species, tdh and ctxA oligos: 0 mismatches in 100 % of"),
    ("", "targets: calls identical at every mismatch setting tested"),
]
dim = pd.read_csv(f"{RES}/evaluate_assays/multiplex_dimers.tsv", sep="\t")
if tr is not None and tr.TP < tr.n_target:
    notes += [("Known gap", f"trh misses {tr.n_target - tr.TP} of {tr.n_target} carriers (allele not covered)")]
for _, d in dim[dim.flag].sort_values("dimer_dg").iterrows():
    notes += [("Multiplex risk", f"{d.oligo_1} × {d.oligo_2} dimer, {d.dimer_dg:.1f} kcal/mol (well {d.tube}):"),
              ("", "watch NTC curves; redesign or split if it fires")]
notes += [("Measure at the bench", "efficiency (90–110 %), LoD, Ct cut-off and"),
          ("", "strain-panel inclusivity / exclusivity")]
for k, (h, b) in enumerate(notes):
    y = ny - 0.2 - 0.25 * k
    if h:
        txt(ax, rx0, y, h, 9, weight="bold", va="top")
    txt(ax, rx0 + 1.95, y, b, 9, TEXT, va="top")

fig.savefig(OUT, dpi=170)
print(f"wrote {OUT}")
