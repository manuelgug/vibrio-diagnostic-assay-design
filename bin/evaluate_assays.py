#!/usr/bin/env python3
"""Evaluate every candidate assay from the in-silico PCR results.

* positive call per (assay, genome) under explicit stringency thresholds
* inclusivity / exclusivity, false-positive taxa, ST coverage, perfect-match rate
* stringency grid (mismatches x 3' mismatches x amplicon size x Tm) - screening
  parameters, not wet-lab conditions
* composite ranking and a 6-plex panel (best assay per target, 2 tubes x 3 dyes)
* multiplex compatibility: all-vs-all oligo heterodimer dG within each tube
* core-genome phylogeny annotated with predicted panel results
* mock communities: predicted channel calls vs. expected
"""
import argparse, itertools, os, random, sys
import numpy as np, pandas as pd, primer3
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt, seaborn as sns
from matplotlib.patches import Rectangle
from Bio import Phylo
sys.path.insert(0, os.path.dirname(__file__))
from plotstyle import apply_style, label_fmt, color_for, TARGET_COLORS, TEXT2

THERMO = dict(mv_conc=50, dv_conc=3.0, dntp_conc=0.8, dna_conc=250)
GRID = dict(max_mm=[0, 1, 2, 3, 4], max_3p_mm=[0, 1, 2], max_amplicon=[150, 200, 300, 500],
            min_tm=[50, 55, 58], max_tm_diff=[2, 3, 5])


def calls(P, max_mm, max_3p_mm, max_probe_mm, max_amplicon, min_tm, max_tm_diff=99):
    q = P[(P.F_mm <= max_mm) & (P.R_mm <= max_mm) & (P.F_3p_mm <= max_3p_mm) & (P.R_3p_mm <= max_3p_mm)
          & (P.P_mm <= max_probe_mm) & (P.length <= max_amplicon)
          & (P[["F_tm", "R_tm"]].min(axis=1) >= min_tm) & ((P.F_tm - P.R_tm).abs() <= max_tm_diff)]
    return set(zip(q.assay_id, q.genome))


def perf(assays, pos, genomes, groups):
    allg = set(genomes.accession)
    lab = genomes.set_index("accession").label
    by_assay = {}
    for x, g in pos:
        by_assay.setdefault(x, set()).add(g)
    rows = []
    for _, a in assays.iterrows():
        tg = groups.get(a.target, set()) & allg
        ng = allg - tg
        p = by_assay.get(a.assay_id, set())
        tp, fp = len(p & tg), len(p & ng)
        fps = pd.Series([lab[g] for g in p & ng]).value_counts()
        rows.append(dict(assay_id=a.assay_id, target=a.target, n_target=len(tg), n_nontarget=len(ng),
                         TP=tp, FN=len(tg) - tp, FP=fp, TN=len(ng) - fp,
                         inclusivity=tp / len(tg) if tg else np.nan,
                         exclusivity=(len(ng) - fp) / len(ng) if ng else np.nan,
                         false_positive_taxa="; ".join(f"{label_fmt(k)} ({v})" for k, v in fps.items())))
    return pd.DataFrame(rows)


def draw_tree(tree_file, genomes, panel, pos, out):
    t = Phylo.read(tree_file, "newick")
    lab = genomes.set_index("accession").label.to_dict()
    outg = [c for c in t.get_terminals() if not lab.get(c.name, "").startswith("V_")]
    try:
        t.root_with_outgroup(outg) if outg else t.root_at_midpoint()
    except Exception:
        t.root_at_midpoint()
    t.ladderize(reverse=True)
    tips = t.get_terminals()
    ypos = {c: i for i, c in enumerate(tips)}
    depths = t.depths()
    if not max(depths.values()):
        depths = t.depths(unit_branch_lengths=True)
    def y(c):
        if c in ypos:
            return ypos[c]
        ypos[c] = np.mean([y(k) for k in c.clades]); return ypos[c]
    y(t.root)
    xmax = max(depths.values())
    fig = plt.figure(figsize=(10, max(6, 0.028 * len(tips) + 2)))
    H = 0.80   # plot height (figure fraction); leaves room for the rotated channel headers
    ax = fig.add_axes([0.02, 0.04, 0.50, H]); hx = fig.add_axes([0.53, 0.04, 0.22, H], sharey=ax)
    for c in t.find_clades(order="preorder"):
        for k in c.clades:
            ax.plot([depths[c], depths[c]], [ypos[c], ypos[k]], c="#555555", lw=0.5)
            ax.plot([depths[c], depths[k]], [ypos[k], ypos[k]], c="#555555", lw=0.5)
    for c in tips:
        ax.scatter(depths[c], ypos[c], s=5, c=color_for(lab.get(c.name, ""), "near_neighbour"), lw=0, zorder=3)
    ax.set_ylim(len(tips) + 6, -0.5); ax.axis("off")
    ax.plot([0, 0.05], [len(tips) + 2, len(tips) + 2], c="#191919", lw=1.2)
    ax.text(0.06, len(tips) + 2, "0.05 subst./site", fontsize=7.5, va="center", color=TEXT2)
    # assay heatmap
    cols = panel.target.tolist()
    for j, (_, a) in enumerate(panel.iterrows()):
        col = color_for(a.target)
        for c in tips:
            if (a.assay_id, c.name) in pos:
                hx.add_patch(Rectangle((j + 0.06, ypos[c] - 0.5), 0.88, 1, color=col, lw=0))
    hx.set_xlim(0, len(cols)); hx.set_xticks(np.arange(len(cols)) + 0.5)
    hx.set_xticklabels([f"{label_fmt(c)}  {tb}\u00b7{ch}" for c, tb, ch in zip(cols, panel.tube, panel.channel)],
                       rotation=55, ha="left", fontsize=8)
    for tl, c in zip(hx.get_xticklabels(), cols):
        tl.set_style("italic" if c.startswith("V_") else "normal")
    hx.xaxis.tick_top(); hx.tick_params(left=False, labelleft=False, length=0)
    for s in hx.spines.values():
        s.set_visible(False)
    for j in range(len(cols) + 1):
        hx.axvline(j, c="#eeeeee", lw=0.5)
    # clade labels
    tl = pd.DataFrame({"tip": [c.name for c in tips], "y": [ypos[c] for c in tips]})
    tl["label"] = tl.tip.map(lab)
    lbl = tl.groupby("label").y.agg(["median", "size"]).sort_values("median")
    to_fig = lambda v: fig.transFigure.inverted().transform(ax.transData.transform((0, v)))[1]
    yy = np.array([to_fig(v) for v in lbl["median"]])
    for k in range(1, len(yy)):            # push labels apart (top to bottom) so they never overlap
        yy[k] = min(yy[k], yy[k - 1] - 0.013)
    for (l, r_), yf in zip(lbl.iterrows(), yy):
        is_t = l in TARGET_COLORS
        fig.text(0.765, yf, f"{label_fmt(l)} (n={int(r_['size'])})",
                 fontsize=8.5 if is_t else 6.5, style="italic", va="center",
                 color=TARGET_COLORS.get(l, TEXT2), fontweight="bold" if is_t else "normal")
    fig.suptitle("Core-genome phylogeny (IQ-TREE, GTR+G) with predicted panel results per genome",
                 x=0.02, ha="left", fontweight="bold", y=0.995)
    fig.savefig(out, dpi=220)


def main():
    ap = argparse.ArgumentParser()
    for k in ("genomes", "groups", "candidates", "assays", "conservation", "products", "tree", "mlst", "mock",
              "panel_layout"):
        ap.add_argument(f"--{k}", required=True)
    ap.add_argument("--max_mm", type=int, default=2); ap.add_argument("--max_3p_mm", type=int, default=0)
    ap.add_argument("--max_probe_mm", type=int, default=2); ap.add_argument("--max_amplicon", type=int, default=500)
    ap.add_argument("--min_tm", type=float, default=50); ap.add_argument("--n_mock_reps", type=int, default=200)
    ap.add_argument("--composite_below", type=float, default=0.95,
                    help="try 2-assay composite channels when the best single assay is below this inclusivity")
    ap.add_argument("--max_components", type=int, default=3)
    ap.add_argument("--seed", type=int, default=42)
    a = ap.parse_args()
    apply_style()

    G = pd.read_csv(a.genomes, sep="\t")
    grp = pd.read_csv(a.groups, sep="\t").groupby("group").genome.apply(set).to_dict()
    cand = pd.read_csv(a.candidates, sep="\t")
    A = pd.read_csv(a.assays, sep="\t").merge(cand[["marker_id", "target", "marker_type", "cluster", "gene", "product"]],
                                              on="marker_id")
    A = A.merge(pd.read_csv(a.conservation, sep="\t"), on="marker_id", how="left")
    A = A.sort_values("assay_id", ignore_index=True)   # canonical order: collectFile order is arbitrary
    P = pd.read_csv(a.products, sep="\t")
    P = P[P.genome.isin(G.accession)]
    mlst = pd.read_csv(a.mlst, sep="\t", dtype=str).set_index("accession").ST
    layout = pd.read_csv(a.panel_layout, sep="\t")

    # ---- composite channels: two primer/probe sets sharing one dye -----------------
    # For targets whose sequence diversity defeats a single design (e.g. trh1/trh2 alleles),
    # test every pair of that target's assays as one channel (union of predicted positives).
    pos = calls(P, a.max_mm, a.max_3p_mm, a.max_probe_mm, a.max_amplicon, a.min_tm)
    R0 = perf(A, pos, G, grp)
    comp_rows, comp_prods = [], []
    tg_all = set(G.accession)
    pos_by = {}
    for q, g in pos:
        pos_by.setdefault(q, set()).add(g)
    def youden(ids, t):
        u = set().union(*(pos_by.get(i, set()) for i in ids))
        tg = grp.get(t, set()) & tg_all; ng = tg_all - tg
        return len(u & tg) / max(len(tg), 1) - len(u & ng) / max(len(ng), 1)
    for t, r in R0.groupby("target"):
        if r.inclusivity.max() >= a.composite_below:
            continue
        # greedy forward selection: add the assay that most improves the channel's Youden J
        chosen = [r.sort_values("inclusivity", ascending=False).assay_id.iloc[0]]
        while len(chosen) < a.max_components:
            cur = youden(chosen, t)
            gains = {x: youden(chosen + [x], t) - cur for x in r.assay_id if x not in chosen}
            if not gains or max(gains.values()) <= 0.02:
                break
            chosen.append(max(gains, key=gains.get))
        if len(chosen) < 2:
            continue
        rows_ = A.set_index("assay_id").loc[chosen]
        row = rows_.iloc[0].to_dict()
        row.update(assay_id="+".join(chosen), **{k: " / ".join(rows_[k].astype(str)) for k in ("F", "R", "P", "amplicon_len")},
                   primer3_penalty=rows_.primer3_penalty.sum() + 5 * (len(chosen) - 1),  # complexity cost
                   design_scope=f"composite: {len(chosen)} primer/probe sets, same channel")
        for c in [c for c in A.columns if c.endswith("_dg")]:
            row[c] = rows_[c].min()
        comp_rows.append(row)
        comp_prods.append(P[P.assay_id.isin(chosen)].assign(assay_id="+".join(chosen)))
        print(f"{t}: composite {' + '.join(chosen)} (J={youden(chosen, t):.3f})", file=sys.stderr)
    if comp_rows:
        A = pd.concat([A, pd.DataFrame(comp_rows)], ignore_index=True)
        P = pd.concat([P] + comp_prods, ignore_index=True)

    # ---- default-threshold performance ------------------------------------------
    pos = calls(P, a.max_mm, a.max_3p_mm, a.max_probe_mm, a.max_amplicon, a.min_tm)
    R = perf(A, pos, G, grp)
    perfect = calls(P, 0, 0, 0, a.max_amplicon, 0)
    R["perfect_match_inclusivity"] = [
        len({g for (x, g) in perfect if x == r.assay_id} & grp.get(r.target, set())) / max(r.n_target, 1)
        for _, r in R.iterrows()]
    st_rows = []
    for _, r in R.iterrows():
        tg = grp.get(r.target, set()) & set(G.accession)
        sts = {mlst.get(g) for g in tg if mlst.get(g, "-") not in ("-", None)}
        hit = {mlst.get(g) for g in tg if (r.assay_id, g) in pos and mlst.get(g, "-") not in ("-", None)}
        st_rows.append(f"{len(hit)}/{len(sts)}" if sts else "")
    R["STs_detected"] = st_rows
    A = A.merge(R, on=["assay_id", "target"])
    dg_cols = [c for c in A.columns if c.endswith("_dg")]
    A["worst_dimer_dg"] = A[dg_cols].min(axis=1)
    A["score"] = (100 * (A.inclusivity + A.exclusivity - 1) + 5 * A.perfect_match_inclusivity
                  - 0.5 * np.clip(-6 - A.worst_dimer_dg, 0, None) - 0.2 * A.primer3_penalty).round(2)
    # deterministic ranking: score ties (input order from collectFile is arbitrary) are broken by
    # the weaker worst-case dimer (cleaner multiplex), then by assay id
    A = A.sort_values(["target", "score", "worst_dimer_dg", "assay_id"], ascending=[True, False, False, True])
    A["rank_in_target"] = A.groupby("target").cumcount() + 1
    A.to_csv("assay_performance.tsv", sep="\t", index=False)

    panel = A[A.rank_in_target == 1].merge(layout, on="target").sort_values(["tube", "channel"])
    keep = ["tube", "channel", "target", "assay_id", "gene", "product", "F", "R", "P", "F_tm", "R_tm", "P_tm",
            "amplicon_len", "inclusivity", "exclusivity", "perfect_match_inclusivity", "STs_detected",
            "false_positive_taxa", "worst_dimer_dg", "score"]
    panel[keep].to_csv("panel.tsv", sep="\t", index=False)
    print(panel[["target", "assay_id", "inclusivity", "exclusivity", "STs_detected"]].to_string(), file=sys.stderr)

    # ---- stringency grid ----------------------------------------------------------
    rows = []
    for mm, m3, amp, tm, dtm in itertools.product(*GRID.values()):
        pos_g = calls(P, mm, m3, max(mm, a.max_probe_mm), amp, tm, dtm)
        r = perf(A, pos_g, G, grp)[["assay_id", "target", "inclusivity", "exclusivity", "FP"]]
        r[list(GRID)] = mm, m3, amp, tm, dtm
        rows.append(r)
    grid = pd.concat(rows); grid.to_csv("stringency_grid.tsv", sep="\t", index=False)

    sub = grid[(grid.assay_id.isin(panel.assay_id)) & (grid.max_amplicon == 500) & (grid.min_tm == 50)
               & (grid.max_tm_diff == 5)]
    fig, axes = plt.subplots(2, len(panel), figsize=(2.3 * len(panel), 4.6), sharex=True, sharey=True)
    for j, (_, p) in enumerate(panel.iterrows()):
        s = sub[sub.assay_id == p.assay_id]
        inc = s.pivot(index="max_3p_mm", columns="max_mm", values="inclusivity") * 100
        fpr = (1 - s.pivot(index="max_3p_mm", columns="max_mm", values="exclusivity")) * 100
        sns.heatmap(inc, ax=axes[0, j], cmap="Blues", vmin=0, vmax=100, annot=True, fmt=".0f", cbar=False,
                    annot_kws={"size": 7}, linewidths=1, linecolor="white")
        sns.heatmap(fpr, ax=axes[1, j], cmap="Oranges", vmin=0, vmax=max(5, fpr.values.max()), annot=True,
                    fmt=".1f", cbar=False, annot_kws={"size": 7}, linewidths=1, linecolor="white")
        axes[0, j].set_title(label_fmt(p.target), style="italic" if p.target.startswith("V_") else "normal",
                             color=color_for(p.target), fontsize=9.5)
        for i in (0, 1):
            axes[i, j].set_xlabel("max mismatches / primer" if i else ""); axes[i, j].set_ylabel("")
    axes[0, 0].set_ylabel("inclusivity (%)\nmax 3'-end mismatches")
    axes[1, 0].set_ylabel("non-target positives (%)\nmax 3'-end mismatches")
    fig.suptitle("In-silico PCR stringency sweep for the selected panel (amplicon <= 500 bp)", x=0.01,
                 ha="left", fontweight="bold")
    fig.tight_layout(); fig.savefig("stringency_grid.png", dpi=200)

    # ---- all-candidate overview: one dot per assay, panel choice ringed ----------------
    order = [t for t in layout.target if t in set(A.target)]
    rng = np.random.default_rng(a.seed)
    fig, axes = plt.subplots(1, 2, figsize=(10, 0.6 * len(order) + 1.7), sharey=True,
                             gridspec_kw=dict(width_ratios=[3, 1.2], wspace=0.06))
    fp_max = max(5, int(A.FP.max()) + 1)
    for k, ax in enumerate(axes):
        for i, t in enumerate(order):
            s_ = A[A.target == t]
            x = s_.inclusivity * 100 if k == 0 else s_.FP
            y = i + rng.uniform(-0.2, 0.2, len(s_))
            ax.scatter(x, y, s=40, c=color_for(t), edgecolor="white", lw=0.8, zorder=3)
            sel = (s_.rank_in_target == 1).values
            ax.scatter(x[sel], y[sel], s=150, facecolor="none", edgecolor="#191919", lw=1.5, zorder=4)
        ax.grid(axis="x", color="#eeeeee", lw=0.8); ax.set_axisbelow(True)
        ax.tick_params(axis="y", length=0)
    axes[0].set_xlim(0, 104); axes[0].set_xlabel("target genomes detected (%)")
    axes[1].set_xlim(-0.6, fp_max); axes[1].set_xticks(range(0, fp_max + 1))
    axes[1].set_xlabel("non-target genomes positive (n)")
    axes[1].spines["left"].set_visible(False)
    axes[0].set_yticks(range(len(order)))
    ylab = []
    for t in order:
        r_ = A[A.target == t].iloc[0]
        ylab.append(f"{label_fmt(t)}  (n={r_.n_target} vs {r_.n_nontarget})" if t.startswith("V_")
                    else f"{t} carriers  (n={r_.n_target} vs {r_.n_nontarget})")
    axes[0].set_yticklabels(ylab)
    for tl, t in zip(axes[0].get_yticklabels(), order):
        tl.set_style("italic" if t.startswith("V_") else "normal"); tl.set_color("#191919")
    axes[0].invert_yaxis()
    axes[0].scatter([], [], s=150, facecolor="none", edgecolor="#191919", lw=1.5, label="selected for panel")
    axes[0].legend(loc="lower left", fontsize=8)
    fig.suptitle(f"All {len(A)} candidate assays at default stringency: detection of targets vs. cross-reaction",
                 x=0.01, ha="left", fontweight="bold", y=0.97)
    fig.subplots_adjust(top=0.9)
    fig.savefig("candidate_assays.png", dpi=200)

    # ---- binding-site mismatch profile in targets -----------------------------------
    best = P.assign(tot=P.F_mm + P.R_mm + np.where(P.P_mm == 99, 9, P.P_mm)).sort_values("tot") \
            .drop_duplicates(["assay_id", "genome"]).set_index(["assay_id", "genome"])
    cats = ["0", "1", "2", "3", "4", "no site"]
    ccol = ["#0e3d7e", "#2370cd", "#519ced", "#9dc8f7", "#cce3fd", "#ec4647"]
    mrows = []
    for _, p in panel.iterrows():
        tg = sorted(grp.get(p.target, set()) & set(G.accession))
        for o in "FRP":
            vals = []
            for g in tg:
                v = best[f"{o}_mm"].get((p.assay_id, g), None)
                vals.append("no site" if v is None or v == 99 else str(int(v)))
            vc = pd.Series(vals).value_counts(normalize=True).reindex(cats).fillna(0) * 100
            mrows.append(dict(target=p.target, oligo=o, **vc.to_dict()))
    M = pd.DataFrame(mrows); M.to_csv("binding_site_mismatches.tsv", sep="\t", index=False)
    oname = {"F": "forward", "R": "reverse", "P": "probe"}
    ypos_ = np.arange(len(M)) + np.repeat(np.arange(len(M) // 3), 3) * 0.6   # gap between targets
    fig, ax = plt.subplots(figsize=(8, 0.27 * len(M) + 1.9))
    left = np.zeros(len(M))
    for c, col in zip(cats, ccol):
        ax.barh(ypos_, M[c], left=left, color=col, edgecolor="white", lw=1, label=c, height=0.82)
        left += M[c].values
    for y_, v in zip(ypos_, M["0"]):
        ax.text(101, y_, f"{v:.0f} %", va="center", fontsize=7.5, color="#191919")
    ax.set_yticks(ypos_); ax.set_yticklabels([oname[o] for o in M.oligo], fontsize=7.5)
    ax.tick_params(axis="y", length=0)
    for k in range(0, len(M), 3):
        t = M.target.iloc[k]
        ax.text(-11, ypos_[k + 1], label_fmt(t), ha="right", va="center", fontsize=8.5, fontweight="bold",
                style="italic" if t.startswith("V_") else "normal", color="#191919")
    ax.invert_yaxis(); ax.spines["left"].set_visible(False)
    ax.set_xlabel("% of target genomes"); ax.set_xlim(0, 100)
    ax.text(101, ypos_[0] - 1.1, "perfect\nmatch", fontsize=7, color=TEXT2, va="bottom")
    ax.legend(title="mismatches at binding site", ncol=6, fontsize=7.5, title_fontsize=8, loc="lower left",
              bbox_to_anchor=(0, 1.0), alignment="left")
    ax.set_title("Primer/probe binding-site variation across all target genomes", loc="left", pad=44)
    fig.savefig("binding_site_mismatches.png", dpi=200)

    # ---- multiplex compatibility ---------------------------------------------------
    olig = []
    for _, p in panel.iterrows():
        for o in "FRP":
            parts = str(p[o]).split(" / ")
            for k, sq in enumerate(parts, 1):
                olig.append((f"{label_fmt(p.target)} {o}{k if len(parts) > 1 else ''}", sq, p.tube))
    D = pd.DataFrame(index=[o[0] for o in olig], columns=[o[0] for o in olig], dtype=float)
    drows = []
    for (n1, s1, t1), (n2, s2, t2) in itertools.product(olig, olig):
        dg = primer3.calc_heterodimer(s1, s2, **THERMO).dg / 1000
        D.loc[n1, n2] = dg
        if n1 < n2 and t1 == t2:
            drows.append(dict(tube=t1, oligo_1=n1, oligo_2=n2, dimer_dg=round(dg, 2),
                              end_stability_dg=round(primer3.calc_end_stability(s1, s2, **THERMO).dg / 1000, 2),
                              flag=dg < -9))
    pd.DataFrame(drows).sort_values("dimer_dg").to_csv("multiplex_dimers.tsv", sep="\t", index=False)
    tubes = list(dict.fromkeys(o[2] for o in olig))
    sizes = [sum(o[2] == t for o in olig) for t in tubes]
    fig, axes = plt.subplots(1, len(tubes), figsize=(5.2 * len(tubes), 5.6),
                             gridspec_kw=dict(width_ratios=sizes))
    for ax, t in zip(np.atleast_1d(axes), tubes):
        names = [o[0] for o in olig if o[2] == t]
        sub_ = D.loc[names, names]
        mask = np.triu(np.ones_like(sub_, dtype=bool), k=1)
        ann = sub_.map(lambda v: f"{v:.1f}" if v <= -6 else "")
        sns.heatmap(sub_, mask=mask, cmap="Oranges_r", vmin=-14, vmax=0, square=True, linewidths=0.6,
                    linecolor="white", annot=ann, fmt="", annot_kws={"size": 6.5}, cbar=False, ax=ax)
        for r_, c_ in zip(*np.where((sub_.values < -9) & ~mask)):
            ax.add_patch(Rectangle((c_, r_), 1, 1, fill=False, ec="#191919", lw=1.6))
        ax.tick_params(labelsize=7, length=0)
        ax.set_title(f"tube {t}", loc="left", fontsize=10)
    cb = fig.colorbar(np.atleast_1d(axes)[-1].collections[0], ax=axes, shrink=0.6, pad=0.02)
    cb.set_label("heterodimer \u0394G (kcal/mol, 60 \u00b0C)")
    cb.ax.axhline(-9, color="#191919", lw=1.2); cb.ax.text(1.6, -9, "flag", va="center", fontsize=7,
                                                         transform=cb.ax.get_yaxis_transform())
    n_flag = sum(r["flag"] for r in drows)
    fig.suptitle(f"Multiplex compatibility: every oligo pair sharing a tube ({n_flag} pair{'s' if n_flag != 1 else ''} below "
                 f"\u22129 kcal/mol, boxed; values shown \u2264 \u22126)", x=0.01, ha="left", fontweight="bold")
    fig.savefig("multiplex_dimers.png", dpi=200)

    # ---- phylogeny + panel ---------------------------------------------------------
    draw_tree(a.tree, G, panel, pos, "phylogeny_panel.png")

    # ---- mock communities -----------------------------------------------------------
    mock = pd.read_csv(a.mock, sep="\t")
    by_label = G.groupby("label").accession.apply(sorted).to_dict()
    rng = random.Random(a.seed)
    mrows = []
    for _, m in mock.iterrows():
        comp = [(x.split(":")[0], float(x.split(":")[1])) for x in m.composition.split(",")]
        for rep in range(a.n_mock_reps):
            members = [(l, f, rng.choice(by_label[l])) for l, f in comp if l in by_label]
            for _, p in panel.iterrows():
                exp = any(g in grp.get(p.target, set()) for _, _, g in members)
                obs = any((p.assay_id, g) in pos for _, _, g in members)
                mrows.append(dict(community=m.community, rep=rep, target=p.target, channel=f"{p.tube}-{p.channel}",
                                  expected=exp, predicted=obs))
    MK = pd.DataFrame(mrows)
    MK.to_csv("mock_community_calls.tsv", sep="\t", index=False)
    S = MK.groupby(["community", "target"], sort=False).agg(predicted=("predicted", "mean"),
                                                            expected=("expected", "mean")).reset_index()
    S["agreement"] = MK.groupby(["community", "target"], sort=False).apply(
        lambda d: (d.expected == d.predicted).mean(), include_groups=False).values
    S.to_csv("mock_community_summary.tsv", sep="\t", index=False)
    pv = S.pivot(index="community", columns="target", values="predicted").reindex(
        index=mock.community, columns=panel.target) * 100
    ev = S.pivot(index="community", columns="target", values="expected").reindex(
        index=mock.community, columns=panel.target) * 100
    ann = pv.round(0).astype(int).astype(str) + " %\nexp. " + ev.round(0).astype(int).astype(str) + " %"
    fig, ax = plt.subplots(figsize=(10.5, 4.6))
    sns.heatmap(pv, cmap="Blues", vmin=0, vmax=100, annot=ann, fmt="", annot_kws={"size": 7.5},
                linewidths=2, linecolor="white", cbar_kws={"label": "replicates with positive channel (%)",
                                                           "shrink": 0.8}, ax=ax)
    ax.set_xticklabels([f"{label_fmt(t)}\ntube {tb} \u00b7 {c}" for t, tb, c in
                        zip(panel.target, panel.tube, panel.channel)], rotation=0, fontsize=7.5)
    for tl, t in zip(ax.get_xticklabels(), panel.target):
        tl.set_style("italic" if t.startswith("V_") else "normal")
    desc = mock.set_index("community").description.reindex(pv.index)
    ax.set_yticklabels([f"{c.split('_')[0]}  {d}" if len(d) <= 60 else f"{c.split('_')[0]}  {d[:58]}\u2026"
                        for c, d in desc.items()], rotation=0, fontsize=8)
    ax.tick_params(length=0)
    ax.set_xlabel(""); ax.set_ylabel("")
    ax.set_title(f"Mock communities ({a.n_mock_reps} random draws each): predicted vs. expected channel calls "
                 f"\n(agreement {S.agreement.mean() * 100:.1f} %)", loc="left")
    fig.tight_layout(); fig.savefig("mock_communities.png", dpi=200)


if __name__ == "__main__":
    main()
