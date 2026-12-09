#!/usr/bin/env python3
"""Diagnostic target discovery on the pan-genome.

Species markers (rule-based): clusters present in >= --min_prev of target genomes,
absent (<= --max_nontarget_prev) from every non-target genome, mostly single-copy,
long enough for a qPCR amplicon and not annotated as mobile elements. Candidates
are pre-ranked by protein-level conservation (unique protein variants / genome),
then passed to alignment + primer design.

Toxin / virulence markers: taken from assets/toxin_markers.tsv by product regex;
their "target group" is every genome carrying the gene, irrespective of species
(species ID != toxigenic potential).

ML cross-check: a random forest trained on gene presence/absence for each target
species; its top-ranked features are compared with the rule-based markers.
"""
import argparse, re, sys, os
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt, seaborn as sns
from sklearn.ensemble import RandomForestClassifier
from sklearn.model_selection import cross_val_score, StratifiedKFold
sys.path.insert(0, os.path.dirname(__file__))
from plotstyle import apply_style, label_fmt, color_for, TARGET_COLORS

MOBILE = re.compile(r"transposase|integrase|phage|recombinase|plasmid|conjugal|resolvase|"
                    r"mobile|insertion element|IS\d|relaxase|tail fiber|capsid", re.I)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--genomes", required=True)
    ap.add_argument("--presence", required=True)
    ap.add_argument("--genes", required=True)
    ap.add_argument("--clusters", required=True)
    ap.add_argument("--toxins", required=True)
    ap.add_argument("--min_prev", type=float, default=0.98)
    ap.add_argument("--max_nontarget_prev", type=float, default=0.0)
    ap.add_argument("--min_len", type=int, default=300)
    ap.add_argument("--min_single_copy", type=float, default=0.95)
    ap.add_argument("--n_candidates", type=int, default=8)
    ap.add_argument("--seed", type=int, default=42)
    a = ap.parse_args()
    apply_style()

    g = pd.read_csv(a.genomes, sep="\t")
    pres = pd.read_csv(a.presence, sep="\t")
    genes = pd.read_csv(a.genes, sep="\t", usecols=["genome", "cluster", "protein"])
    clus = pd.read_csv(a.clusters, sep="\t").set_index("cluster")
    tox = pd.read_csv(a.toxins, sep="\t")
    pres = pres[pres.genome.isin(g.accession)]
    M = pres.pivot_table(index="genome", columns="cluster", values="copies", fill_value=0)
    M = M.reindex(g.accession).fillna(0)
    P = (M > 0)
    lab = g.set_index("accession").label.reindex(M.index)
    role = g.set_index("accession").role.reindex(M.index)
    targets = g[g.role == "target"].label.unique().tolist()

    groups, cand, scores, ml_rows = [], [], [], []
    for t in targets:
        is_t = (lab == t).values
        nn = (role == "near_neighbour").values
        s = pd.DataFrame({
            "prev_target": P[is_t].mean(),
            "prev_nontarget": P[~is_t].mean(),
            "prev_near_neighbour": P[nn].mean(),
            "single_copy": (M[is_t] == 1).sum() / P[is_t].sum().clip(lower=1),
        })
        s = s.join(clus[["gene", "product", "mean_len_nt"]])
        tg = genes[genes.genome.isin(M.index[is_t])]
        s["protein_variants_per_genome"] = tg.groupby("cluster").protein.nunique() / is_t.sum()
        s["mobile_like"] = s["product"].fillna("").str.contains(MOBILE)
        s["target"] = t
        scores.append(s.reset_index())
        ok = s[(s.prev_target >= a.min_prev) & (s.prev_nontarget <= a.max_nontarget_prev)
               & (s.mean_len_nt >= a.min_len) & (s.single_copy >= a.min_single_copy) & ~s.mobile_like]
        ok = ok.sort_values(["prev_target", "protein_variants_per_genome", "single_copy"],
                            ascending=[False, True, False])
        print(f"{t}: {len(ok)} species-specific clusters pass rule-based filters", file=sys.stderr)
        top = ok.head(a.n_candidates).reset_index()
        top["marker_type"] = "species"
        cand.append(top)
        groups += [(t, acc) for acc in M.index[is_t]]

        # ---- ML cross-check: random forest on variable clusters -----------------
        var = P.columns[(P.mean() > 0.01) & (P.mean() < 0.99)]
        X, y = P[var].values.astype(np.uint8), is_t.astype(int)
        rf = RandomForestClassifier(n_estimators=300, max_features="sqrt", class_weight="balanced",
                                    random_state=a.seed, n_jobs=-1)
        cv = StratifiedKFold(5, shuffle=True, random_state=a.seed)
        bacc = cross_val_score(rf, X, y, cv=cv, scoring="balanced_accuracy").mean()
        rf.fit(X, y)
        imp = pd.Series(rf.feature_importances_, index=var).sort_values(ascending=False).head(50)
        for rank, (c, v) in enumerate(imp.items(), 1):
            ml_rows.append(dict(target=t, rank=rank, cluster=c, importance=v, cv_balanced_accuracy=bacc,
                                rule_based_marker=c in ok.index, gene=clus.loc[c, "gene"],
                                product=clus.loc[c, "product"]))

    # ---- toxin / virulence markers ---------------------------------------------
    for _, r in tox.iterrows():
        hit = clus[clus["product"].fillna("").str.contains(r.product_regex, regex=True)]
        if hit.empty:
            print(f"toxin {r.marker}: no cluster matches", file=sys.stderr); continue
        c = hit.n_genomes.idxmax()   # design on the most common allele cluster ...
        hit = hit[hit.index.isin(P.columns)]
        carriers = M.index[P[hit.index].any(axis=1)]   # ... but every allele counts as a target
        print(f"toxin {r.marker}: design on {c} ({clus.loc[c, 'product']}); {len(hit)} allele cluster(s), "
              f"{len(carriers)} carrier genomes", file=sys.stderr)
        groups += [(r.marker, acc) for acc in carriers]
        cand.append(pd.DataFrame([dict(cluster=c, target=r.marker, marker_type="toxin",
                                       gene=r.marker, product=clus.loc[c, "product"],
                                       prev_target=1.0, prev_nontarget=0.0,
                                       mean_len_nt=clus.loc[c, "mean_len_nt"])]))

    cand = pd.concat(cand, ignore_index=True)
    cand.insert(0, "marker_id", [f"{t}__{c}" for t, c in zip(cand.target, cand.cluster)])
    cand.to_csv("marker_candidates.tsv", sep="\t", index=False)
    pd.DataFrame(groups, columns=["group", "genome"]).to_csv("target_groups.tsv", sep="\t", index=False)
    scores = pd.concat(scores, ignore_index=True)
    scores.to_csv("cluster_specificity.tsv.gz", sep="\t", index=False)
    ml = pd.DataFrame(ml_rows); ml.to_csv("ml_feature_importance.tsv", sep="\t", index=False)

    # ---- Figure: specificity landscape (full range + zoom on the ideal corner) -----
    fig, axes = plt.subplots(1, len(targets), figsize=(4.4 * len(targets), 4.2), sharey=True)
    for ax, t in zip(np.atleast_1d(axes), targets):
        s = scores[scores.target == t]
        sm = s[s.cluster.isin(ml[(ml.target == t) & (ml["rank"] <= 20)].cluster)]
        sc = s[s.cluster.isin(cand[cand.target == t].cluster)]
        ins = ax.inset_axes([0.42, 0.22, 0.54, 0.54])
        for a_, big in ((ax, False), (ins, True)):
            a_.scatter(s.prev_nontarget, s.prev_target, s=7 if big else 4, c="#cfcfcf", lw=0, rasterized=True,
                       label="all gene clusters")
            a_.scatter(sm.prev_nontarget, sm.prev_target, s=46 if big else 26, facecolor="none",
                       edgecolor="#191919", lw=0.9, label="random-forest top-20")
            a_.scatter(sc.prev_nontarget, sc.prev_target, s=34 if big else 22, c=TARGET_COLORS[t],
                       edgecolor="white", lw=0.8, zorder=3, label=f"selected markers (n={len(sc)})")
        ins.set_xlim(-0.004, 0.08); ins.set_ylim(0.9, 1.006)
        lo = sc.prev_target.min() * 100
        rng_ = "100" if lo > 99.95 else f"{lo:.0f}\u2013100"
        ins.annotate(f"{len(sc)} selected markers, all here:\n{rng_} % of "
                     f"targets, 0 non-targets", xy=(0, sc.prev_target.min()), xytext=(0.014, 0.925), fontsize=7,
                     color="#191919", bbox=dict(fc="white", ec="none", pad=1),
                     arrowprops=dict(arrowstyle="-", color="#666666", lw=0.7))
        ins.axvspan(-0.004, 0, color=TARGET_COLORS[t], alpha=0.08, lw=0)
        ins.tick_params(labelsize=6.5); ins.set_title("zoom", fontsize=7, loc="left", color="#666666",
                                                     fontweight="normal")
        for sp in ins.spines.values():
            sp.set_visible(True); sp.set_color("#bbbbbb")
        ax.indicate_inset_zoom(ins, edgecolor="#999999")
        acc = ml[ml.target == t].cv_balanced_accuracy.iloc[0]
        ax.set_title(label_fmt(t), style="italic", loc="left")
        ax.text(0.98, 0.03, f"RF 5-fold balanced acc. {acc:.3f}", transform=ax.transAxes, ha="right",
                fontsize=7.5, color="#666666")
        ax.set_xlabel("prevalence in non-target genomes")
        ax.set_xlim(-0.03, 1.03); ax.set_ylim(-0.03, 1.06)
    np.atleast_1d(axes)[0].set_ylabel("prevalence in target genomes")
    fig.suptitle("Pan-genome specificity landscape: one dot per gene cluster; ideal markers sit top-left",
                 x=0.01, ha="left", fontweight="bold")
    h_, l_ = np.atleast_1d(axes)[0].get_legend_handles_labels()
    fig.tight_layout(rect=(0, 0.06, 1, 1))
    fig.legend(h_, [x.split(" (n=")[0] for x in l_], loc="lower center", ncol=3, fontsize=8, markerscale=1.3)
    fig.savefig("specificity_landscape.png", dpi=200)

    # ---- Figure: marker prevalence heatmap across all taxa ----------------------
    order = g.drop_duplicates("label").label.tolist()
    rows, names = [], []
    for _, r in cand.iterrows():
        rows.append(P[r.cluster].groupby(lab).mean().reindex(order))
        nm = r.gene if isinstance(r.gene, str) and r.gene else (r["product"] if isinstance(r["product"], str) else r.cluster)
        tag = label_fmt(r.target) if r.marker_type == "species" else f"toxin {r.target}"
        names.append(f"{tag} | {r.cluster} {nm[:34]}")
    H = pd.DataFrame(rows, index=names)
    H.columns = [label_fmt(c) for c in H.columns]
    fig, ax = plt.subplots(figsize=(11, 0.26 * len(H) + 2.2))
    sns.heatmap(H, cmap="Blues", vmin=0, vmax=1, linewidths=0.4, linecolor="white",
                cbar_kws={"label": "fraction of genomes carrying the gene", "shrink": 0.6}, ax=ax)
    ax.set_xticklabels(ax.get_xticklabels(), rotation=50, ha="right", style="italic")
    ax.set_ylabel(""); ax.set_title("Candidate marker distribution across target, near-neighbour and background taxa",
                                    loc="left")
    fig.tight_layout(); fig.savefig("marker_prevalence_heatmap.png", dpi=200)


if __name__ == "__main__":
    main()
