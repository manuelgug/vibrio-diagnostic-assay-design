#!/usr/bin/env python3
"""Genome QC: independent species verification with skani ANI.

A genome passes if its median ANI to genomes carrying the same species label is
>= --min_ani (95 %, the prokaryotic species boundary). Mislabelled NCBI genomes
are a classic cause of false inclusivity/exclusivity results, so they are removed
before any marker discovery. Also writes a species-level mean-ANI heatmap.
"""
import argparse
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt, seaborn as sns
import os, sys
sys.path.insert(0, os.path.dirname(__file__))
from plotstyle import apply_style, label_fmt


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--assemblies", required=True)
    ap.add_argument("--skani", required=True, help="skani triangle -E edge list")
    ap.add_argument("--min_ani", type=float, default=95.0)
    a = ap.parse_args()
    apply_style()

    meta = pd.read_csv(a.assemblies, sep="\t")
    e = pd.read_csv(a.skani, sep="\t")
    acc = lambda p: os.path.basename(p).replace(".fna", "")
    e["q"] = e.Ref_file.map(acc); e["r"] = e.Query_file.map(acc)
    e = pd.concat([e[["q", "r", "ANI"]], e[["r", "q", "ANI"]].rename(columns={"r": "q", "q": "r"})])
    lab = meta.set_index("accession").label
    e["lq"] = e.q.map(lab); e["lr"] = e.r.map(lab)

    same = e[e.lq == e.lr].groupby("q").ANI.median()
    meta["median_ani_same_label"] = meta.accession.map(same)
    n_lab = meta.label.map(meta.label.value_counts())
    meta["qc_pass"] = (meta.median_ani_same_label >= a.min_ani) | (n_lab < 3)
    meta["qc_reason"] = np.where(meta.qc_pass, "", "median ANI to own species < %.0f%%" % a.min_ani)
    meta.to_csv("genome_qc.tsv", sep="\t", index=False)
    meta[meta.qc_pass].to_csv("genomes_pass.tsv", sep="\t", index=False)
    print(f"QC: {meta.qc_pass.sum()}/{len(meta)} genomes pass", file=sys.stderr)

    # species x species mean ANI (pairs below skani's ~80 % detection floor -> NaN)
    order = meta.drop_duplicates("label").label.tolist()
    m = e[(e.lq.notna()) & (e.lr.notna()) & (e.q != e.r)].groupby(["lq", "lr"]).ANI.mean().unstack()
    m = m.reindex(index=order, columns=order)
    vib = [l for l in order if l.startswith("V_") or l in ("Grimontia_hollisae", "Photobacterium_damselae")]
    m = m.loc[vib, vib]
    fig, ax = plt.subplots(figsize=(9, 7.5))
    sns.heatmap(m, cmap="mako_r", vmin=75, vmax=100, annot=True, fmt=".0f", annot_kws={"size": 7},
                linewidths=0.5, linecolor="white", cbar_kws={"label": "mean ANI (%)", "shrink": 0.7}, ax=ax)
    ax.set_xticklabels([label_fmt(t.get_text()) for t in ax.get_xticklabels()], rotation=45, ha="right")
    ax.set_yticklabels([label_fmt(t.get_text()) for t in ax.get_yticklabels()], rotation=0)
    ax.set_xlabel(""); ax.set_ylabel("")
    ax.set_title("Genome relatedness of targets and near neighbours (skani ANI)\nblank = below ~80 % ANI", loc="left")
    fig.tight_layout(); fig.savefig("ani_heatmap.png", dpi=200)


if __name__ == "__main__":
    main()
