#!/usr/bin/env python3
"""Self-contained HTML assay-design report (figures embedded as base64)."""
import argparse, base64, datetime, os
import pandas as pd

CSS = """
body{font-family:-apple-system,Segoe UI,Helvetica,Arial,sans-serif;max-width:1180px;margin:32px auto;padding:0 24px;
color:#191919;line-height:1.5}
h1{font-size:26px;margin-bottom:4px} h2{font-size:19px;margin-top:40px;border-bottom:1px solid #e5e5e5;padding-bottom:6px}
.sub{color:#666;margin-top:0} table{border-collapse:collapse;font-size:12px;margin:12px 0;width:100%}
th,td{border-bottom:1px solid #eee;padding:4px 8px;text-align:left;vertical-align:top} th{background:#f7f7f7}
td.seq{font-family:ui-monospace,Menlo,monospace;font-size:11px} img{max-width:100%;margin:10px 0}
.kpi{display:inline-block;margin:6px 24px 6px 0} .kpi b{display:block;font-size:24px} .kpi span{color:#666;font-size:12px}
.note{background:#f7f7f7;border-left:3px solid #257de0;padding:8px 14px;font-size:13px}
"""


def img(path, caption=""):
    if not os.path.exists(path):
        return ""
    b = base64.b64encode(open(path, "rb").read()).decode()
    return f'<figure><img src="data:image/png;base64,{b}"/><figcaption class="sub">{caption}</figcaption></figure>'


def table(df, seq_cols=()):
    h = "<table><tr>" + "".join(f"<th>{c}</th>" for c in df.columns) + "</tr>"
    for _, r in df.iterrows():
        h += "<tr>" + "".join(
            f'<td class="{"seq" if c in seq_cols else ""}">{(f"{v:.3f}" if isinstance(v, float) else v)}</td>'
            for c, v in r.items()) + "</tr>"
    return h + "</table>"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--qc", required=True); ap.add_argument("--mlst", required=True)
    ap.add_argument("--candidates", required=True); ap.add_argument("--out", default="report.html")
    a = ap.parse_args()
    qc = pd.read_csv(a.qc, sep="\t")
    mlst = pd.read_csv(a.mlst, sep="\t", dtype=str)
    panel = pd.read_csv("panel.tsv", sep="\t")
    perf = pd.read_csv("assay_performance.tsv", sep="\t")
    mock = pd.read_csv("mock_community_summary.tsv", sep="\t")
    dimers = pd.read_csv("multiplex_dimers.tsv", sep="\t")
    ml = pd.read_csv("ml_feature_importance.tsv", sep="\t")

    lab = qc.set_index("accession").label
    mlst["label"] = mlst.accession.map(lab)
    st = mlst[mlst.ST != "-"].groupby("label").ST.nunique()
    ds = qc.groupby(["role", "label"], sort=False).agg(genomes=("accession", "size"),
                                                       pass_qc=("qc_pass", "sum")).reset_index()
    ds["distinct_STs"] = ds.label.map(st).fillna("").astype(str).str.replace(r"\.0$", "", regex=True)

    k = lambda v, t: f'<div class="kpi"><b>{v}</b><span>{t}</span></div>'
    kpis = (k(int(qc.qc_pass.sum()), "QC-passed genomes") + k(qc.label.nunique(), "taxa") +
            k(perf.assay_id.nunique(), "candidate assays screened") + k(len(panel), "assays in final panel") +
            k(f"{panel.inclusivity.min():.1%}", "worst panel inclusivity") +
            k(f"{panel.exclusivity.min():.2%}", "worst panel exclusivity"))

    top = perf[perf.rank_in_target <= 3][["target", "rank_in_target", "assay_id", "gene", "product", "amplicon_len",
                                          "inclusivity", "exclusivity", "perfect_match_inclusivity",
                                          "STs_detected", "false_positive_taxa", "conserved_fraction", "score"]]
    mlsum = ml[ml["rank"] <= 20].groupby("target").agg(cv_balanced_accuracy=("cv_balanced_accuracy", "first"),
                                                        top20_also_rule_based=("rule_based_marker", "sum")).reset_index()
    html = f"""<!DOCTYPE html><html><head><meta charset="utf-8"><title>Vibrio multiplex qPCR assay design report</title>
<style>{CSS}</style></head><body>
<h1>Vibrio multiplex real-time PCR: in-silico assay design report</h1>
<p class="sub">Generated {datetime.date.today()} by vibrio-diagnostic-assay-design (Nextflow)</p>
{kpis}
<div class="note">All results are <b>in-silico predictions</b> from public genomes. They prioritise designs for wet-lab
verification; they do not establish analytical sensitivity, LoD or Ct values.</div>

<h2>1. Recommended 6-plex panel</h2>
{table(panel[["tube", "channel", "target", "gene", "F", "R", "P", "amplicon_len", "inclusivity", "exclusivity",
              "STs_detected", "false_positive_taxa"]], seq_cols=("F", "R", "P"))}
{img("phylogeny_panel.png", "Core-genome ML tree of all Vibrionaceae genomes; columns show predicted positive calls of each panel assay.")}

<h2>2. Genome collection and QC</h2>
{table(ds)}
{img("ani_heatmap.png", "Mean pairwise ANI between taxa (skani). Genomes with median ANI < 95 % to their own species were removed.")}

<h2>3. Diagnostic target discovery</h2>
{img("specificity_landscape.png", "Each dot is a pan-genome protein cluster. Coloured: selected candidate markers; rings: random-forest top-20 features.")}
<p>Random-forest cross-check (5-fold CV) and agreement of its top-20 features with rule-based markers:</p>{table(mlsum)}
{img("marker_prevalence_heatmap.png", "Prevalence of each candidate marker in every taxon.")}

<h2>4. Candidate assays: inclusivity / exclusivity</h2>
{img("candidate_assays.png")}
{table(top)}
{img("stringency_grid.png", "Sensitivity of predictions to in-silico PCR stringency (screening parameters, not PCR conditions).")}
{img("binding_site_mismatches.png", "Mismatch counts at the primer/probe binding site in each target genome.")}

<h2>5. Multiplex compatibility</h2>
{img("multiplex_dimers.png")}
<p>Most stable within-tube oligo pairs (flag = dG &lt; -9 kcal/mol):</p>{table(dimers.head(10))}

<h2>6. Mock communities</h2>
{img("mock_communities.png")}
{table(mock)}
</body></html>"""
    open(a.out, "w").write(html)


if __name__ == "__main__":
    main()
