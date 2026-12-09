#!/usr/bin/env python3
"""Sequence-based truth for toxin targets.

Annotation alone misses toxin genes that are pseudogenised, split across contigs or
annotated under a different product name - but PCR detects DNA, so those genomes are
true targets. Every allele extracted for a toxin marker is BLASTed against all genomes;
a genome is a carrier if any allele hits with >= --min_id identity over >= --min_cov of
its length. Annotation-based carriers are kept (union). Species groups pass through.
"""
import argparse, subprocess, sys
import pandas as pd

ap = argparse.ArgumentParser()
ap.add_argument("--groups", required=True); ap.add_argument("--candidates", required=True)
ap.add_argument("--db", required=True); ap.add_argument("--fasta", nargs="+", required=True)
ap.add_argument("--min_id", type=float, default=90); ap.add_argument("--min_cov", type=float, default=50)
ap.add_argument("--threads", type=int, default=4)
a = ap.parse_args()

groups = pd.read_csv(a.groups, sep="\t")
cand = pd.read_csv(a.candidates, sep="\t")
tox = cand[cand.marker_type == "toxin"].set_index("marker_id").target.to_dict()
rows, log = [], []
for f in a.fasta:
    mid = f.rsplit("/", 1)[-1].removesuffix(".fna")
    if mid not in tox:
        continue
    out = subprocess.run(["blastn", "-query", f, "-db", a.db, "-perc_identity", str(a.min_id),
                          "-qcov_hsp_perc", str(a.min_cov), "-max_target_seqs", "100000", "-num_threads",
                          str(a.threads), "-outfmt", "6 qseqid sseqid pident length"],
                         check=True, capture_output=True, text=True).stdout
    hits = {l.split("\t")[1].replace("lcl|", "").split("__")[0] for l in out.splitlines() if l}
    before = set(groups[groups.group == tox[mid]].genome)
    rows += [(tox[mid], g) for g in sorted(hits - before)]
    log.append(dict(target=tox[mid], annotation_carriers=len(before), blast_carriers=len(hits),
                    added_by_sequence=len(hits - before), annotation_only=len(before - hits)))
out = pd.concat([groups, pd.DataFrame(rows, columns=["group", "genome"])]).drop_duplicates()
out.to_csv("target_groups_refined.tsv", sep="\t", index=False)
pd.DataFrame(log).to_csv("toxin_carriers.tsv", sep="\t", index=False)
print(pd.DataFrame(log).to_string(), file=sys.stderr)
