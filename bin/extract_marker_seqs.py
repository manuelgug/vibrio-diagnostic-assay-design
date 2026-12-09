#!/usr/bin/env python3
"""Extract the nucleotide sequence of every candidate marker from each genome of its
target group (one copy per genome, CDS orientation) -> <marker_id>.fna"""
import argparse, os
import pandas as pd
from Bio import SeqIO
from Bio.Seq import Seq

ap = argparse.ArgumentParser()
ap.add_argument("--candidates", required=True); ap.add_argument("--groups", required=True)
ap.add_argument("--genes", required=True); ap.add_argument("--genome_dir", required=True)
a = ap.parse_args()

cand = pd.read_csv(a.candidates, sep="\t")
grp = pd.read_csv(a.groups, sep="\t")
genes = pd.read_csv(a.genes, sep="\t")
genes = genes[genes.cluster.isin(cand.cluster)]
need = {}  # genome -> list of (marker_id, contig, start, end, strand)
for _, c in cand.iterrows():
    members = set(grp[grp.group == c.target].genome)
    hits = genes[(genes.cluster == c.cluster) & genes.genome.isin(members)].drop_duplicates("genome")
    for _, h in hits.iterrows():
        need.setdefault(h.genome, []).append((c.marker_id, h.contig, h.start, h.end, h.strand))
out = {m: open(f"{m}.fna", "w") for m in cand.marker_id}
for genome, items in need.items():
    contigs = {i[1] for i in items}
    seqs = {r.id: r.seq for r in SeqIO.parse(os.path.join(a.genome_dir, f"{genome}.fna"), "fasta") if r.id in contigs}
    for m, contig, s, e, strand in items:
        sub = seqs[contig][s - 1:e]
        if strand == "-":
            sub = sub.reverse_complement()
        out[m].write(f">{genome}\n{sub}\n")
for fh in out.values():
    fh.close()
