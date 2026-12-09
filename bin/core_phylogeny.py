#!/usr/bin/env python3
"""Core-genome ML phylogeny of the Vibrionaceae genomes.

Randomly samples --n_genes clusters that are single-copy in >= 95 % of
Vibrionaceae genomes, aligns each with MAFFT, concatenates (missing genes =
gaps) and infers a maximum-likelihood tree with IQ-TREE 2 (GTR+G, fast mode).
"""
import argparse, os, random, subprocess, sys
from concurrent.futures import ThreadPoolExecutor
import pandas as pd
from Bio import SeqIO

VIBRIONACEAE = ("V_", "Grimontia", "Photobacterium")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--genomes", required=True); ap.add_argument("--genes", required=True)
    ap.add_argument("--presence", required=True); ap.add_argument("--genome_dir", required=True)
    ap.add_argument("--n_genes", type=int, default=80); ap.add_argument("--min_single_copy", type=float, default=0.95)
    ap.add_argument("--threads", type=int, default=4); ap.add_argument("--seed", type=int, default=42)
    a = ap.parse_args()

    g = pd.read_csv(a.genomes, sep="\t")
    accs = g[g.label.str.startswith(VIBRIONACEAE)].accession.tolist()
    pres = pd.read_csv(a.presence, sep="\t")
    pres = pres[pres.genome.isin(accs)]
    sc = pres[pres.copies == 1].groupby("cluster").genome.nunique() / len(accs)
    core = sorted(sc[sc >= a.min_single_copy].index)
    random.Random(a.seed).shuffle(core)
    core = core[: a.n_genes]
    print(f"{len(accs)} Vibrionaceae genomes; {len(sc[sc >= a.min_single_copy])} single-copy core clusters; "
          f"using {len(core)}", file=sys.stderr)

    genes = pd.read_csv(a.genes, sep="\t")
    genes = genes[genes.cluster.isin(core) & genes.genome.isin(accs)]
    genes = genes.drop_duplicates(["cluster", "genome"])
    os.makedirs("core", exist_ok=True)
    fh = {c: open(f"core/{c}.fna", "w") for c in core}
    for acc, sub in genes.groupby("genome"):
        contigs = set(sub.contig)
        seqs = {r.id: r.seq for r in SeqIO.parse(os.path.join(a.genome_dir, f"{acc}.fna"), "fasta") if r.id in contigs}
        for _, h in sub.iterrows():
            s = seqs[h.contig][h.start - 1:h.end]
            fh[h.cluster].write(f">{acc}\n{s.reverse_complement() if h.strand == '-' else s}\n")
    for f in fh.values():
        f.close()

    def align(c):
        out = subprocess.run(["mafft", "--auto", "--thread", "1", "--quiet", f"core/{c}.fna"],
                             check=True, capture_output=True, text=True).stdout
        return c, {r.id: str(r.seq) for r in SeqIO.parse(__import__("io").StringIO(out), "fasta")}
    with ThreadPoolExecutor(a.threads) as ex:
        alns = dict(ex.map(align, core))

    concat = {acc: [] for acc in accs}
    for c in core:
        L = len(next(iter(alns[c].values())))
        for acc in accs:
            concat[acc].append(alns[c].get(acc, "-" * L))
    with open("core_genome.aln.fna", "w") as out:
        for acc, parts in concat.items():
            out.write(f">{acc}\n{''.join(parts)}\n")
    subprocess.run(["iqtree2", "-s", "core_genome.aln.fna", "-m", "GTR+G", "-fast", "-T", str(a.threads),
                    "--seed", str(a.seed), "-pre", "core_genome", "-quiet", "-redo"], check=True)


if __name__ == "__main__":
    main()
