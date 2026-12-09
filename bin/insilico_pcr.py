#!/usr/bin/env python3
"""In-silico PCR of primer/probe sets against a genome BLAST database.

1. blastn-short (word 7, ungapped) finds candidate binding sites for every oligo.
2. Each hit is extended to the full oligo length on the genome, so terminal
   mismatches (which local alignment would trim) are counted, both overall and
   within the 3'-terminal 5 nt (the region that controls polymerase extension).
3. The duplex Tm of each oligo with its actual binding site is computed with
   primer3 nearest-neighbour thermodynamics (mismatches included).
4. Forward/reverse sites in convergent orientation on the same contig within
   --max_amplicon form a predicted product; the best probe site inside it is
   recorded. Everything up to --max_mm mismatches is reported, so downstream
   evaluation can sweep stringency without re-running BLAST.
"""
import argparse, collections, gzip, subprocess, sys
import pandas as pd, primer3
from Bio import SeqIO

THERMO = dict(mv_conc=50, dv_conc=3.0, dntp_conc=0.8, dna_conc=250)
COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")
rc = lambda s: s.translate(COMP)[::-1]
THREE_PRIME = 5


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--assays", required=True); ap.add_argument("--db", required=True)
    ap.add_argument("--fasta", required=True)
    ap.add_argument("--max_mm", type=int, default=4); ap.add_argument("--max_amplicon", type=int, default=2000)
    ap.add_argument("--threads", type=int, default=4)
    a = ap.parse_args()

    assays = pd.read_csv(a.assays, sep="\t")
    oligos = {}
    with open("oligos.fa", "w") as fh:
        for _, r in assays.iterrows():
            for k in "FRP":
                oligos[f"{r.assay_id}|{k}"] = r[k].upper()
                fh.write(f">{r.assay_id}|{k}\n{r[k]}\n")
    print(f"{len(assays)} assays, {len(oligos)} oligos", file=sys.stderr)

    cmd = ["blastn", "-task", "blastn-short", "-query", "oligos.fa", "-db", a.db, "-word_size", "7",
           "-evalue", "30000", "-ungapped", "-dust", "no", "-soft_masking", "false",
           "-max_target_seqs", "1000000", "-num_threads", str(a.threads),
           "-outfmt", "6 qseqid sseqid qstart qend sstart send nident length"]
    proc = subprocess.Popen(cmd, stdout=subprocess.PIPE, text=True)

    idx = SeqIO.index(a.fasta, "fasta")
    cache = {}
    def contig(cid):
        if cid not in cache:
            cache[cid] = str(idx[cid].seq).upper()
        return cache[cid]

    sites = {}
    for line in proc.stdout:
        q, s, qs, qe, ss, se, nid, alen = line.split("\t")
        qs, qe, ss, se, nid = int(qs), int(qe), int(ss), int(se), int(nid)
        olig = oligos[q]; L = len(olig)
        if int(alen) - nid > a.max_mm:
            continue  # quick reject: already too many mismatches inside the HSP
        s = s.replace("lcl|", "")
        seq = contig(s)
        if ss <= se:   # oligo matches + strand, 5'->3' left to right
            lo = ss - (qs - 1); hi = lo + L - 1; strand = "+"
            if lo < 1 or hi > len(seq):
                continue
            site = seq[lo - 1:hi]
        else:          # oligo matches - strand
            hi = ss + (qs - 1); lo = hi - L + 1; strand = "-"
            if lo < 1 or hi > len(seq):
                continue
            site = rc(seq[lo - 1:hi])
        mm = [i for i in range(L) if olig[i] != site[i]]
        if len(mm) > a.max_mm:
            continue
        key = (q, s, lo, strand)
        if key in sites:
            continue
        mm3 = sum(1 for i in mm if i >= L - THREE_PRIME)
        sites[key] = dict(oligo=q, assay_id=q.rsplit("|", 1)[0], role=q[-1], contig=s,
                          genome=s.split("__")[0], lo=lo, hi=hi, strand=strand,
                          mm=len(mm), mm3p=mm3, site=site)
    proc.wait()
    if proc.returncode:
        sys.exit("blastn failed")

    tm_cache = {}
    for v in sites.values():
        k = (oligos[v["oligo"]], v["site"])
        if k not in tm_cache:
            tm_cache[k] = primer3.calc_heterodimer(k[0], rc(k[1]), **THERMO).tm
        v["tm"] = round(tm_cache[k], 2)
    S = pd.DataFrame(sites.values())
    if S.empty:
        S = pd.DataFrame(columns=["oligo", "assay_id", "role", "contig", "genome", "lo", "hi", "strand",
                                  "mm", "mm3p", "site", "tm"])
    S.to_csv("oligo_sites.tsv.gz", sep="\t", index=False)
    print(f"{len(S)} binding sites with <= {a.max_mm} mismatches", file=sys.stderr)

    # ---- pair primers into products --------------------------------------------
    prods = []
    for (assay, cid), grp in S.groupby(["assay_id", "contig"]):
        prim = grp[grp.role.isin(["F", "R"])]
        fwd = prim[prim.strand == "+"]; rev = prim[prim.strand == "-"]
        probes = grp[grp.role == "P"]
        for _, f in fwd.iterrows():
            for _, r in rev.iterrows():
                if f.role == r.role:
                    continue  # single-primer artefacts are not scored here
                size = r.hi - f.lo + 1
                if size < 1 or size > a.max_amplicon:
                    continue
                inside = probes[(probes.lo >= f.lo) & (probes.hi <= r.hi)]
                pF, pR = (f, r) if f.role == "F" else (r, f)
                prods.append(dict(assay_id=assay, genome=f.genome, contig=cid, start=f.lo, end=r.hi,
                                  length=size, F_mm=pF.mm, R_mm=pR.mm, F_3p_mm=pF.mm3p, R_3p_mm=pR.mm3p,
                                  F_tm=pF.tm, R_tm=pR.tm,
                                  P_mm=int(inside.mm.min()) if len(inside) else 99,
                                  P_tm=float(inside.tm.max()) if len(inside) else 0.0))
    P = pd.DataFrame(prods, columns=["assay_id", "genome", "contig", "start", "end", "length", "F_mm", "R_mm",
                                     "F_3p_mm", "R_3p_mm", "F_tm", "R_tm", "P_mm", "P_tm"])
    P.to_csv("pcr_products.tsv.gz", sep="\t", index=False)
    print(f"{len(P)} predicted products in {P.genome.nunique()} genomes", file=sys.stderr)


if __name__ == "__main__":
    main()
