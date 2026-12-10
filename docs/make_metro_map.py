#!/usr/bin/env python3
"""Workflow metro map -> docs/img/metro_map.{png,svg}. Stations mirror the processes in main.nf."""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from metro import Metro  # noqa: E402

m = Metro({
    "sp":   ("#2470d8", "species assays"),
    "tox":  ("#7048e8", "toxin-gene assays"),
    "phy":  ("#0ca678", "core-genome phylogeny"),
    "mlst": ("#f2711c", "sequence typing"),
})
YT, YS, YP, YM = 0.0, 1.4, 2.8, 4.2
YQ = 2.1                       # QC bundle (species, phylogeny, typing)

m.input("in", 0.0, YQ, "assemblies.tsv", "388 genomes, 23 taxa\nNCBI Datasets")
m.stop("qc", 2.7, YQ, "Species QC", "skani ANI ≥ 95 %", label="above")
m.stop("pan", 5.4, YQ - 0.075, "Pan-genome", "MMseqs2 on\nPGAP proteins", fan_pad=1.05)
m.input("toxin", 5.4, YT, "toxin_markers.tsv", "tdh · trh · ctxA", label="left")
m.stop("st", 7.4, YM, "7-locus MLST", "mlst · PubMLST")
m.hub("disc", 8.4, (YT, YS), "Marker discovery", "specificity rules\n+ random forest")
m.hub("design", 11.2, (YT, YS), "Assay design", "MAFFT consensus\nprimer3 TaqMan")
m.hub("pcr", 14.0, (YT, YS), "In-silico PCR", "BLAST + NN Tm\nall 388 genomes")
m.stop("truth", 16.6, YT, "Toxin carrier truth", "BLAST of all alleles")
m.stop("tree", 16.6, YP, "Core-genome tree", "80 single-copy genes\nIQ-TREE 2")
m.hub("ev", 19.2, (YT, YM), "Evaluation", "stringency grid · multiplex\nmock communities")
m.output("out", 21.6, YS, "panel.tsv", "+ HTML report\nand figures")

m.route("tox", ["toxin", "disc", "design", "pcr", "truth", "ev"], YT)
m.route("sp", ["in", "qc", "pan", "disc", "design", "pcr", "ev", "out"], YS)
m.route("phy", ["in", "qc", "pan", "tree", "ev"], YP)
m.route("mlst", ["in", "qc", "st", "ev"], YM)

m.phase(-1.3, 4.1, "1 · Genomes & QC")
m.phase(4.1, 9.8, "2 · Discovery & typing")
m.phase(9.8, 12.6, "3 · Assay design")
m.phase(12.6, 20.4, "4 · In-silico validation")
m.phase(20.4, 23.0, "5 · Panel")

out = os.path.join(os.path.dirname(os.path.abspath(__file__)), "img")
os.makedirs(out, exist_ok=True)
m.render(os.path.join(out, "metro_map"))
