# vibrio-diagnostic-assay-design

[![CI](https://github.com/manuelgug/vibrio-diagnostic-assay-design/actions/workflows/ci.yml/badge.svg)](https://github.com/manuelgug/vibrio-diagnostic-assay-design/actions/workflows/ci.yml)
![Nextflow](https://img.shields.io/badge/nextflow-%E2%89%A525.04-23aa62)
![License](https://img.shields.io/badge/license-MIT-blue)

**From public genomes to an experimentally testable multiplex real-time PCR panel** for the three seafood-borne
pathogenic vibrios (*V. parahaemolyticus*, *V. vulnificus*, *V. cholerae*) plus their toxin genes (*ctxA*, *tdh*, *trh*).
It's a single, reproducible Nextflow workflow: genome retrieval, species QC, pan-genome marker discovery,
TaqMan primer/probe design, in-silico inclusivity/exclusivity and multiplex compatibility.

![workflow](docs/img/metro_map.png)

## Key results

**388 QC-passed genomes** (240 target, 100 near-neighbour *Vibrio*, 48 background) → 44 candidate assays on 24 de-novo
species markers + 3 toxin genes → a **2-tube × 3-dye panel**. It detects 100 % of genomes for 5 of 6 targets (*trh* 94.7 %),
with **zero predicted cross-reactions** (each species assay screened against 308 non-target genomes; robust across
a 540-setting stringency sweep).

| Tube | Dye | Target | Marker | Forward (5′→3′) | Reverse (5′→3′) | Probe (5′→3′) | Amplicon (bp) | Inclusivity | Exclusivity | STs |
|---|---|---|---|---|---|---|---|---|---|---|
| A | FAM | *V. parahaemolyticus* | putative pterin-binding protein | `GTATCACTCAGTTTGCTGCT` | `AAATCAGTGGTGTAGCTGGT` | `ACTGGAAGAGCTTCAATCTCTCCCA` | 137 | 100 % | 100 % | 38/38 |
| A | HEX | *tdh* | thermostable direct haemolysin | `GATGAGATATTGTTTGTTGTTCGAG` | `TCACAGTCATGTAGGATGTCA` | `AGGTCTCTGACTTTTGGACAAACCGT` | 178 | 100 % | 100 % | 10/10 |
| A | ROX | *trh* (3 allele sets) | TDH-related haemolysin | `CTGAATCACCAGTTAACGCA`<br>`CAGAGTCTCCAGTTCACGTA`<br>`CAATCGGTTTTCACAACTGC` | `GAGCCTGAAGTCGTGAAAAT`<br>`GAAAACCGATTGACCGTGTA`<br>`GAGCAGCCATCGTATAGTTG` | `TCGTTGATGACTACTGGACAAACCGA`<br>`TGGCGGACTATTGGACAAACCGAA`<br>`TAGGCGCTTAACCACTTTGAACCC` | 109 / 95 / 88 | 94.7 % | 100 % | 8/9 |
| B | FAM | *V. vulnificus* | isochorismate lyase | `TCGTTGAAGAAACCAGAAGC` | `CAGCTTTCACGTATCCCATT` | `TCGACTGGGAATCGACACTCTTGA` | 115 | 100 % | 100 % | 33/33 |
| B | HEX | *V. cholerae* | phenolic acid decarboxylase | `TATGATCAGGGTTGGCGTTA` | `TTTGATCTTTCACCCATCGC` | `TCGAGTCCATTCTGGGATTGTTGGT` | 103 | 100 % | 100 % | 29/29 |
| B | ROX | *ctxA* | cholera toxin subunit A | `GGTTATGGATTGGCAGGTTT` | `GATGATCTTGGAGCATTCCC` | `TGATGAATCCACGGCTCTTCCCTC` | 101 | 100 % | 100 % | 3/3 |

*Inclusivity/exclusivity for toxin assays are measured against gene carriers, not species. STs = 7-locus MLST
sequence types detected / present among target genomes.*

![phylogeny](results/evaluate_assays/phylogeny_panel.png)

**What the analysis surfaced**

* **Species ID ≠ toxigenic potential.** *ctxA* sits in 35 genomes, including CTXφ-positive *V. mimicus*. *tdh* is
  carried by 40, including *G. hollisae* and *V. mimicus*. Toxin channels must therefore be read **together with**
  the species channels, never as a substitute (see tree and mock community M5).
* **Annotation is not truth.** BLAST of every known allele found 7 toxin carriers that PGAP annotation missed
  (pseudogenes, genes split across contigs, divergent product names). Without that step they would have been scored
  as false positives.
* ***trh* needs allele-specific primers.** trh1/trh2 diversity leaves no 99 %-invariant region. The pipeline splits the
  alleles automatically and combines the best sets in one dye channel by greedy selection: 94.7 % of carriers
  (vs 68 % for the best single assay).
* **Multiplex risk flagged.** trh F3 × trh R2 forms a stable heterodimer (ΔG −12.3 kcal/mol at 60 °C) in tube A.
  Recommended: redesign the allele-3 set, or run it as a separate reaction.
* Every panel oligo binds with **0 mismatches** in 100 % of target genomes (trh: 79 %), so predictions don't change
  anywhere in the stringency sweep (0–4 mismatches, 0–2 at the 3′ end). These are robust designs, not ones that only
  pass under permissive settings.
* The marker discovery is independently supported: a random forest on gene presence/absence reaches 1.000 balanced
  accuracy (5-fold CV) for each species, and 13–18 of its top-20 features are rule-based markers.

| | |
|---|---|
| ![](results/discover_markers/specificity_landscape.png) | ![](results/evaluate_assays/candidate_assays.png) |
| ![](results/evaluate_assays/binding_site_mismatches.png) | ![](results/evaluate_assays/multiplex_dimers.png) |
| ![](results/evaluate_assays/mock_communities.png) | ![](results/genome_qc/ani_heatmap.png) |

Full report: [`results/report/assay_design_report.html`](results/report/assay_design_report.html)
(download and open locally). Tables: [`panel.tsv`](results/evaluate_assays/panel.tsv),
[`assay_performance.tsv`](results/evaluate_assays/assay_performance.tsv) (all 44 assays),
[`stringency_grid.tsv`](results/evaluate_assays/stringency_grid.tsv),
[`toxin_carriers.tsv`](results/toxin_carriers/toxin_carriers.tsv).

## Quick start

```bash
git clone https://github.com/manuelgug/vibrio-diagnostic-assay-design && cd vibrio-diagnostic-assay-design

# full analysis (390 genomes, ~15 min on 16 CPUs), with conda or docker
nextflow run main.nf -profile conda
docker build -t vibrio-assay:1.0.0 . && nextflow run main.nf -profile docker

# 19-genome smoke test (also run by GitHub Actions on every push)
nextflow run main.nf -profile test,conda
```

The exact genome set is frozen in [`assets/assemblies.tsv`](assets/assemblies.tsv), so re-running reproduces these
results. `--refresh_assemblies` re-queries NCBI (same filters, fixed seed) to pick up new genomes. Every parameter
(consensus threshold, mismatch rules, amplicon size, panel layout…) lives in [`nextflow.config`](nextflow.config).
The main report is `results/report/assay_design_report.html`.

## Method

| Step | What | Tools |
|---|---|---|
| Genome collection | RefSeq assemblies of 3 targets (80 each), 10 near-neighbour *Vibrio* spp. (10 each) and 10 seafood/background taxa (5 each). Filters: NCBI ANI species match, CheckM ≥ 95 % complete / ≤ 5 % contaminated, ≤ 300 contigs. Reference strains forced in (N16961, O395, RIMD 2210633, CMCP6, YJ016). | NCBI Datasets API |
| Species QC | Independent check: median ANI to own species ≥ 95 %, otherwise the genome is dropped. | skani |
| Typing | 7-locus MLST of all target genomes, so inclusivity can be reported per ST. | mlst (PubMLST) |
| Pan-genome | All PGAP CDS proteins clustered at 80 % identity / 80 % coverage → genome × gene matrix. | MMseqs2 |
| Target discovery | **Species markers:** present in ≥ 98 % of target genomes, in 0 % of all others, single-copy, ≥ 300 bp, not mobile-element-like; ranked by protein-level conservation. **Toxin markers:** by annotation; every genome carrying any allele is a target. **ML cross-check:** random forest on gene presence/absence, top features compared with rule-based markers. | pandas, scikit-learn |
| Assay design | Marker aligned across all target genomes; columns < 99 % identical masked as `N`, so no oligo can sit on a variable site. TaqMan rules: primers Tm 58–62.5 °C, probe +6–10 °C, no 5′-G probe, amplicon 70–180 bp. If no single design exists (allelic genes), the sequences are split into allele groups and designed per allele. | MAFFT, primer3-py |
| Toxin truth | Every extracted allele BLASTed against all genomes (≥ 90 % identity, ≥ 50 % coverage) and unioned with annotation, so pseudogenised or contig-split copies count as targets. | BLAST+ |
| In-silico PCR | Every oligo searched against every genome; hits extended to full length to count total and 3′-terminal (last 5 nt) mismatches; duplex Tm with the actual site (nearest-neighbour, 50 mM Na⁺, 3 mM Mg²⁺); convergent F/R pairs ≤ 2 kb become products, scored with the probe site inside. | BLAST+, primer3-py |
| Evaluation | Inclusivity/exclusivity at default stringency (≤ 2 mismatches per primer, none in the 3′-terminal 5 nt, ≤ 2 in probe, ≤ 500 bp). Sweep over a 540-point stringency grid. Composite ranking → best assay per target → 2-tube × 3-dye panel. Cross-dimer ΔG for all oligos sharing a tube. Mock communities. | pandas, primer3-py |
| Phylogeny | 80 random single-copy core genes → concatenated ML tree of all Vibrionaceae, annotated with predicted panel calls. | MAFFT, IQ-TREE 2 |

## Repository layout

```
main.nf, nextflow.config     workflow + all parameters/profiles
modules/local/*.nf           processes (genomes, markers, evaluation)
bin/*.py                     analysis scripts (Nextflow adds bin/ to PATH)
assets/                      frozen genome list, taxa sheet, toxin genes, panel layout, mock communities
results/                     curated outputs of the full run (tables + figures + HTML report)
docs/                        metro map source
```

## Limitations

* In-silico predictions prioritise designs for the bench; they do not replace wet-lab inclusivity/exclusivity panels,
  LoD or Ct determination. Mock communities model **which channels should fire**, not signal strength.
* Exclusivity is bounded by the genomes screened (≈ 150 non-target genomes from 20 taxa). Before validation, the
  final oligos should also be screened against NCBI nt / core_nt (e.g. Primer-BLAST).
* Public genomes over-represent clinical and outbreak lineages; environmental diversity is under-sampled.
* The pan-genome relies on NCBI PGAP annotations (consistent across RefSeq). For in-house assemblies, annotate with
  PGAP/Bakta first.

## License

MIT
