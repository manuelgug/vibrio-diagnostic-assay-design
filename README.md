# vibrio-diagnostic-assay-design

![Nextflow](https://img.shields.io/badge/nextflow-%E2%89%A525.04-23aa62)
![License](https://img.shields.io/badge/license-MIT-blue)

**From 388 public genomes to a bench-ready multiplex real-time PCR panel** for the three seafood-borne pathogenic
vibrios (*V. parahaemolyticus*, *V. vulnificus*, *V. cholerae*) and their toxin genes (*tdh*, *trh*, *ctxA*).
One reproducible Nextflow workflow does genome retrieval, species QC, pan-genome marker discovery, TaqMan
primer/probe design, in-silico inclusivity/exclusivity and multiplex checks, and outputs the panel below.

## The problem

*V. parahaemolyticus* is a leading cause of seafood-associated bacterial gastroenteritis, mostly from raw or
undercooked shellfish. *V. vulnificus* is rarer but causes septicaemia and wound infections with a high case-fatality
rate, and toxigenic *V. cholerae* causes cholera. All three live in estuarine and coastal water, so they are regularly
found in oysters, shrimp and fish, next to harmless *Vibrio* species (*V. alginolyticus*, *V. harveyi*, *V. mimicus*…)
that share most of their genes and grow in the same enrichment broth. Culture and biochemical confirmation takes days.

Finding the species is not the same as finding a hazard. Most *V. parahaemolyticus* in seafood lack the haemolysin
genes *tdh* and *trh* that mark pathogenic strains, and most non-O1/non-O139 *V. cholerae* lack *ctxA*, which sits on
the CTXφ prophage. These genes move between strains, and even between species, on mobile elements. The assay therefore
has to (1) detect each species across its full lineage diversity, (2) stay silent on near-neighbour vibrios and
background flora, and (3) report each toxin gene as its own result, so that one enrichment answers both "which
species" and "is it toxigenic", on a standard real-time PCR instrument in as few wells as possible.

## The protocol this project arrived at

![assay protocol](docs/img/assay_protocol.png)

Oligos, amplicons and expected performance in the figure are read from the pipeline output
([`docs/make_protocol_figure.py`](docs/make_protocol_figure.py)). Enrichment, extraction, reaction mix and
cycling are standard TaqMan starting conditions that fit the design constraints (primer Tm 58–62.5 °C, probe
+6–10 °C, 60 °C anneal/extend). They still need optimising at the bench.

### What you get by following it

From **one enriched sample in 2 wells and one qPCR run**, you get **6 yes/no answers**: whether each of the three
species is present, and whether *tdh*, *trh* and *ctxA* are present. The interpretation table in the figure turns
those 6 answers into a report line, e.g. *"pathogenic V. parahaemolyticus (tdh+)"* or *"non-toxigenic V. cholerae"*.

Predicted results, from in-silico PCR against every genome (default stringency: ≤ 2 mismatches per primer, none in
the 3′-terminal 5 nt):

| If the sample contains… | Expected signal | Predicted detection | Predicted false positives |
|---|---|---|---|
| *V. parahaemolyticus* (any of 38 STs tested) | well A, FAM | **80 / 80** genomes | **0 / 308** non-target genomes |
| a *tdh*-carrying strain | well A, HEX | **40 / 40** carriers | **0 / 348** |
| a *trh*-carrying strain | well A, ROX | **18 / 19** carriers (94.7 %) | **0 / 369** |
| *V. vulnificus* (33 STs) | well B, FAM | **80 / 80** | **0 / 308** |
| *V. cholerae* (29 STs) | well B, HEX | **80 / 80** | **0 / 308** |
| a *ctxA*-carrying strain | well B, ROX | **35 / 35** carriers | **0 / 353** |
| only near-neighbour *Vibrio* spp. or seafood / enteric flora | no species channel | n/a | **0** across 20 non-target taxa |

* **The calls hold up.** The species, *tdh* and *ctxA* oligos match 100 % of their targets with **0 mismatches**, so
  their calls are identical at every mismatch setting of the stringency sweep (0–4 mismatches per primer, 0–2 at
  the 3′ end). A tightly optimised (more stringent) PCR should not lose strains. (The only change in the 540-setting
  sweep is an artefact: a 150 bp amplicon cap excludes the 178 bp *tdh* product.)
* **Mixed samples behave as expected.** In 5 simulated communities (200 random strain draws each, including
  *V. parahaemolyticus* at 0.1 % in near-neighbour flora), predicted channel calls matched the true content in
  **99.8 %** of 6,000 sample × channel calls. The few misses are the one uncovered *trh* allele.
* **A toxin signal is not always from a target species.** *tdh* also occurs in *Grimontia hollisae* (5/5) and
  *V. mimicus* (1/10), and *ctxA* in CTXφ-positive *V. mimicus* (2/10). The panel detects these correctly as *toxin
  genes*. Read the toxin channels **together with** the species channels (rows 7–8 of the interpretation table).
* **Two known weak points.** One of 19 *trh* carriers is missed. The trh F3 × trh R2 pair forms a stable
  heterodimer (ΔG −12.3 kcal/mol at 60 °C) in well A. Watch the no-template control; redesign the allele-3 set or
  move it to a third well if it produces signal.
* **Still to be measured at the bench:** Ct values, efficiency (target 90–110 %), limit of detection and the
  Ct cut-off, then wet-lab inclusivity/exclusivity on a strain panel. In-silico work predicts *which* channels light
  up, not *how strongly*.

### Panel oligos

| Well | Dye | Target | Marker gene | Forward (5′→3′) | Reverse (5′→3′) | Probe (5′→3′) | Amplicon (bp) |
|---|---|---|---|---|---|---|---|
| A | FAM | *V. parahaemolyticus* | putative pterin-binding protein | `GTATCACTCAGTTTGCTGCT` | `AAATCAGTGGTGTAGCTGGT` | `ACTGGAAGAGCTTCAATCTCTCCCA` | 137 |
| A | HEX | *tdh* | thermostable direct haemolysin | `GATGAGATATTGTTTGTTGTTCGAG` | `TCACAGTCATGTAGGATGTCA` | `AGGTCTCTGACTTTTGGACAAACCGT` | 178 |
| A | ROX | *trh* (3 allele sets) | TDH-related haemolysin | `CTGAATCACCAGTTAACGCA`<br>`CAGAGTCTCCAGTTCACGTA`<br>`CAATCGGTTTTCACAACTGC` | `GAGCCTGAAGTCGTGAAAAT`<br>`GAAAACCGATTGACCGTGTA`<br>`GAGCAGCCATCGTATAGTTG` | `TCGTTGATGACTACTGGACAAACCGA`<br>`TGGCGGACTATTGGACAAACCGAA`<br>`TAGGCGCTTAACCACTTTGAACCC` | 109 / 95 / 88 |
| B | FAM | *V. vulnificus* | isochorismate lyase | `TCGTTGAAGAAACCAGAAGC` | `CAGCTTTCACGTATCCCATT` | `TCGACTGGGAATCGACACTCTTGA` | 115 |
| B | HEX | *V. cholerae* | phenolic acid decarboxylase | `TATGATCAGGGTTGGCGTTA` | `TTTGATCTTTCACCCATCGC` | `TCGAGTCCATTCTGGGATTGTTGGT` | 103 |
| B | ROX | *ctxA* | cholera toxin subunit A | `GGTTATGGATTGGCAGGTTT` | `GATGATCTTGGAGCATTCCC` | `TGATGAATCCACGGCTCTTCCCTC` | 101 |

Wells A/B are "tube A/B" in the pipeline outputs. Probes as TaqMan (5′ dye, 3′ quencher). Full details (Tm, per-ST coverage, dimer ΔG):
[`panel.tsv`](results/evaluate_assays/panel.tsv).

## How it got there

![workflow](docs/img/metro_map.png)
*How to read it: left to right, coloured lines are data streams and white stations are pipeline steps (tool or key setting underneath). Tall stations are where streams merge or split; grey and green boxes are input and output files.*

**388 QC-passed genomes** (240 target, 100 near-neighbour *Vibrio*, 48 background) → pan-genome of all PGAP proteins
→ 24 species-specific marker genes + 3 toxin genes → **44 candidate assays**, each tested in silico against every
genome → best assay per target → 2-well × 3-dye panel.

![phylogeny](results/evaluate_assays/phylogeny_panel.png)

*Core-genome tree of all Vibrionaceae genomes with the predicted call of each panel channel. Species channels fire
on their clade only; toxin channels follow toxin carriage, which crosses species boundaries.*

| | |
|---|---|
| ![](results/discover_markers/specificity_landscape.png) **Marker discovery.** Each dot is a gene cluster. Selected markers sit at 100 % of targets / 0 % of non-targets; an independent random forest agrees (balanced accuracy 1.000, 13–18 of its top-20 features are rule-based markers). | ![](results/evaluate_assays/candidate_assays.png) **All 44 candidates.** Species assays are nearly all perfect; *trh* allelic diversity defeats any single assay (best: 68 %), so three allele-specific sets share one dye (94.7 %). |
| ![](results/evaluate_assays/binding_site_mismatches.png) **Binding-site conservation.** Every oligo matches its target perfectly in 100 % of genomes, except the *trh* sets. | ![](results/evaluate_assays/multiplex_dimers.png) **Multiplex compatibility.** All oligo pairs that share a well; one *trh* pair is flagged. |
| ![](results/evaluate_assays/mock_communities.png) **Mock communities.** Predicted vs. expected calls; M5 has no target species, but *tdh*+ *G. hollisae* and *ctxA*+ *V. mimicus* trigger the toxin channels, as they should. | ![](results/genome_qc/ani_heatmap.png) **Species QC.** skani ANI between taxa; genomes < 95 % ANI to their own species were dropped. |

**What the analysis surfaced**

* **Species ID ≠ toxigenic potential.** Toxin genes travel on mobile elements (CTXφ, pathogenicity islands), so
  toxin channels must be read together with species channels, never instead of them.
* **Annotation is not truth.** BLAST of every known toxin allele found 7 carriers that PGAP annotation missed
  (pseudogenes, contig-split genes, divergent names). Without this step they would have counted as false positives.
* ***trh* needs allele-specific primers.** trh1/trh2 diversity leaves no 99 %-invariant region; the pipeline splits
  alleles automatically and combines the best sets in one channel by greedy selection.
* **Deterministic ranking.** Assays tied on score are ranked by the weaker worst-case dimer, then by ID, so the
  panel doesn't depend on file order.

Full report: [`assay_design_report.html`](results/report/assay_design_report.html) (download and open locally).
Tables: [`assay_performance.tsv`](results/evaluate_assays/assay_performance.tsv) (all 44 assays),
[`stringency_grid.tsv`](results/evaluate_assays/stringency_grid.tsv),
[`toxin_carriers.tsv`](results/toxin_carriers/toxin_carriers.tsv),
[`mock_community_summary.tsv`](results/evaluate_assays/mock_community_summary.tsv).

## R&D conclusion

Of the 44 candidate assays evaluated in silico (36 on species markers, 3 on *ctxA*, 1 on *tdh*, 3 single-allele
*trh* sets and their combination), none amplified a non-target genome, and 35 detected 100 % of their targets: 31 of
the 36 species assays, all 3 *ctxA* assays and the single *tdh* assay. 31 of those 35 also match every target genome
with no mismatch at all. *trh* is the exception: no single design covered more than 13 of 19 carriers (68 %), so
three allele-specific sets share one dye and together reach 18/19 (94.7 %, 8 of 9 STs). The one missed carrier
(GCF_001727655.1, *V. parahaemolyticus* ST65) yields a product only with the allele-3 set, and with a 3′-terminal
mismatch in both primers.

The 2-well × 3-dye panel above, the top-ranked assay per target, is selected for experimental evaluation. In silico
it detects 80/80 genomes of each species across all 100 STs typed (38 + 33 + 29), 40/40 *tdh* and 35/35 *ctxA*
carriers, with no false positive in any channel, and 5,990 of 6,000 mock-community channel calls (99.8 %) are
correct, the 10 misses all being the uncovered *trh* allele. Of the 141 oligo pairs sharing a well, one is flagged
(trh F3 × trh R2, ΔG −12.3 kcal/mol); no well-B pair is weaker than −6.07 kcal/mol. Each species also has a backup
design on an independent marker gene with the same in-silico result (80/80, 0 false positives, perfect match in
every target): `V_parahaemolyticus__C018605__A2`, `V_vulnificus__C029881__A1` and `V_cholerae__C011578__A1`. The
main open risk is the *trh* channel, whose allele-3 set carries both the flagged dimer and the partial ST65
binding; it is the first to redesign if the bench confirms either.

## Experimental validation plan

| Stage | What | Acceptance criterion (proposed) |
|---|---|---|
| 1 · Oligo QC | Order the 6 panel channels (FAM/HEX/ROX, 3 oligo sets in the *trh* channel) and the 3 species backups. Primer-BLAST each pair against core_nt; check synthesis QC (MS, purity) | No unexpected perfect off-target product; oligos pass supplier QC |
| 2 · Efficiency & LoD | Singleplex 10-fold gDNA dilution series, 10⁶–10⁰ GE/reaction, on RIMD 2210633 (*V. parahaemolyticus*, *tdh*+), CMCP6 or YJ016 (*V. vulnificus*), N16961 or O395 (*V. cholerae*, *ctxA*+) and one *trh*+ strain per allele set; 3 runs × 3 replicates | Efficiency 90–110 %, R² ≥ 0.98, LoD₉₅ ≤ 10 GE/reaction per channel; sets the Ct cut-off |
| 3 · Inclusivity | ≥ 50 strains per species spanning the STs typed here (38 Vp / 33 Vv / 29 Vc) and other sources/regions; ≥ 20 *tdh*+ and ≥ 20 *trh*+ *V. parahaemolyticus* covering *trh1* and *trh2*, **including an ST65 *trh*+ isolate** (the single in-silico miss, allele-3 set); *ctxA*+ O1 and O139 *V. cholerae* | 100 % detection at 10× LoD for the species, *tdh* and *ctxA* channels; ≥ 95 % for *trh*; every miss sequenced and explained |
| 4 · Exclusivity | ≥ 30 non-target strains at 10⁶ GE: the 10 near-neighbours screened in silico (*V. mimicus*, *V. metoecus*, *V. alginolyticus*, *V. natriegens*, *V. harveyi*, *V. campbellii*, *V. fluvialis*, *V. navarrensis*, *V. anguillarum*, *V. diabolicus*), of which *V. mimicus* (*tdh*+/*ctxA*+) and *Grimontia hollisae* (*tdh*+) test that a toxin signal is reported without a species call, plus seafood/enteric flora (*Photobacterium damselae*, *Aeromonas hydrophila*, *Shewanella baltica*, *Plesiomonas shigelloides*, *E. coli*, *Salmonella enterica*) | No species-channel signal before cycle 40; toxin channels positive only where the gene is present, and reported with the species result |
| 5 · Multiplex interference | Each assay singleplex vs. in its well (A: Vp/*tdh*/*trh*; B: Vv/*Vc*/*ctxA*), alone and with the other 5 templates at 10⁵ GE; no-template controls in replicate, watching the flagged trh F3 × trh R2 pair (ΔG −12.3 kcal/mol) | ΔCt (multiplex − singleplex) ≤ 0.5 at 10× LoD and no loss of LoD; no NTC amplification. If the *trh* channel fails, swap in a redesigned allele-3 set or move it to a third well |
| 6 · Matrix | Oyster, shrimp and finfish homogenates spiked at 1–10 CFU/25 g, plus naturally contaminated samples, after APW enrichment; in parallel with the culture reference method (ISO 21872-1 / FDA BAM ch. 9) and an extraction blank per batch | ≥ 95 % agreement with culture; no inhibition (internal control in a 4th dye, or 1:10 dilution giving ΔCt ≈ 3.3); discordant samples resolved by isolate sequencing |
| 7 · Reproducibility | 3 independent runs × 2 operators × 2 instrument models, ± 1 °C annealing, ± 20 % primer/probe concentration, two reagent lots | Ct shift ≤ 1 cycle, no change in call; inter-run CV of Ct ≤ 5 % |
| 8 · Feedback loop | Any strain giving a discordant call (inclusivity miss, unexpected exclusivity signal, matrix discordance) is whole-genome sequenced, added to [`assets/assemblies.tsv`](assets/assemblies.tsv), and the pipeline is re-run | Marker selection, consensus and panel ranking updated; the new genome is covered by the next design version |

## Quick start

```bash
git clone https://github.com/manuelgug/vibrio-diagnostic-assay-design && cd vibrio-diagnostic-assay-design

# full analysis (388 genomes, ~15 min on 16 CPUs), with conda or docker
nextflow run main.nf -profile conda
docker build -t vibrio-assay:1.0.0 . && nextflow run main.nf -profile docker

# 19-genome smoke test (also run by GitHub Actions on every push)
nextflow run main.nf -profile test,conda

# redraw the protocol figure from results/
python docs/make_protocol_figure.py
```

The genome set is frozen in [`assets/assemblies.tsv`](assets/assemblies.tsv), so re-running reproduces these
results; `--refresh_assemblies` re-queries NCBI (same filters, fixed seed). Every parameter (consensus threshold,
mismatch rules, amplicon size, panel layout…) lives in [`nextflow.config`](nextflow.config).

## Method

| Step | What | Tools |
|---|---|---|
| Genome collection | RefSeq assemblies of 3 targets (80 each), 10 near-neighbour *Vibrio* spp. (10 each) and 10 seafood/background taxa (≤ 5 each). Filters: NCBI ANI species match, CheckM ≥ 95 % complete / ≤ 5 % contaminated, ≤ 300 contigs. Reference strains forced in (N16961, O395, RIMD 2210633, CMCP6, YJ016). | NCBI Datasets API |
| Species QC | Median ANI to own species ≥ 95 %, otherwise the genome is dropped. | skani |
| Typing | 7-locus MLST of all target genomes, so inclusivity is reported per ST. | mlst (PubMLST) |
| Pan-genome | All PGAP CDS proteins clustered at 80 % identity / 80 % coverage → genome × gene matrix. | MMseqs2 |
| Target discovery | **Species markers:** in ≥ 98 % of target genomes, 0 % of all others, single-copy, ≥ 300 bp, not mobile-element-like; ranked by protein conservation. **Toxin markers:** every genome carrying any allele is a target. **ML cross-check:** random forest on gene presence/absence. | pandas, scikit-learn |
| Assay design | Marker aligned across all target genomes; columns < 99 % identical masked as `N`, so no oligo sits on a variable site. TaqMan rules: primer Tm 58–62.5 °C, probe +6–10 °C, no 5′-G probe, amplicon 70–180 bp. Allelic genes are split and designed per allele. | MAFFT, primer3-py |
| Toxin truth | Every allele BLASTed against all genomes (≥ 90 % id, ≥ 50 % cov) and unioned with annotation. | BLAST+ |
| In-silico PCR | Every oligo vs. every genome; total and 3′-terminal mismatches; duplex Tm at the actual site (nearest-neighbour, 50 mM Na⁺, 3 mM Mg²⁺); convergent F/R pairs ≤ 2 kb with the probe inside become products. | BLAST+, primer3-py |
| Evaluation | Inclusivity/exclusivity at default stringency; 540-point stringency sweep; composite ranking → best assay per target → 2-well × 3-dye panel; cross-dimer ΔG for all oligos sharing a well; mock communities. | pandas, primer3-py |
| Phylogeny | 80 random single-copy core genes → concatenated ML tree, annotated with predicted panel calls. | MAFFT, IQ-TREE 2 |

## Software versions

Pinned in [`environment.yml`](environment.yml) (also used by the [`Dockerfile`](Dockerfile)): Nextflow ≥ 25.04,
Python 3.11, NCBI datasets CLI 18, seqkit 2.8, skani 0.2.2, mlst 2.23, MMseqs2 15-6f452, MAFFT 7.526,
IQ-TREE 2.3.6, BLAST+ 2.16, primer3-py 2.0.3, Biopython 1.84, pandas 2.2, numpy 1.26, scipy 1.14,
scikit-learn 1.5, matplotlib 3.9, seaborn 0.13, jinja2 3.1.

## Repository layout

```
main.nf, nextflow.config     workflow + all parameters/profiles
modules/local/*.nf           processes (genomes, markers, evaluation)
bin/*.py                     analysis scripts (Nextflow adds bin/ to PATH)
assets/                      frozen genome list, taxa sheet, toxin genes, panel layout, mock communities
results/                     curated outputs of the full run (tables + figures + HTML report)
docs/                        metro map + protocol figure (and the scripts that draw them)
```

## Limitations

* In-silico predictions decide which design goes to the bench; they don't replace wet-lab inclusivity/exclusivity,
  LoD or efficiency studies. Mock communities model **which channels should fire**, not signal strength.
* Exclusivity is bounded by the genomes screened (148 non-target-species genomes from 20 taxa). Before validation,
  screen the final oligos against NCBI nt / core_nt as well (e.g. Primer-BLAST).
* The panel has no internal amplification control; with 3 dyes used per well, add one in a 4th channel (e.g. Cy5).
* Public genomes over-represent clinical and outbreak lineages; environmental diversity is under-sampled.
* The pan-genome relies on NCBI PGAP annotations. For in-house assemblies, annotate with PGAP/Bakta first.

## References

**Biology and diagnostics**

* Nishibuchi M., Kaper J.B. (1995) Thermostable direct hemolysin gene of *Vibrio parahaemolyticus*: a virulence gene
  acquired by a marine bacterium. *Infect Immun* 63:2093–2099.
* Waldor M.K., Mekalanos J.J. (1996) Lysogenic conversion by a filamentous phage encoding cholera toxin. *Science*
  272:1910–1914.
* Makino K. et al. (2003) Genome sequence of *Vibrio parahaemolyticus*: a pathogenic mechanism distinct from that of
  *V. cholerae*. *Lancet* 361:743–749.
* Jones M.K., Oliver J.D. (2009) *Vibrio vulnificus*: disease and pathogenesis. *Infect Immun* 77:1723–1733.
* Nordstrom J.L. et al. (2007) Development of a multiplex real-time PCR assay with an internal amplification control
  for the detection of total and pathogenic *Vibrio parahaemolyticus* bacteria in oysters. *Appl Environ Microbiol*
  73:5840–5847.
* ISO 21872-1:2017. Microbiology of the food chain — Horizontal method for the determination of *Vibrio* spp.

**Software**

* Di Tommaso P. et al. (2017) Nextflow enables reproducible computational workflows. *Nat Biotechnol* 35:316–319.
* Shaw J., Yu Y.W. (2023) Fast and robust metagenomic sequence comparison through sparse chaining with skani. *Nat
  Methods* 20:1661–1665.
* Steinegger M., Söding J. (2017) MMseqs2 enables sensitive protein sequence searching for the analysis of massive
  data sets. *Nat Biotechnol* 35:1026–1028.
* Katoh K., Standley D.M. (2013) MAFFT multiple sequence alignment software version 7: improvements in performance
  and usability. *Mol Biol Evol* 30:772–780.
* Untergasser A. et al. (2012) Primer3 — new capabilities and interfaces. *Nucleic Acids Res* 40:e115.
* Minh B.Q. et al. (2020) IQ-TREE 2: new models and efficient methods for phylogenetic inference in the genomic era.
  *Mol Biol Evol* 37:1530–1534.
* Camacho C. et al. (2009) BLAST+: architecture and applications. *BMC Bioinformatics* 10:421.
* Jolley K.A., Bray J.E., Maiden M.C.J. (2018) Open-access bacterial population genomics: BIGSdb software, the
  PubMLST.org website and their applications. *Wellcome Open Res* 3:124. (MLST schemes; typing with
  [`mlst`](https://github.com/tseemann/mlst), T. Seemann.)
* NCBI Datasets, <https://www.ncbi.nlm.nih.gov/datasets/> (genome retrieval and assembly metadata).

## License

MIT
