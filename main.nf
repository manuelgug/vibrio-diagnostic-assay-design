#!/usr/bin/env nextflow
/*
 * vibrio-diagnostic-assay-design
 * Genome-to-assay workflow: NCBI genomes -> QC -> pan-genome -> marker discovery ->
 * primer/probe design -> in-silico PCR (inclusivity/exclusivity) -> multiplex panel -> report
 */

include { SELECT_ASSEMBLIES; DOWNLOAD_GENOMES; SKANI_ANI; GENOME_QC; MLST } from './modules/local/genomes'
include { PANGENOME; DISCOVER_MARKERS; EXTRACT_MARKER_SEQS; DESIGN_ASSAYS } from './modules/local/markers'
include { BLAST_DB; INSILICO_PCR; TOXIN_CARRIERS; CORE_PHYLOGENY; EVALUATE_ASSAYS; REPORT } from './modules/local/evaluation'

workflow {
    main:
    // 1. Genome collection: frozen accession list (reproducible) or fresh NCBI query
    assemblies = params.refresh_assemblies
        ? SELECT_ASSEMBLIES(file(params.taxa)).assemblies
        : channel.value(file(params.assemblies))
    chunks = assemblies
        .splitCsv(header: true, sep: '\t')
        .map { row -> row.accession }
        .collate(params.download_chunk)
    dl = DOWNLOAD_GENOMES(chunks)
    fna = dl.fna.collect()
    annot = dl.annot.collect()

    // 2. QC: species verification by ANI + MLST of targets
    ani = SKANI_ANI(fna)
    qc = GENOME_QC(assemblies, ani.edges)
    mlst = MLST(qc.pass, fna)

    // 3-4. Pan-genome and diagnostic target discovery
    pan = PANGENOME(qc.pass, annot)
    disc = DISCOVER_MARKERS(qc.pass, pan.presence, pan.genes, pan.clusters, file(params.toxin_markers))
    seqs = EXTRACT_MARKER_SEQS(disc.candidates, disc.groups, pan.genes, fna)

    // 5. Primer/probe design, one task per candidate marker (parallel)
    design = DESIGN_ASSAYS(seqs.fasta.flatten())
    assays = design.assays.collectFile(name: 'assays.tsv', keepHeader: true, skip: 1)
    conservation = design.conservation.collectFile(name: 'conservation.tsv', keepHeader: true, skip: 1)

    // 6. In-silico PCR against every QC-passed genome
    db = BLAST_DB(qc.pass, fna)
    pcr = INSILICO_PCR(assays, db.db)
    // sequence-based truth for toxin genes (catches pseudogenes / contig-split / mis-annotated copies)
    truth = TOXIN_CARRIERS(disc.groups, disc.candidates, seqs.fasta, db.db)
    tree = CORE_PHYLOGENY(qc.pass, pan.genes, pan.presence, fna)

    // 7. Evaluation, multiplex panel, mock communities, report
    ev = EVALUATE_ASSAYS(qc.pass, truth.groups, disc.candidates, assays, conservation, pcr.products,
                         tree.tree, mlst.mlst, file(params.mock_communities), file(params.panel_layout))
    REPORT(qc.qc, mlst.mlst, disc.candidates, ev.tables.mix(disc.tables, truth.log).collect(), ev.figures.mix(qc.figure, disc.figures).collect())
}
