// Pan-genome, marker discovery and primer/probe design

process PANGENOME {
    tag "MMseqs2"
    input:
    path pass
    path annot
    output:
    path 'presence.tsv.gz', emit: presence
    path 'genes.tsv.gz', emit: genes
    path 'clusters.tsv', emit: clusters
    script:
    """
    pangenome.py --genomes ${pass} --annot_dir . --min_id ${params.cluster_min_id} \\
        --min_cov ${params.cluster_min_cov} --threads ${task.cpus}
    rm -rf mmseqs_tmp proteins.faa mmseqs_all_seqs.fasta
    """
}

process DISCOVER_MARKERS {
    tag "rules + random forest"
    input:
    path pass
    path presence
    path genes
    path clusters
    path toxins
    output:
    path 'marker_candidates.tsv', emit: candidates
    path 'target_groups.tsv', emit: groups
    path '{cluster_specificity.tsv.gz,ml_feature_importance.tsv}', emit: tables
    path '*.png', emit: figures
    script:
    """
    discover_markers.py --genomes ${pass} --presence ${presence} --genes ${genes} --clusters ${clusters} \\
        --toxins ${toxins} --min_prev ${params.min_target_prevalence} \\
        --max_nontarget_prev ${params.max_nontarget_prevalence} --min_len ${params.min_marker_len} \\
        --n_candidates ${params.n_candidates} --seed ${params.seed}
    """
}

process EXTRACT_MARKER_SEQS {
    tag "candidates"
    input:
    path candidates
    path groups
    path genes
    path fna
    output:
    path '*.fna', emit: fasta
    script:
    """
    mkdir genomes && mv GC[AF]_*.fna genomes/
    extract_marker_seqs.py --candidates ${candidates} --groups ${groups} --genes ${genes} --genome_dir genomes
    """
}

process DESIGN_ASSAYS {
    tag "${fasta.baseName}"
    input:
    path fasta
    output:
    path '*.assays.tsv', emit: assays
    path '*.conservation.tsv', emit: conservation
    path '*.{aln,consensus}.fna', emit: alignments
    script:
    def n = fasta.baseName.startsWith('V_') ? params.n_assays_species : params.n_assays_toxin
    """
    design_assays.py --fasta ${fasta} --marker_id ${fasta.baseName} --cons_threshold ${params.consensus_threshold} \\
        --n_assays ${n} --amplicon_min ${params.amplicon_min} --amplicon_max ${params.amplicon_max} \\
        --threads ${task.cpus} --seed ${params.seed}
    """
}
