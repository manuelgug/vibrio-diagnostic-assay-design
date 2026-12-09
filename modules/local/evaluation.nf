// In-silico validation, phylogeny, evaluation and reporting

process BLAST_DB {
    tag "QC-passed genomes"
    input:
    path pass
    path fna
    output:
    path 'db', emit: db
    script:
    """
    mkdir db
    tail -n +2 ${pass} | cut -f1 | while read acc; do
        sed "s/^>\\([^ ]*\\).*/>\${acc}__\\1/" \$acc.fna
    done > db/genomes.fna
    makeblastdb -in db/genomes.fna -dbtype nucl -out db/genomes -parse_seqids > /dev/null
    """
}

process INSILICO_PCR {
    tag "BLAST + pairing"
    input:
    path assays
    path db
    output:
    path 'pcr_products.tsv.gz', emit: products
    path 'oligo_sites.tsv.gz', emit: sites
    script:
    """
    insilico_pcr.py --assays ${assays} --db ${db}/genomes --fasta ${db}/genomes.fna \\
        --max_mm ${params.pcr_max_mm_report} --max_amplicon ${params.pcr_max_amplicon_report} --threads ${task.cpus}
    """
}

process CORE_PHYLOGENY {
    tag "MAFFT + IQ-TREE"
    input:
    path pass
    path genes
    path presence
    path fna
    output:
    path 'core_genome.treefile', emit: tree
    path 'core_genome.{iqtree,log}', emit: logs
    script:
    """
    mkdir genomes && mv GC[AF]_*.fna genomes/
    core_phylogeny.py --genomes ${pass} --genes ${genes} --presence ${presence} --genome_dir genomes \\
        --n_genes ${params.n_core_genes} --threads ${task.cpus} --seed ${params.seed}
    """
}

process EVALUATE_ASSAYS {
    tag "grid, ranking, multiplex, mock"
    input:
    path pass
    path groups
    path candidates
    path assays
    path conservation
    path products
    path tree
    path mlst
    path mock
    path panel_layout
    output:
    path '*.tsv', emit: tables
    path '*.png', emit: figures
    script:
    """
    evaluate_assays.py --genomes ${pass} --groups ${groups} --candidates ${candidates} --assays ${assays} \\
        --conservation ${conservation} --products ${products} --tree ${tree} --mlst ${mlst} \\
        --mock ${mock} --panel_layout ${panel_layout} --max_mm ${params.call_max_mm} \\
        --max_3p_mm ${params.call_max_3p_mm} --max_probe_mm ${params.call_max_probe_mm} \\
        --max_amplicon ${params.call_max_amplicon} --min_tm ${params.call_min_tm} \\
        --n_mock_reps ${params.n_mock_reps} --seed ${params.seed}
    """
}

process REPORT {
    tag "HTML"
    input:
    path qc
    path mlst
    path candidates
    path tables
    path figures
    output:
    path 'assay_design_report.html'
    script:
    """
    make_report.py --qc ${qc} --mlst ${mlst} --candidates ${candidates} --out assay_design_report.html
    """
}

process TOXIN_CARRIERS {
    tag "BLAST alleles"
    input:
    path groups
    path candidates
    path fasta
    path db
    output:
    path 'target_groups_refined.tsv', emit: groups
    path 'toxin_carriers.tsv', emit: log
    script:
    """
    toxin_carriers.py --groups ${groups} --candidates ${candidates} --db ${db}/genomes --fasta ${fasta} \\
        --min_id ${params.toxin_min_id} --min_cov ${params.toxin_min_cov} --threads ${task.cpus}
    """
}
