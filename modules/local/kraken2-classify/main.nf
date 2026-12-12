// Copyright (c) 2026, Murphy Gargantua
// Custom process: Kraken2 classification of trimmed reads against a Kraken2
// database. Produces classified reads, unclassified reads, and the Kraken2
// report used by downstream Chlamydiales read extraction.
//
// This is the classification step only; Chlamydiales enrichment (taxon ID
// 204428, including all child taxa) happens in modules/local/kraken2-filter.

process KRAKEN2_CLASSIFY {
    tag "$meta.id"
    label 'process_high'

    conda "bioconda::kraken2=2.1.3"

    input:
    tuple val(meta), path(reads)
    path kraken_db

    output:
    tuple val(meta), path("*classified*fastq.gz"), emit: classified_reads
    tuple val(meta), path("*.unclassified*.fastq.gz"), emit: unclassified_reads
    tuple val(meta), path("*_kraken2_report.txt"), emit: report

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = "${meta.id}"
    def db_dir = kraken_db.parent
    def paired_arg = meta.single_end == false ? "--paired" : ""
    def classified_out = meta.single_end ? "${prefix}.classified.fastq.gz" : "${prefix}.classified#.fastq.gz"

    """
    # Classify reads with Kraken2 (single-end or paired-end).
    # --classified-out and --unclassified-out write the classified/unclassified
    # reads to separate files so they can be filtered downstream.
    kraken2 \\
        --db ${db_dir} \\
        --threads $task.cpus \\
        --report ${prefix}_kraken2_report.txt \\
        --classified-out ${classified_out} \\
        --unclassified-out ${prefix}.unclassified#.fastq.gz \\
        ${paired_arg} \\
    """

    stub:
    def prefix = "${meta.id}"

    """
    touch ${prefix}_kraken2_report.txt
    touch ${prefix}.classified.fastq.gz
    touch ${prefix}.unclassified.fastq.gz
    """
}
