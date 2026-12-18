// Copyright (c) 2026, Murphy Gargantua
// Custom process: Kraken2 classification of trimmed reads against a Kraken2
// database. Produces classified reads, unclassified reads, the Kraken2
// report, and the per-read Kraken2 output used by KrakenTools for taxon
// extraction.

process KRAKEN2_CLASSIFY {
    tag "$meta.id"
    label 'process_high'

    conda "/opt/conda/envs/kraken-env"

    input:
    tuple val(meta), path(reads)
    val kraken_db

    output:
    tuple val(meta), path("*classified*fastq.gz"), emit: classified_reads
    tuple val(meta), path("*.unclassified*.fastq.gz"), emit: unclassified_reads
    tuple val(meta), path("*_kraken2_report.txt"), emit: report
    tuple val(meta), path("*_kraken2_output.txt"), emit: kraken_output

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = "${meta.id}"
    def db_dir = kraken_db
    def paired_arg = meta.single_end == false ? "--paired" : ""
    def classified_out = meta.single_end ? "${prefix}.classified.fastq.gz" : "${prefix}.classified#.fastq.gz"
    def reads_arg = reads instanceof List ? reads.join(' ') : reads

    """
    # Classify reads with Kraken2 (single-end or paired-end).
    # --memory-mapping keeps RAM usage low by memory-mapping the index from disk.
    # --output produces the per-read assignments required by extract_kraken_reads.py.
    kraken2 \\
        --db ${db_dir} \\
        --threads $task.cpus \\
        --memory-mapping \\
        --output ${prefix}_kraken2_output.txt \\
        --report ${prefix}_kraken2_report.txt \\
        --classified-out ${classified_out} \\
        --unclassified-out ${prefix}.unclassified#.fastq.gz \\
        ${paired_arg} \\
        ${reads_arg}
    """

    stub:
    def prefix = "${meta.id}"

    """
    touch ${prefix}_kraken2_report.txt
    touch ${prefix}_kraken2_output.txt
    touch ${prefix}.classified.fastq.gz
    touch ${prefix}.unclassified.fastq.gz
    """
}
