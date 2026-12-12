// Custom process: FastQC quality control on raw reads.
// Follows the Lodhia et al. (2026) methods: FastQC v0.11.5 as used by the INNUca
// pipeline (FastQC + Trimmomatic before Kraken2).
//
// The nf-core fastqc module was not used because its script block references
// bash loop variables (`old_name`/`new_name`) that Nextflow DSL2 attempts to
// interpolate as Groovy variables, causing compilation errors.

process FASTQC {
    tag "$meta.id"
    label 'process_low'

    conda "bioconda::fastqc=0.11.5"

    input:
    tuple val(meta), path(reads)

    output:
    tuple val(meta), path("${meta.id}/*.html"), emit: html
    tuple val(meta), path("${meta.id}/*.zip"), emit: zip

    script:
    def prefix = "${meta.id}"

    """
    mkdir -p ${prefix}
    fastqc \\
        --threads $task.cpus \\
        ${reads[0]} ${reads[1]} \\
        -o ${prefix}
    """

    stub:
    def prefix = "${meta.id}"

    """
    mkdir -p ${prefix}
    touch ${prefix}/${prefix}.html
    touch ${prefix}/${prefix}.zip
    """
}
