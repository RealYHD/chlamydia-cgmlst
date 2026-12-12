// Custom process: Trimmomatic adapter/quality trimming of raw reads.
// Follows the Lodhia et al. (2026) methods: Trimmomatic v0.38 with default
// settings as used by the INNUca pipeline (FastQC + Trimmomatic before Kraken2).

process TRIMMOMATIC {
    tag "$meta.id"
    label 'process_medium'

    conda "bioconda::trimmomatic=0.38"

    input:
    tuple val(meta), path(reads)

    output:
    tuple val(meta), path("*.paired.trim_*.fastq.gz"), emit: trimmed_reads
    tuple val(meta), path("*_trim.log"), emit: trim_log
    tuple val(meta), path("*_summary.txt"), emit: summary

    script:
    def prefix = "${meta.id}"
    def paired = meta.single_end ? "SE" : "PE"
    def adapter = params.trimmomatic_adapter ?: 'adapters.fa'

    """
    trimmomatic \\
        ${paired} \\
        -threads $task.cpus \\
        -trimlog ${prefix}_trim.log \\
        -summary ${prefix}_summary.txt \\
        "${reads[0]}" "${reads[1]}" \\
        ${prefix}.paired.trim_1.fastq.gz ${prefix}.unpaired.trim_1.fastq.gz \\
        ${prefix}.paired.trim_2.fastq.gz ${prefix}.unpaired.trim_2.fastq.gz \\
        ${params.trimmomatic_args} 2>| >(tee ${prefix}_out.log >&2)
    """

    stub:
    def prefix = "${meta.id}"

    """
    echo "" | gzip > ${prefix}.paired.trim_1.fastq.gz
    echo "" | gzip > ${prefix}.paired.trim_2.fastq.gz
    touch ${prefix}_trim.log
    touch ${prefix}_summary.txt
    """
}
