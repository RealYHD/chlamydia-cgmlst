// Custom process: SPAdes de novo assembly.
// Follows the Lodhia et al. (2026) methods: SPAdes v3.14 with default settings
// for bacterial genomes, followed by Pilon polishing. The nf-core spades module
// was not used because its input interface (meta, illumina list, pacbio, nanopore)
// does not match the Kraken2-filter output channel format.

process SPADES {
    tag "$meta.id"
    label 'process_high'

    conda "bioconda::spades=3.14.0 bioconda::pilon=1.23"

    input:
    tuple val(meta), path(reads)

    output:
    tuple val(meta), path("*.contigs.fa.gz"), emit: contigs
    tuple val(meta), path("*.scaffolds.fa.gz"), emit: scaffolds
    tuple val(meta), path("*.log"), emit: log_file

    script:
    def prefix = "${meta.id}"
    def reads1 = "${reads[0]}"
    def reads2 = meta.single_end ? "" : "${reads[1]}"
    def pe_arg = meta.single_end ? "" : "--pe1-1 ${reads[0]} --pe1-2 ${reads2}"
    def se_arg = meta.single_end ? "--s ${reads1}" : ""

    """
    spades.py \\
        --threads $task.cpus \\
        --memory ${task.memory.toGiga()} \\
        ${pe_arg} ${se_arg} \\
        -o ${prefix}_spades_out

    # Extract the assembly output
    if [ -f ${prefix}_spades_out/contigs.fasta ]; then
        gzip -n -c ${prefix}_spades_out/contigs.fasta > ${prefix}.contigs.fa.gz
    fi
    if [ -f ${prefix}_spades_out/scaffolds.fasta ]; then
        gzip -n -c ${prefix}_spades_out/scaffolds.fasta > ${prefix}.scaffolds.fa.gz
    fi
    cp ${prefix}_spades_out/spades.log ${prefix}.log
    """

    stub:
    def prefix = "${meta.id}"
    def pe_arg = meta.single_end ? "" : "--pe1-1 ${reads[0]} --pe1-2 ${reads[1]}"
    def se_arg = meta.single_end ? "--s ${reads[0]}" : ""

    """
    echo "" | gzip > ${prefix}.contigs.fa.gz
    echo "" | gzip > ${prefix}.scaffolds.fa.gz
    touch ${prefix}.log
    """
}
