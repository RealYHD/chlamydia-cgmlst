// Custom process: Pilon reference-guided polishing of SPAdes assemblies.
// Follows the Lodhia et al. (2026) methods: Pilon v1.23 against the C. trachomatis
// reference D/UW-3/CX (NC_000117.1). The nf-core pilon module was not used because
// it expects a BAM input as a separate tuple element, whereas here we build the
// BAM from the assembly contigs mapped to the reference within this process.

process PILON {
    tag "$meta.id"
    label 'process_medium'

    conda "bioconda::pilon=1.23 bioconda::bwa=0.7.17 bioconda::samtools=1.9"

    input:
    tuple val(meta), path(contigs_fasta)
    path ref_fasta

    output:
    tuple val(meta), path("*.fasta"), emit: scaffolds
    tuple val(meta), path("*.vcf"), emit: vcf, optional: true

    script:
    def prefix = "${meta.id}"

    """
    # Map contigs to the reference with BWA and sort with SAMtools
    bwa index ${ref_fasta}
    bwa mem -t $task.cpus ${ref_fasta} ${contigs_fasta} > ${prefix}.sam 2>/dev/null
    samtools view -bS ${prefix}.sam | samtools sort -@ $task.cpus -o ${prefix}.sorted.bam
    samtools index ${prefix}.sorted.bam

    # Run Pilon with the BAM as input for reference-guided polishing.
    # "which" allows us to get the directory that contains pilon, independent of
    # whether we are in a container or conda environment.
    PILON_JAR=\$(dirname \$(which pilon))/../share/pilon*/pilon.jar
    java -Xmx${task.memory.toMega()}M -jar \$PILON_JAR \\
        --genome ${contigs_fasta} \\
        --output ${prefix} \\
        --bam ${prefix}.sorted.bam \\
        --change_records \\
        --vcf

    mv ${prefix}.fasta ${prefix}.polished.fasta
    """

    stub:
    def prefix = "${meta.id}"

    """
    touch ${prefix}.polished.fasta
    touch ${prefix}.vcf
    """
}
