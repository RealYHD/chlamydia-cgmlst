// Custom process: chewBBACA cgMLST allele calling against the C. trachomatis schema.
// Follows the Lodhia et al. (2026) methods: chewBBACA v3.3.10 AlleleCall module.
// The nf-core chewbbaca/allelecall module interface (tuple with separate scheme
// element) does not match our pipeline flow, so a local wrapper is used instead.

process CHEWBBACA_ALLELECALL {
    tag "$meta.id"
    label 'process_low'

    conda "/opt/conda/envs/chewbbaca-env"

    input:
    tuple val(meta), path(contigs_fasta)
    path schema_dir

    output:
    tuple val(meta), path("*_results_alleles.tsv"), emit: alleles
    tuple val(meta), path("*_results_statistics.tsv"), emit: stats
    tuple val(meta), path("*_logging_info.txt"), emit: log_file

    script:
    def prefix = "${meta.id}"

    """
    # chewBBACA expects plain FASTA; the upstream SPAdes module emits gzipped contigs.
    mkdir -p input_dir
    if file -b -L ${contigs_fasta} | grep -q gzip; then
        gunzip -c ${contigs_fasta} > input_dir/${prefix}.fasta
    else
        ln -s ../${contigs_fasta} input_dir/${prefix}.fasta
    fi

    # Run chewBBACA AlleleCall on the polished assemblies against the schema.
    chewie \\
        AlleleCall \\
        --cpu $task.cpus \\
        --input-files input_dir \\
        --schema-directory ${schema_dir} \\
        --output-directory results

    mv results/results_alleles.tsv ${prefix}_results_alleles.tsv
    mv results/results_statistics.tsv ${prefix}_results_statistics.tsv
    mv results/logging_info.txt ${prefix}_logging_info.txt
    """

    stub:
    def prefix = "${meta.id}"

    """
    touch ${prefix}_results_alleles.tsv
    touch ${prefix}_results_statistics.tsv
    touch ${prefix}_logging_info.txt
    """
}
