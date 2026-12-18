// Copyright (c) 2026, Murphy Gargantua
// Custom process: extract Chlamydiales reads from Kraken2-classified reads.
// Follows the Lodhia et al. (Nature Communications, 2026) methods:
//   "Chlamydiales reads (taxon ID: 204428) extracted with
//    extract_kraken_reads.py (Kraken Tools v1.2) using '--include-children'"

process KRAKEN2_FILTER {
    tag "$meta.id"
    label 'process_high'

    conda "/opt/conda/envs/kraken-env"

    input:
    tuple val(meta), path(classified_reads)
    path kraken_output
    path report

    output:
    tuple val(meta), path("*.chlamydiales*.fastq.gz"), emit: chlamydiales_reads

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = "${meta.id}"
    def taxid = "204428"
    def is_paired = meta.single_end == false ? 'true' : 'false'
    def r1 = classified_reads instanceof List ? classified_reads[0] : classified_reads
    def r2 = classified_reads instanceof List ? classified_reads[1] : ""
    def out1_gz = "${prefix}.chlamydiales_1.fastq.gz"
    def out2_gz = "${prefix}.chlamydiales_2.fastq.gz"
    def out_single_gz = "${prefix}.chlamydiales.fastq.gz"
    def out1_raw = out1_gz.replaceAll(/\.gz$/, '')
    def out2_raw = out2_gz.replaceAll(/\.gz$/, '')
    def out_single_raw = out_single_gz.replaceAll(/\.gz$/, '')

    """
    # Kraken2 --classified-out may write plain FASTQ even when the filename ends
    # in .gz. Ensure the inputs are actually gzip-compressed before passing them
    # to extract_kraken_reads.py.
    for f in ${r1} ${r2}; do
        [ -z "\$f" ] && continue
        if ! file -b "\$f" | grep -q gzip; then
            mv "\$f" "\${f%.gz}.tmp.fastq"
            gzip -f "\${f%.gz}.tmp.fastq"
            mv "\${f%.gz}.tmp.fastq.gz" "\$f"
        fi
    done

    # Extract Chlamydiales reads (taxon ID 204428), including all child taxa
    # (--include-children semantics as used by Lodhia et al.).
    # If there are no classified reads at all (e.g. empty sample), skip
    # extract_kraken_reads.py and emit empty FASTQ files directly.
    if ${is_paired}; then
        n_reads_1=\$(zcat -f ${r1} | wc -l)
        if [ "\$n_reads_1" -eq 0 ]; then
            echo -n | gzip > ${out1_gz}
            echo -n | gzip > ${out2_gz}
        else
            extract_kraken_reads.py \\
                -k ${kraken_output} \\
                -s ${r1} -s2 ${r2} \\
                -t ${taxid} \\
                -o ${out1_raw} -o2 ${out2_raw} \\
                -r ${report} \\
                --include-children \\
                --fastq-output
            [ -f ${out1_raw} ] || echo -n | gzip > ${out1_gz}
            [ -f ${out2_raw} ] || echo -n | gzip > ${out2_gz}
            [ -f ${out1_raw} ] && gzip -f ${out1_raw}
            [ -f ${out2_raw} ] && gzip -f ${out2_raw}
        fi
    else
        n_reads=\$(zcat -f ${r1} | wc -l)
        if [ "\$n_reads" -eq 0 ]; then
            echo -n | gzip > ${out_single_gz}
        else
            extract_kraken_reads.py \\
                -k ${kraken_output} \\
                -s ${r1} \\
                -t ${taxid} \\
                -o ${out_single_raw} \\
                -r ${report} \\
                --include-children \\
                --fastq-output
            [ -f ${out_single_raw} ] || echo -n | gzip > ${out_single_gz}
            [ -f ${out_single_raw} ] && gzip -f ${out_single_raw}
        fi
    fi
    """

    stub:
    def prefix = "${meta.id}"

    """
    touch ${prefix}.chlamydiales.fastq.gz
    """
}
