// Custom process: ReporTree single-linkage hierarchical clustering of cgMLST
// allele matrices (ReporTree v2.5.4 as in Lodhia et al., 2026; latest upstream
// release is v2.7.2).
//
// chewBBACA allele matrices carry reason codes for missing loci; ReporTree
// requires 0 in place of those codes, so ExtractCgMLST -t 0 is run first.
// The clustering output (metadata_w_partitions.tsv, partitions.tsv, dendrogram)
// is then used to assign the Lodhia et al. genogroup nomenclature.
//
// This module is intended to operate on a *combined* allele matrix produced by
// MERGE_CGMLST_BACKGROUND, i.e. new sample(s) plus an optional pre-computed
// background dataset.

process REPORTREE {
    tag "$meta.id"
    label 'process_medium'

    conda "/opt/conda/envs/reportree-env"

    input:
    tuple val(meta), path(alleles_tsv)
    path metadata_tsv
    val analysis                // 'HC' or 'GT'
    val thresholds              // e.g. 'single-475,single-75,single-25'

    output:
    tuple val(meta), path("*_metadata_w_partitions.tsv"), emit: metadata
    tuple val(meta), path("*_partitions.tsv"), emit: partitions
    tuple val(meta), path("*.nwk"), emit: dendrogram
    tuple val("${task.process}"), val('reportree'), eval('reportree --version 2>&1 | head -1'), topic: versions, emit: versions_reportree

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = "${meta.id}"
    def analysis_arg = analysis == 'GT' ? '--analysis GT' : '--analysis HC'
    def thresholds_arg = thresholds ? "--HC-threshold ${thresholds}" : ""
    def reportree_exe = "/workspace/ReporTree/reportree.py"

    """
    set -euo pipefail

    # Resolve absolute paths for input files so ReporTree can find them
    # regardless of the working directory or where the source code lives.
    ALLELES=\$(realpath ${alleles_tsv})
    META=\$(realpath ${metadata_tsv})

    # chewBBACA allele matrices from AlleleCall carry reason codes for missing loci.
    # ReporTree requires 0 in place of those codes.
    chewie ExtractCgMLST \\
        -i \${ALLELES} \\
        -o chewbbaca_0 \\
        --t 0

    python3 ${reportree_exe} \\
        -a \$(realpath chewbbaca_0/cgMLST0.tsv) \\
        -m \${META} \\
        -out ${prefix}_reporree \\
        --loci-called 0.95 \\
        ${analysis_arg} \\
        ${thresholds_arg} \\
        --columns_summary_report "lineage,country,anatomical_site" \\
        --metadata2report lineage

    if [ -d "${prefix}_reporree" ]; then
        mv ${prefix}_reporree/metadata_w_partitions.tsv ${prefix}_metadata_w_partitions.tsv
        mv ${prefix}_reporree/partitions.tsv ${prefix}_partitions.tsv
        mv ${prefix}_reporree/dendrogram_HClustering.nwk ${prefix}_dendrogram.nwk 2>/dev/null || \\
            mv ${prefix}_reporree/*.nwk ${prefix}_dendrogram.nwk 2>/dev/null || true
    else
        mv ${prefix}_reporree_metadata_w_partitions.tsv ${prefix}_metadata_w_partitions.tsv
        mv ${prefix}_reporree_partitions.tsv ${prefix}_partitions.tsv
        mv ${prefix}_reporree_single_HC.nwk ${prefix}_dendrogram.nwk 2>/dev/null || \\
            mv ${prefix}_reporree_*.nwk ${prefix}_dendrogram.nwk 2>/dev/null || true
    fi
    """

    stub:
    def prefix = "${meta.id}"
    """
    touch ${prefix}_metadata_w_partitions.tsv
    touch ${prefix}_partitions.tsv
    touch ${prefix}_dendrogram.nwk
    """
}
