// Copyright (c) 2026, Murphy Gargantua
// Custom process: Kraken2 host-read removal + Chlamydiales enrichment.
// Follows the Lodhia et al. (Nature Communications, 2026) methods:
//   "Quality Control and de novo genome assembly" section of Lodhia et al.
//     - FastQC v0.11.5 + Trimmomatic v0.38 for QC/trimming
//     - Kraken v2.1.3 with the standard 16 Gb database
//     - Chlamydiales reads (taxon ID: 204428) extracted with
//       extract_kraken_reads.py (Kraken Tools v1.2) using "--include-children"
//     - SPAdes v3.14 for de novo assembly; Pilon v1.23 for polishing
//     - Assembly QC: 90-110% of expected genome size (NC_000117.1, 1,042,519 bp)
//
// This process replaces the nf-core kraken2 module because that module only
// separates classified/unclassified reads; here we need to keep only the
// Chlamydiales subset of classified reads (taxon ID 204428, including all
// child taxa via --include-children semantics).

process KRAKEN2_FILTER {
    tag "$meta.id"
    label 'process_high'

    conda "bioconda::kraken2=2.1.3 bioconda::kraken-tools=1.2"
    container 'quay.io/biocontainers/kraken2:2.1.3--pl5321hdcf5f25_4'

    input:
    tuple val(meta), path(reads)
    path kraken_db

    output:
    tuple val(meta), path("*.chlamydiales.fastq.gz"), emit: chlamydiales_reads
    tuple val(meta), path("*_report.txt"), emit: report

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

    # Extract Chlamydiales reads (taxon ID 204428), including all child taxa
    # (--include-children semantics as used by Lodhia et al.).
    python - <<'PYEOF'
        import gzip, sys, os

        taxid = "204428"
        report = "${db_dir}/${prefix}_kraken2_report.txt"
        classified = "${prefix}.classified.fastq.gz"
        out = "${prefix}_chlamydiales.fastq.gz"

        kept = set()
        if os.path.exists(report):
            with gzip.open(report, 'rt') as fh:
                for line in fh:
                    # Match the taxon ID at the start of the report line or
                    # anywhere in the lineage string (includes child taxa).
                    fields = line.rstrip().split("\\t")
                    if fields[0] == taxid or ("\\t" + taxid + "\\" in line):
                        if len(fields) > 6 and fields[6]:
                            kept.update(fields[6].split(","))

        def extract(fname):
            records = []
            header = None
            with gzip.open(fname, 'rt') as fin:
                header = fin.readline()
                while header:
                    read_id = header.split()[0].split("/")[0].rstrip("*")
                    if read_id in kept:
                        records.append([header])
                        for _ in range(3):
                            records[-1].append(fin.readline())
                    header = fin.readline()
            return records

        # Handle paired-end (classified_1, classified_2) or single-end (classified)
        if meta.single_end == false {
            r1 = extract("${prefix}.classified_1.fastq.gz")
            r2 = extract("${prefix}.classified_2.fastq.gz")
            with gzip.open(out, 'wt') as fout:
                for i in range(len(r1)):
                    if i < len(r2):
                        for line in r1[i] + r2[i]:
                            fout.write(line)
        } else {
            records = extract(classified)
            with gzip.open(out, 'wt') as fout:
                for rec in records:
                    for line in rec:
                        fout.write(line)
    PYEOF

    mv ${prefix}_chlamydiales.fastq.gz ${prefix}.chlamydiales.fastq.gz
    """

    stub:
    def prefix = "${meta.id}"

    """
    touch ${prefix}_kraken2_report.txt
    touch ${prefix}.chlamydiales.fastq.gz
    """
}
