// Copyright (c) 2026, Murphy Gargantua
// Custom process: extract Chlamydiales reads from Kraken2-classified reads.
// Follows the Lodhia et al. (Nature Communications, 2026) methods:
//   "Chlamydiales reads (taxon ID: 204428) extracted with
//    extract_kraken_reads.py (Kraken Tools v1.2) using '--include-children'"
//
// This process is the extraction step only; classification happens in
// modules/local/kraken2-classify.

process KRAKEN2_FILTER {
    tag "$meta.id"
    label 'process_high'

    input:
    tuple val(meta), path(classified_reads)
    path report

    output:
    tuple val(meta), path("*.chlamydiales.fastq.gz"), emit: chlamydiales_reads

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = "${meta.id}"
    def taxid = "204428"
    def is_paired = ${meta.single_end == false ? 'true' : 'false'}
    def classified_r1 = "${prefix}.classified_1.fastq.gz"
    def classified_r2 = "${prefix}.classified_2.fastq.gz"
    def classified_r = "${prefix}.classified.fastq.gz"

    """
    # Extract Chlamydiales reads (taxon ID 204428), including all child taxa
    # (--include-children semantics as used by Lodhia et al.).
    python - <<'PYEOF'
        import gzip, sys, os

        taxid = "${taxid}"
        report = "${report}"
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
        if ${is_paired}:
            r1 = extract("${classified_r1}")
            r2 = extract("${classified_r2}")
            with gzip.open(out, 'wt') as fout:
                for i in range(len(r1)):
                    if i < len(r2):
                        for line in r1[i] + r2[i]:
                            fout.write(line)
        else:
            records = extract("${classified_r}")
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
    touch ${prefix}.chlamydiales.fastq.gz
    """
}
