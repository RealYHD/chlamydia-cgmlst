// Copyright (c) 2026, Murphy Gargantua
// A Nextflow DSL2 pipeline reproducing the Chlamydia trachomatis cgMLST workflow
// described in Lodhia et al. (Nature Communications, 2026):
//   "A new core-genome MLST approach for Chlamydia trachomatis genomic
//    surveillance and research"
//
// Pipeline stages (per isolate):
//   1. FastQC          - raw read QC (nf-core fastqc)
//   2. Trimmomatic     - adapter/quality trimming (nf-core trimmomatic)
//   3. Kraken2         - host-read removal / Chlamydiales enrichment (custom
//                       split into classify + filter processes)
//   4. SPAdes          - de novo assembly (local, simplified interface)
//   5. Pilon           - reference-guided polishing (local, simplified interface)
//   6. chewBBACA       - cgMLST allele calling against the C. trachomatis schema (custom)
//   7. ReporTree       - single-linkage hierarchical clustering + nomenclature (custom,
//                       optionally against a pre-computed background dataset)
//
// nf-core modules are used where their input/output interfaces match this
// pipeline's data flow; local processes are written for steps without clean
// nf-core equivalents (chewBBACA, ReporTree, Kraken2-Chlamydiales-filter).

params {
    // --- Input -----------------------------------------------------------
    samples_tsv = ''            // Sample table: sample_id, read1, read2 (tab-separated)
    metadata_tsv = ''           // Sample metadata table (sample_id, lineage, country, ...)
    schema_dir  = ''            // Directory containing the C. trachomatis cgMLST schema (chewBBACA format)
    schema_tar  = ''            // Alternative: tar.gz of the schema directory (unpacked by UNPACK_SCHEMA)
    ref_fasta   = ''            // Reference genome (NC_000117.1 or equivalent) for Pilon polishing
    kraken2_db  = ''            // Path to a Kraken2 database directory

    // --- Background dataset for ReporTree --------------------------------
    background_alleles = ''     // Pre-computed chewBBACA results_alleles.tsv matrix
    background_metadata = ''    // Metadata table for the background isolates

    // --- Output ----------------------------------------------------------
    out_dir     = 'output'      // Main output directory

    // --- Options ---------------------------------------------------------
    do_qc            = true     // Run FastQC on raw reads
    do_trimmomatic   = true     // Run Trimmomatic adapter/quality trimming
    do_kraken        = true     // Run Kraken2 host-read removal
    do_assembly      = true     // Run SPAdes de novo assembly
    do_pilon         = false    // Run Pilon reference-guided polishing
    do_allele_call   = true     // Run chewBBACA AlleleCall
    do_reportree     = true     // Run ReporTree clustering

    // Assembly QC thresholds (Lodhia et al. criteria)
    loci_called_min = 0.95      // Minimum fraction of cgMLST loci called

    // Background dataset QC
    background_min_loci_called = 0.95  // Minimum fraction of loci called for background isolates

    // ReporTree settings (Lodhia et al. nomenclature thresholds)
    reportree_analysis = 'HC'   // HC = single-linkage hierarchical clustering; GT = GrapeTree MSTreeV2
    reportree_thresholds = 'single-475,single-75,single-25' // Lineage / high-level / low-level genogroup ADs
}

// ---------------------------------------------------------------------------
// Imports (nf-core modules where available)
// ---------------------------------------------------------------------------
include { FASTQC } from './modules/local/fastqc/main.nf'
include { TRIMMOMATIC } from './modules/nfcore/trimmomatic/main.nf'

// --- Local custom processes ---
include { KRAKEN2_CLASSIFY } from './modules/local/kraken2-classify/main.nf'
include { KRAKEN2_FILTER } from './modules/local/kraken2-filter/main.nf'
include { SPADES } from './modules/local/spades/main.nf'
include { PILON } from './modules/local/pilon/main.nf'
include { CHEWBBACA_ALLELECALL } from './modules/local/chewbbaca-allelecall/main.nf'
include { MERGE_CGMLST_BACKGROUND } from './modules/local/merge-cgmlst-background/main.nf'
include { REPORTREE } from './modules/local/reportree/main.nf'

// ---------------------------------------------------------------------------
// Helper: CLI overrides of boolean params arrive as strings in Nextflow.
// Resolve them consistently to booleans before use in the workflow.
// ---------------------------------------------------------------------------
def enabled(value) { value.toString().toBoolean() }

// ---------------------------------------------------------------------------
// Schema unpacking (used when --schema_tar is supplied instead of --schema_dir)
// ---------------------------------------------------------------------------
process UNPACK_SCHEMA {
    tag "unpack_schema"
    label 'process_low'

    input:
    path schema_archive

    output:
    path "C_trachomatis_cgMLST_schema/", emit: schema_dir

    script:
    """
    mkdir -p C_trachomatis_cgMLST_schema
    tar -xzf ${schema_archive} -C C_trachomatis_cgMLST_schema --strip-components=1
    """
}

workflow {

    // ---- Validate required inputs ------------------------------------------
    if (!params.samples_tsv) {
        throw new IllegalArgumentException("ERROR: --samples_tsv parameter is required. " +
            "Expect a tab-separated file with columns: sample_id, read1, read2")
    }

    // ---- Resolve input paths (S3-capable via Nextflow's `file()`) -----------
    def samples_file = file(params.samples_tsv)
    def metadata_file = params.metadata_tsv ? file(params.metadata_tsv) : null
    def schema_path  = null
    if (params.schema_tar) {
        schema_path = UNPACK_SCHEMA(file(params.schema_tar)).schema_dir
    } else if (params.schema_dir) {
        schema_path = file(params.schema_dir)
    }
    def ref_path     = params.ref_fasta ? file(params.ref_fasta) : null
    // Kraken2 database path: required when do_kraken is true; a placeholder is
    // passed otherwise so that process validation succeeds even if the step is skipped.
    def db_path = params.kraken2_db ? file(params.kraken2_db) : ''
    def out_path     = new File(params.out_dir).getCanonicalPath()

    // ---- Background dataset paths (sentinel files keep channels valid when disabled) ---
    def background_alleles_ch = params.background_alleles
        ? Channel.fromPath(params.background_alleles)
        : Channel.fromPath("${workflow.projectDir}/assets/empty_alleles.tsv")
    def background_metadata_ch = params.background_metadata
        ? Channel.fromPath(params.background_metadata)
        : Channel.fromPath("${workflow.projectDir}/assets/empty_metadata.tsv")
    def foreground_metadata_ch = metadata_file
        ? Channel.value(metadata_file)
        : Channel.fromPath("${workflow.projectDir}/assets/empty_metadata.tsv")

    // ---- Sample tuples channel ---------------------------------------------
    // Each row of samples_tsv becomes [meta, [read1, read2]] where meta = [id, single_end].
    def samples_list = samples_file.text.split('\n').findAll { !it.startsWith('sample_id') }
    Channel.fromList(samples_list)
        .map { line ->
            def fields = line.split('\t')
            [ [id: fields[0], single_end: false], [fields[1], fields[2]] ]
        }
        .set { samples_channel }

    // ---- 1a. FastQC (parallel QC, does not alter reads) ---------------------
    if (enabled(params.do_qc)) {
        FASTQC( samples_channel )
            .set { fastqc_out }
    }

    // ---- 1b. Trimmomatic (adapter/quality trimming of raw reads) -------------
    if (enabled(params.do_trimmomatic)) {
        TRIMMOMATIC( samples_channel )
            .set { trimmomatic_out }
    } else {
        trimmomatic_out = samples_channel
    }

    // ---- 2. Kraken2 host-read removal --------------------------------------
    // Keep only Chlamydiales (taxon ID 204428) reads for downstream analysis,
    // including all child taxa (--include-children semantics).
    if (enabled(params.do_kraken)) {
        KRAKEN2_CLASSIFY( trimmomatic_out.trimmed_reads, db_path )
            .set { kraken2_classify_out }

        KRAKEN2_FILTER(
            kraken2_classify_out.classified_reads,
            kraken2_classify_out.kraken_output.map { it[1] },
            kraken2_classify_out.report.map { it[1] }
        )
            .set { kraken2_out }
    } else {
        kraken2_out = trimmomatic_out.trimmed_reads
    }

    // ---- 3. SPAdes de novo assembly -----------------------------------------
    if (enabled(params.do_assembly)) {
        def spades_input = enabled(params.do_kraken) ? kraken2_out.chlamydiales_reads : trimmomatic_out.trimmed_reads
        SPADES( spades_input )
            .set { spades_out }
    } else {
        spades_out = Channel.empty()
    }

    // ---- 4. Pilon reference-guided polishing ---------------------------------
    if (enabled(params.do_pilon) && ref_path) {
        PILON( spades_out.scaffolds, ref_path )
            .set { pilon_out }
    }

    // ---- 5. chewBBACA allele calling ---------------------------------------
    if (enabled(params.do_allele_call) && schema_path) {
        CHEWBBACA_ALLELECALL( spades_out.scaffolds, schema_path )
            .set { allelecall_out }
    } else {
        allelecall_out = Channel.empty()
    }

    // ---- 6. Merge with optional background dataset --------------------------
    // ReporTree is most useful when new isolates are compared against a panel of
    // existing strains. Collect all new sample allele matrices, merge them with the
    // optional background matrix, and build a unified metadata table.
    if (enabled(params.do_reportree) && enabled(params.do_allele_call)) {
        def new_alleles_ch = allelecall_out.alleles.map { it[1] }.collect()

        MERGE_CGMLST_BACKGROUND(
            new_alleles_ch,
            background_alleles_ch,
            foreground_metadata_ch,
            background_metadata_ch
        )
            .set { merged_cgmlst }

        REPORTREE(
            merged_cgmlst.combined_alleles.map { alleles -> [[id: 'combined'], alleles] },
            merged_cgmlst.combined_metadata,
            params.reportree_analysis,
            params.reportree_thresholds
        )
            .set { reportree_out }
    }

    // ---- Summary -----------------------------------------------------------
    log.info "Chlamydia cgMLST pipeline complete. Output: ${out_path}"
}
