# Chlamydia trachomatis cgMLST Pipeline (Nextflow)

A Nextflow DSL2 pipeline reproducing the *Chlamydia trachomatis* whole-genome sequencing
(WGS) → core-genome multilocus sequence typing (cgMLST) workflow described in:

**Lodhia, Z., Mixão, V., Isidro, J., Ferreira, R., Cordeiro, D., Correia, C., João, I.,
Pereira, J., Gomes, J.P., Borrego, M.J. & Borges, V.** (2026). *A new core-genome MLST
approach for Chlamydia trachomatis genomic surveillance and research.* Nature
Communications, 17, 9228. DOI: [10.1038/s41467-026-77098-8](https://doi.org/10.1038/s41467-026-77098-8)
(PMC: [PMC13524934](https://pmc.ncbi.nlm.nih.gov/articles/PMC13524934/))

The cgMLST schema and resources are publicly available at Zenodo:
[https://doi.org/10.5281/zenodo.17177579](https://doi.org/10.5281/zenodo.17177579)

## Overview

This pipeline automates the complete analysis from paired-end Illumina reads to
cgMLST allele profiles and hierarchical genogroup nomenclature, following the
Lodhia et al. (2026) methods section ("Quality control and de novo genome assembly"
and "Cluster detection and characterization"):

| Step | Tool | Version (paper) | Pipeline module |
|------|------|-----------------|-----------------|
| Read QC | FastQC | 0.11.5 | `FASTQC` (local wrapper) |
| Adapter/quality trimming | Trimmomatic | 0.38 | `TRIMMOMATIC` (nf-core module) |
| Host-read removal / Chlamydiales enrichment | Kraken2 + taxon filtering | 2.1.3 | `KRAKEN2_FILTER` (custom) |
| De novo assembly | SPAdes | 3.14 | `SPADES` (custom) |
| Reference-guided polishing | Pilon | 1.23 | `PILON` (custom, optional) |
| cgMLST allele calling | chewBBACA AlleleCall | 3.3.10 | `CHEWBBACA_ALLELECALL` (custom) |
| Hierarchical clustering + nomenclature | ReporTree | 2.5.4 | `REPORTREE` (custom) |

**Note:** Pilon polishing is optional (`--do_pilon true --ref_fasta NC_000117.1`).
The cgMLST allele calling step always uses the SPAdes scaffolds, so a polished
assembly is only used when explicit reference-guided polishing is requested.

## Getting started

### Requirements

- Nextflow ≥ 26.10 (DSL2)
- Docker or Singularity/Apptainer (for nf-core module containers)
- A Kraken2 database directory (`--kraken2_db`)
- The *C. trachomatis* cgMLST schema in chewBBACA format (`--schema_dir`)

### Continuous integration

Two GitHub Actions workflows run on push and PR:

- `test.yml` — full stub end-to-end run with reduced resources (`ci.config`)
- `lint.yml` — syntax/DAG validation via a stub run

`ci.config` overrides the per-process resource limits in `nextflow.config` to
fit within GitHub-hosted runner constraints (2 CPUs, ~7 GB RAM).

### Quick run

```bash
nextflow run main.nf -c nextflow.config \
  --samples_tsv samples.tsv \
  --metadata_tsv metadata.tsv \
  --schema_dir /path/to/cgmlst_schema/ \
  --kraken2_db /path/to/kraken2_db/ \
  --out_dir output/
```

### Testing

A small test dataset is provided in `test_data/`:

```bash
nextflow run main.nf -c nextflow.config \
  --samples_tsv test_data/samples.tsv \
  --metadata_tsv test_data/metadata.tsv \
  --kraken2_db test_data/dummy_kraken_db \
  --schema_dir test_data/dummy_schema \
  --ref_fasta test_data/dummy_ref.fa.gz \
  -stub
```

This runs all steps with stub processes (no actual tool execution). To run the full
pipeline, remove `-stub`.

## Pipeline stages

### 1. Read QC and trimming

FastQC reports on raw reads (`FASTQC`); Trimmomatic removes adapters and low-quality
bases (`TRIMMOMATIC`). Parameters follow the INNUca v4.2.2 pipeline used by Lodhia
et al., which is the toolchain cited in the paper's methods.

### 2. Kraken2 host-read removal

Trimmed reads are classified with Kraken2 (v2.1.3) against the standard 16 Gb
database (Lodhia et al. downloaded it on 2024-09-04). The process retains only reads
classified under **Chlamydiales** (taxon ID 204428), including all child taxa,
replicating the `extract_kraken_reads.py` behaviour (`--include-children`) used in
the paper.

### 3. De novo assembly and polishing

Chlamydiales reads are assembled with SPAdes v3.14. The resulting contigs are
polished against the *C. trachomatis* D/UW-3/CX reference genome (NC_000117.1,
1,042,519 bp) using Pilon v1.23.

**Assembly QC (Lodhia et al. criteria):** assemblies must have ≥90% and ≤110% of the
expected genome size and ≥95% of cgMLST loci called. The pipeline's `CHEWBBACA_ALLELECALL`
step applies the loci-called filter via ReporTree's `--loci-called 0.95` argument
(step 6).

### 4. cgMLST allele calling

chewBBACA v3.3.10 AlleleCall is run against the *C. trachomatis* cgMLST schema
(846 loci: 838 chromosomal CDSs + 8 plasmid loci; Zenodo
[10.5281/zenodo.17177579](https://doi.org/10.5281/zenodo.17177579)). The schema is
available as a chewBBACA-compatible directory (`--schema-directory`), or from
chewie-NS ([chewbbaca.online](https://chewbbaca.online/)).

### 5. Hierarchical clustering and nomenclature

ReporTree v2.5.4 performs single-linkage hierarchical clustering (HC) on the allele
matrix with `--loci-called 0.95` (samples with <95% of loci called are excluded). The
nomenclature thresholds from Lodhia et al. are applied:

| Level | Allelic distance (AD) | Description |
|-------|----------------------|-------------|
| Lineage | 475 | T1 urogenital, T2 ocular, T2 urogenital, LGV |
| High-level genogroup | 75 | Sub-lineage clusters |
| Low-level genogroup | 25 | Strain-level clusters |

These thresholds were derived from cluster-stability regions (≥5 consecutive
thresholds with Adjusted Wallace Coefficient ≥0.98) and are also available for
GrapeTree MSTreeV2 clustering as described in the paper.

## Usage

### Required parameters

| Parameter | Description | Example |
|-----------|-------------|---------|
| `--samples_tsv` | Tab-separated sample table (`sample_id`, `read1`, `read2`) | `samples.tsv` |
| `--metadata_tsv` | Sample metadata table (`sample_id`, `lineage`, `country`, ...) | `metadata.tsv` |
| `--schema_dir` | chewBBACA-compatible cgMLST schema directory | `/path/to/schema/` |
| `--kraken2_db` | Kraken2 database directory (standard 16 Gb) | `/path/to/db/` |

### Optional parameters

| Parameter | Description | Default |
|-----------|-------------|---------|
| `--ref_fasta` | Reference genome for Pilon polishing (NC_000117.1) | `''` (disabled) |
| `--out_dir` | Output directory | `output/` |
| `--do_qc` | Run FastQC | `true` |
| `--do_trimmomatic` | Run Trimmomatic | `true` |
| `--do_kraken` | Run Kraken2 host-read removal | `true` |
| `--do_assembly` | Run SPAdes de novo assembly | `true` |
| `--do_pilon` | Run Pilon polishing | `false` |
| `--do_allele_call` | Run chewBBACA allele calling | `true` |
| `--do_reportree` | Run ReporTree clustering | `true` |
| `--reportree_analysis` | Clustering method: `HC` (single-linkage) or `GT` (GrapeTree MSTreeV2) | `HC` |
| `--reportree_thresholds` | Nomenclature thresholds | `single-475,single-75,single-25` |
| `--background_alleles` | Pre-computed chewBBACA `results_alleles.tsv` matrix for background isolates | `''` (disabled) |
| `--background_metadata` | Metadata table for the background isolates | `''` (disabled) |
| `--background_min_loci_called` | Minimum fraction of loci called for a background isolate to be retained | `0.95` |

**Note:** ReporTree requires the cgMLST allele matrix, so `--do_reportree true`
requires `--do_allele_call true`. The two options are coupled in this way because
the pipeline passes the allele output channel directly to ReporTree.

### Background dataset for ReporTree

By default, ReporTree clusters only the isolates provided in `--samples_tsv`. This is
useful for outbreak investigations, but for surveillance it is often more informative
to place new isolates in the context of an existing strain panel (e.g. the 1,230-genome
reference set from Lodhia et al.).

The pipeline can merge newly called allele profiles with a pre-computed background
matrix before running ReporTree:

```bash
nextflow run main.nf -c nextflow.config \\
  --samples_tsv samples.tsv \\
  --metadata_tsv metadata.tsv \\
  --schema_dir /path/to/cgmlst_schema/ \\
  --kraken2_db /path/to/kraken2_db/ \\
  --background_alleles background/results_alleles.tsv \\
  --background_metadata background/metadata.tsv \\
  --out_dir output/
```

Requirements for the background files:

- `background_alleles` must be a chewBBACA `results_alleles.tsv` file with the same
  locus naming convention as the schema used for the new isolates (e.g. `CT_001`,
  `CT_002_gatC`, ...).
- `background_metadata` must be a tab-separated metadata table with a `sample_id`
  column; additional columns such as `lineage`, `country`, and `anatomical_site` are
  passed through to ReporTree. If a background isolate has no metadata row, the pipeline
  creates a minimal row with `unknown` values.
- Any loci missing from the background matrix are filled with `0` (treated as missing
  by ReporTree), and background isolates below `--background_min_loci_called` are
  filtered out.

When a background dataset is provided, ReporTree is run once on the combined matrix
(`new isolates + background`) and produces a single set of clustering outputs with
prefix `combined_`.

### Sample table format

`samples.tsv` must be tab-separated with a header row:

```tsv
sample_id	read1	read2
sample1	/path/to/reads_1.fq.gz	/path/to/reads_2.fq.gz
sample2	/path/to/reads_1.fq.gz	/path/to/reads_2.fq.gz
```

### Metadata table format

`metadata_tsv` must be tab-separated with a header row. The column used for lineage
assignment is controlled by the `--metadata2report` argument passed to ReporTree:

```tsv
sample_id	lineage	country	anatomical_site
sample1	LGV	Portugal	urogenital
sample2	T1	UK	urogenital
```

## Output

Each sample produces:

| File | Description |
|------|-------------|
| `*_fastqc.html`, `*_fastqc.zip` | FastQC reports (from `FASTQC`) |
| `*_paired.trim*.fastq.gz` | Trimmed reads (from `TRIMMOMATIC`) |
| `*_chlamydiales.fastq.gz` | Chlamydiales-enriched reads (from `KRAKEN2_FILTER`) |
| `*.scaffolds.fa.gz`, `*.contigs.fa.gz` | SPAdes assemblies (from `SPADES`) |
| `*.polished.fasta` | Pilon-polished assemblies (from `PILON`) |
| `*_results_alleles.tsv` | cgMLST allele matrix (from `CHEWBBACA_ALLELECALL`) |
| `*_metadata_w_partitions.tsv` | ReporTree clustering with metadata (from `REPORTREE`) |
| `*_partitions.tsv` | Partition table at all thresholds |
| `*_dendrogram.nwk` | Newick-format dendrogram |

## Reproducibility

- Nextflow 26.10.x (DSL2)
- nf-core modules: FASTQC 0.13.0, TRIMMOMATIC 0.38 (via biocontainers)
- Container engine: Docker (default) or Singularity/Apptainer
- All tool versions match the Lodhia et al. (2026) methods section

## Notes and limitations

1. **Kraken2 database**: The pipeline requires a Kraken2 database directory
   (`--kraken2_db`). Lodhia et al. used the standard 16 Gb database downloaded on
   2024-09-04. Build your own with `kraken2-build --standard --database db` or
   obtain a pre-built one from [Kraken2's website](https://benlangmead.github.io/aws-indexes/k2).

2. **Assembly QC**: The paper applies 90–110% expected genome size filtering
   (NC_000117.1 = 1,042,519 bp) and ≥95% loci called. The loci-called filter is
   applied in the ReporTree step via `--loci-called 0.95`. The genome-size filter
   can be applied post-hoc to the assembly sizes in the output.

3. **Metadata for ReporTree**: ReporTree requires a metadata table that includes
   at least a `lineage` column (used by `--metadata2report lineage`). Other columns
   (country, anatomical_site) are passed via `--columns_summary_report`.

4. **GrapeTree option**: Set `--reportree_analysis GT` to use GrapeTree MSTreeV2
   clustering instead of single-linkage hierarchical clustering, as performed in
   the paper's supplementary comparisons.

5. **Pilon polishing**: Disabled by default (`--do_pilon false`). Enable with
   `--do_pilon true --ref_fasta NC_000117.1.fna.gz` to replicate the paper's
   polishing step.

6. **chewBBACA schema**: The schema must be in chewBBACA format (directory with
   `schema.json` and FASTA files per locus). Download from Zenodo
   [10.5281/zenodo.17177579](https://doi.org/10.5281/zenodo.17177579) or
   chewie-NS ([chewbbaca.online](https://chewbbaca.online/)).

## nf-core modules vs custom processes

nf-core modules are used where their input/output interfaces match this pipeline's
data flow (`TRIMMOMATIC`). Custom local processes are written for:

- **`FASTQC`** — the nf-core fastqc module's script block references bash loop
  variables (`old_name`/`new_name`) that Nextflow DSL2 attempts to interpolate as
  Groovy variables, causing compilation errors. A local wrapper with a simpler
  interface is used instead.
- **`KRAKEN2_FILTER`** — the nf-core kraken2 module only separates classified from
  unclassified reads. Lodhia et al. keep *only* Chlamydiales reads (taxon ID:
  204428, including all child taxa via `--include-children` semantics) for
  downstream analysis.
- **`SPADES` / `PILON`** — the nf-core spades module requires a 3-read-set input
  (illumina/pacbio/nanopore) plus optional YAML/HMM files; the nf-core pilon module
  expects a BAM alignment as a separate tuple element. Local processes with the
  simplified single-read-set and reference-fasta interfaces are used instead.
- **`CHEWBBACA_ALLELECALL` / `REPORTREE`** — no nf-core equivalents exist for these
  tools, so local processes wrap the chewBBACA v3.3.10 AlleleCall module and the
  ReporTree v2.5.4 single-linkage hierarchical clustering (HC) analysis.

## References

1. Lodhia, Z. et al. (2026). A new core-genome MLST approach for Chlamydia trachomatis
   genomic surveillance and research. *Nature Communications*, 17, 9228.
   DOI: [10.1038/s41467-026-77098-8](https://doi.org/10.1038/s41467-026-77098-8)
2. Machado, J. et al. (2018). chewBBACA: a complete suite of tools for bacterial
   pan-genome analysis. *Bioinformatics*, 34(21), 3727–3729.
3. Mixão, V. et al. (2023). ReporTree: a tool for bacterial genomic surveillance and
   outbreak investigation. *Bioinformatics*, 39(1), btad012.
4. nf-core modules: https://github.com/nf-core/modules

## License

This pipeline is provided as-is for research use. The Lodhia et al. cgMLST schema is
available under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
