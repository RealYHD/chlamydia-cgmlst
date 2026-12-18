// Merge newly called cgMLST allele matrices with an optional pre-computed background
// dataset so that ReporTree (or other clustering tools) can place new isolates in
// the context of existing strains.

process MERGE_CGMLST_BACKGROUND {
    tag "merge_cgmlst"
    label 'process_low'

    conda "/opt/conda/envs/chewbbaca-env"

    input:
    path new_alleles, stageAs: "new_*.tsv"
    path background_alleles
    path foreground_metadata
    path background_metadata

    output:
    path "combined_alleles.tsv", emit: combined_alleles
    path "combined_metadata.tsv", emit: combined_metadata
    path "new_alleles_merged.tsv", emit: new_alleles_merged

    script:
    def has_bg_alleles = background_alleles.name != 'empty_alleles.tsv' ? "--background-alleles ${background_alleles}" : ''
    def has_fg_meta = foreground_metadata.name != 'empty_metadata.tsv' ? "--foreground-metadata ${foreground_metadata}" : ''
    def has_bg_meta = background_metadata.name != 'empty_metadata.tsv' ? "--background-metadata ${background_metadata}" : ''
    def min_loci = params.background_min_loci_called ? "--min-loci-called ${params.background_min_loci_called}" : ''

    """
    cat > merge_cgmlst.py <<'PY'
    import sys, argparse, os
    import pandas as pd

    parser = argparse.ArgumentParser()
    parser.add_argument('--new-alleles', nargs='+', required=True)
    parser.add_argument('--background-alleles')
    parser.add_argument('--foreground-metadata')
    parser.add_argument('--background-metadata')
    parser.add_argument('--output-alleles', required=True)
    parser.add_argument('--output-metadata', required=True)
    parser.add_argument('--output-new-alleles', required=True)
    parser.add_argument('--min-loci-called', type=float, default=0.0)
    args = parser.parse_args()

    # Merge new sample allele matrices
    new_frames = []
    for f in args.new_alleles:
        df = pd.read_csv(f, sep='\t', dtype=str)
        if 'FILE' not in df.columns:
            raise ValueError(f"{f} is missing the FILE column")
        new_frames.append(df)

    if not new_frames:
        raise ValueError("No new sample allele matrices were provided")

    new_alleles = pd.concat(new_frames, ignore_index=True)
    # Keep only columns that are present in all files (intersection)
    common_cols = set.intersection(*(set(df.columns) for df in new_frames))
    new_alleles = new_alleles[sorted(common_cols)]

    # Save merged new-only matrix
    new_alleles.to_csv(args.output_new_alleles, sep='\t', index=False)

    combined = new_alleles.copy()

    # Optionally merge background allele matrix
    if args.background_alleles and os.path.getsize(args.background_alleles) > 0:
        bg = pd.read_csv(args.background_alleles, sep='\t', dtype=str)
        if 'FILE' not in bg.columns:
            raise ValueError("Background alleles file is missing the FILE column")
        # Align columns to the new-alleles schema, filling missing loci with 0
        bg = bg.set_index('FILE').reindex(columns=combined.columns.drop('FILE'), fill_value='0')
        bg = bg.reset_index()
        bg = bg.fillna('0')
        # Ensure column order matches combined
        bg = bg[combined.columns]
        combined = pd.concat([combined, bg], ignore_index=True)

    # Drop duplicate FILE rows (new samples take precedence over background)
    combined = combined.drop_duplicates(subset='FILE', keep='first')
    combined.to_csv(args.output_alleles, sep='\t', index=False)

    # Build metadata: start with foreground metadata if provided
    meta_frames = []
    if args.foreground_metadata and os.path.getsize(args.foreground_metadata) > 0:
        fg_meta = pd.read_csv(args.foreground_metadata, sep='\t', dtype=str)
        if 'sample_id' not in fg_meta.columns:
            raise ValueError("Foreground metadata is missing sample_id column")
        meta_frames.append(fg_meta)

    if args.background_metadata and os.path.getsize(args.background_metadata) > 0:
        bg_meta = pd.read_csv(args.background_metadata, sep='\t', dtype=str)
        if 'sample_id' not in bg_meta.columns:
            raise ValueError("Background metadata is missing sample_id column")
        meta_frames.append(bg_meta)

    if meta_frames:
        metadata = pd.concat(meta_frames, ignore_index=True)
        metadata = metadata.drop_duplicates(subset='sample_id', keep='first')
    else:
        metadata = pd.DataFrame(columns=['sample_id'])

    # Ensure every sample in the allele matrix has a metadata row
    all_samples = set(combined['FILE'])
    existing = set(metadata['sample_id']) if 'sample_id' in metadata.columns else set()
    missing = sorted(all_samples - existing)
    if missing:
        fill = pd.DataFrame({'sample_id': missing})
        # Fill optional lineage/country/anatomical_site with unknown
        for col in ['lineage', 'country', 'anatomical_site']:
            fill[col] = 'unknown'
        metadata = pd.concat([metadata, fill], ignore_index=True)

    metadata.to_csv(args.output_metadata, sep='\t', index=False)
    PY

    python3 merge_cgmlst.py \
        --new-alleles ${new_alleles} \
        ${has_bg_alleles} \
        ${has_fg_meta} \
        ${has_bg_meta} \
        ${min_loci} \
        --output-alleles combined_alleles.tsv \
        --output-metadata combined_metadata.tsv \
        --output-new-alleles new_alleles_merged.tsv
    """

    stub:
    """
    touch combined_alleles.tsv
    touch combined_metadata.tsv
    touch new_alleles_merged.tsv
    """
}
