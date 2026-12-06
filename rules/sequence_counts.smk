"""
Summarize sequence counts from existing metadata for a particular dataset
"""

rule all_sequence_counts:
    input:
        sequence_counts = expand(
            "sequence-counts/{virus}/collapsed_seq_counts.tsv",
            virus=config["datasets"]
        )

rule all_variant_relationships:
    input:
        variant_relationships = expand(
            "sequence-counts/{virus}/variant_relationships.tsv",
            virus=config["datasets"]
        )

rule summarize_clade_sequence_counts:
    input:
        subset_metadata = lambda w: config[w.dataset]["local_metadata"]
    output:
        clade_seq_counts = "sequence-counts/{dataset}/seq_counts.tsv"
    params:
        seq_count_options = lambda w: config[w.dataset]["seq_count_options"]
    shell:
        """
        ./scripts/summarize-clade-sequence-counts \
            --metadata {input.subset_metadata} \
            --output {output.clade_seq_counts} \
            {params.seq_count_options}
        """

def _get_prepare_data_option(wildcards, option_name):
    """
    Return the option for prepare data from the config based on the
    wildcards.dataset values.

    If the *option* exists as a key within config[wildcard.dataset]
    then return as "--{option-name} {option_value}". Or else return an empty string.
    """
    option_value = config.get(wildcards.dataset, {}) \
                         .get(option_name)

    if option_value is not None:
        # Change underscores of YAML keys to dashes for proper CLI option names
        option_name = option_name.replace('_', '-')
        return f'--{option_name} {option_value}'

    return ''

def _get_prepare_data_flag(wildcards, option_name):
    """Return ``--{option-name}`` when config[dataset][option_name] is truthy."""
    if config.get(wildcards.dataset, {}).get(option_name):
        return f"--{option_name.replace('_', '-')}"
    return ''

rule filter_outlier_dates:
    """Filter per-clade collection-date outliers (e.g. year-off-by-one metadata
    typos or low-level lab reference contamination) outside each clade's padded
    active circulation span before preparing clade counts for MLR."""
    input:
        sequence_counts = "sequence-counts/{dataset}/seq_counts.tsv"
    output:
        sequence_counts = "sequence-counts/{dataset}/filtered_seq_counts.tsv"
    log:
        "logs/{dataset}/filter_outlier_dates.txt"
    params:
        min_date = lambda wildcards: _get_prepare_data_option(wildcards, 'min_date'),
        max_date = lambda wildcards: _get_prepare_data_option(wildcards, 'max_date'),
        window_days = lambda wildcards: _get_prepare_data_option(wildcards, 'outlier_window_days'),
        min_window_count = lambda wildcards: _get_prepare_data_option(wildcards, 'outlier_min_window_count'),
        min_freq = lambda wildcards: _get_prepare_data_option(wildcards, 'outlier_min_freq'),
        pad_days = lambda wildcards: _get_prepare_data_option(wildcards, 'outlier_pad_days'),
    shell:
        """
        python ./scripts/filter-outlier-dates.py \
            --seq-counts {input.sequence_counts} \
            {params.min_date} \
            {params.max_date} \
            {params.window_days} \
            {params.min_window_count} \
            {params.min_freq} \
            {params.pad_days} \
            --output-seq-counts {output.sequence_counts} 2>&1 | tee {log}
        """

def _prepare_clade_input(wildcards):
    """Route through filter_outlier_dates only when outlier_pad_days is set."""
    if config.get(wildcards.dataset, {}).get("outlier_pad_days") is not None:
        return f"sequence-counts/{wildcards.dataset}/filtered_seq_counts.tsv"
    return f"sequence-counts/{wildcards.dataset}/seq_counts.tsv"

rule prepare_clade_data:
    """Preparing clade counts for analysis"""
    input:
        sequence_counts = _prepare_clade_input
    output:
        sequence_counts = "sequence-counts/{dataset}/prepared_seq_counts.tsv"
    log:
        "logs/{dataset}/prepare_clade_data.txt"
    params:
        min_date = lambda wildcards: _get_prepare_data_option(wildcards, 'min_date'),
        max_date = lambda wildcards: _get_prepare_data_option(wildcards, 'max_date'),
        location_min_seq = lambda wildcards: _get_prepare_data_option(wildcards, 'location_min_seq'),
        location_min_seq_days = lambda wildcards: _get_prepare_data_option(wildcards, 'location_min_seq_days'),
        excluded_locations = lambda wildcards: _get_prepare_data_option(wildcards, 'excluded_locations'),
        clade_min_count = lambda wildcards: _get_prepare_data_option(wildcards, 'clade_min_count'),
        clade_min_freq = lambda wildcards: _get_prepare_data_option(wildcards, 'clade_min_freq'),
        clade_min_count_days = lambda wildcards: _get_prepare_data_option(wildcards, 'clade_min_count_days'),
        force_include_clades = lambda wildcards: _get_prepare_data_option(wildcards, 'force_include_clades'),
        force_exclude_clades = lambda wildcards: _get_prepare_data_option(wildcards, 'force_exclude_clades'),
        drop_other = lambda wildcards: _get_prepare_data_flag(wildcards, 'drop_other')
    shell:
        """
        python ./scripts/prepare-data.py \
            --seq-counts {input.sequence_counts} \
            {params.min_date} \
            {params.max_date} \
            {params.location_min_seq} \
            {params.location_min_seq_days} \
            {params.excluded_locations} \
            {params.clade_min_count} \
            {params.clade_min_freq} \
            {params.clade_min_count_days} \
            {params.force_include_clades} \
            {params.force_exclude_clades} \
            {params.drop_other} \
            --output-seq-counts {output.sequence_counts} 2>&1 | tee {log}
        """

rule collapse_sequence_counts:
    "Collapsing Pango lineages, based on sequence count threshold"
    input:
        sequence_counts = "sequence-counts/{dataset}/prepared_seq_counts.tsv",
    output:
        sequence_counts = "sequence-counts/{dataset}/collapsed_seq_counts.tsv"
    log:
        "logs/{dataset}/collapse_sequence_counts.txt"
    params:
        collapse_threshold = lambda wildcards: _get_prepare_data_option(wildcards, 'collapse_threshold'),
        min_core_count = lambda wildcards: _get_prepare_data_option(wildcards, 'min_core_count'),
    shell:
        """
        python ./scripts/collapse-lineage-counts.py \
            --seq-counts {input.sequence_counts} \
            {params.collapse_threshold} \
            {params.min_core_count} \
            --output-seq-counts {output.sequence_counts} 2>&1 | tee {log}
        """

rule pango_relationships:
    "Prepare Pango relationships based on sequence counts"
    input:
        sequence_counts = "sequence-counts/{dataset}/collapsed_seq_counts.tsv",
    output:
        relationships = "sequence-counts/{dataset}/variant_relationships.tsv"
    log:
        "logs/{dataset}/pango_relationships.txt"
    shell:
        """
        python ./scripts/prepare-pango-relationships.py \
            --seq-counts {input.sequence_counts} \
            --output-relationships {output.relationships} 2>&1 | tee {log}
        """
