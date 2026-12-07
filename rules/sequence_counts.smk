"""
Summarize sequence counts from existing metadata for a particular dataset
"""
import json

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

def _raw_seq_counts_input(wildcards):
    """Return overridden clade counts when the dataset configures
    `clade_pango_overrides`, otherwise raw `seq_counts.tsv`."""
    if config.get(wildcards.dataset, {}).get("clade_pango_overrides"):
        return f"sequence-counts/{wildcards.dataset}/overridden_seq_counts.tsv"
    return f"sequence-counts/{wildcards.dataset}/seq_counts.tsv"

rule override_clade_counts:
    """Temporarily reassign sequence counts for newly designated clades from
    their Pango lineages in local metadata until upstream Nextclade/GenBank
    metadata propagates the new clade calls."""
    input:
        seq_counts = "sequence-counts/{dataset}/seq_counts.tsv",
        subset_metadata = lambda w: config[w.dataset]["local_metadata"]
    output:
        clade_seq_counts = "sequence-counts/{dataset}/overridden_seq_counts.tsv"
    log:
        "logs/{dataset}/override_clade_counts.txt"
    params:
        seq_count_options = lambda w: config[w.dataset]["seq_count_options"],
        overrides = lambda w: json.dumps(
            config[w.dataset].get("clade_pango_overrides", {}),
            sort_keys=True,
        ),
        pango_column = lambda w: config[w.dataset].get(
            "clade_override_pango_column", "Nextclade_pango"
        )
    shell:
        """
        python ./scripts/override-clade-counts.py \
            --seq-counts {input.seq_counts} \
            --metadata {input.subset_metadata} \
            --pango-column {params.pango_column} \
            --overrides {params.overrides:q} \
            {params.seq_count_options} \
            --output {output.clade_seq_counts} 2>&1 | tee {log}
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
        sequence_counts = _raw_seq_counts_input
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

def _uses_post_collapse_outlier_qc(dataset):
    """Pango-lineage datasets collapse rare sublineages into parents first, then
    filter active-circulation date outliers on the collapsed counts."""
    ds = config.get(dataset, {})
    return (ds.get("collapse_threshold") or 1) > 1 and ds.get("outlier_pad_days") is not None


def _final_seq_counts_input(wildcards):
    if _uses_post_collapse_outlier_qc(wildcards.dataset):
        return f"sequence-counts/{wildcards.dataset}/clean_seq_counts.tsv"
    return f"sequence-counts/{wildcards.dataset}/collapsed_seq_counts.tsv"


def _prepare_clade_input(wildcards):
    """Route clade datasets through pre-prepare filter_outlier_dates when
    outlier_pad_days is set (collapsed lineage datasets filter post-collapse)."""
    if (
        config.get(wildcards.dataset, {}).get("outlier_pad_days") is not None
        and not _uses_post_collapse_outlier_qc(wildcards.dataset)
    ):
        return f"sequence-counts/{wildcards.dataset}/filtered_seq_counts.tsv"
    return _raw_seq_counts_input(wildcards)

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
        collapse_min_freq = lambda wildcards: _get_prepare_data_option(wildcards, 'collapse_min_freq'),
        collapse_freq_window = lambda wildcards: _get_prepare_data_option(wildcards, 'collapse_freq_window'),
        min_core_count = lambda wildcards: _get_prepare_data_option(wildcards, 'min_core_count'),
        max_rollup_gap_days = lambda wildcards: _get_prepare_data_option(wildcards, 'max_rollup_gap_days'),
        drop_other = lambda wildcards: _get_prepare_data_flag(wildcards, 'drop_other')
    shell:
        """
        python ./scripts/collapse-lineage-counts.py \
            --seq-counts {input.sequence_counts} \
            {params.collapse_threshold} \
            {params.collapse_min_freq} \
            {params.collapse_freq_window} \
            {params.min_core_count} \
            {params.max_rollup_gap_days} \
            {params.drop_other} \
            --output-seq-counts {output.sequence_counts} 2>&1 | tee {log}
        """

rule filter_collapsed_outlier_dates:
    """Filter per-lineage collection-date outliers outside each collapsed Pango
    lineage's padded active circulation span (post-collapse so rolled-up rare
    sublineages are included in active-span detection and cleaned too)."""
    input:
        sequence_counts = "sequence-counts/{dataset}/collapsed_seq_counts.tsv"
    output:
        sequence_counts = "sequence-counts/{dataset}/clean_seq_counts.tsv"
    log:
        "logs/{dataset}/filter_collapsed_outlier_dates.txt"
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

rule pango_relationships:
    "Prepare Pango relationships based on sequence counts"
    input:
        sequence_counts = _final_seq_counts_input,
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
