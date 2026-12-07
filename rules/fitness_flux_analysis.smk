"""
This part of the workflow runs the fitness-flux analysis: a Python port of
fitness-flux-analysis/fitness-flux.nb. For each analysis dataset it aggregates
the per-season MLR estimates into a scaffolded fitness scale, gathers empirical
frequencies and mean dates, characterizes the fitness wave (the "flux"), and
joins mutation counts to fitness. Outputs land in fitness-flux-analysis/results/
and are visualized by viz/fitness-flux.html.
"""

FITNESS_FLUX_ANALYSES = ["h3n2_clades", "sarscov2_clades", "sarscov2_lineages"]

# Pin {analysis} to the dataset names so the greedy wildcard can't, e.g., claim
# "{analysis}_frequencies.tsv" for "..._seasonal_frequencies.tsv".
wildcard_constraints:
    analysis = "|".join(FITNESS_FLUX_ANALYSES)

FITNESS_FLUX_OUTPUTS = [
    "direct_fitness.tsv",
    "scaffolded_fitness.tsv",
    "frequencies.tsv",
    "mean_date.tsv",
    "flux_timeseries.tsv",
    "flux_summary.json",
    "mutation_fitness.tsv",
    "colors.tsv",
    "seasonal_frequencies.tsv",
]

# The sarscov2_clades clade colors come from a Nextstrain ncov auspice tree; the other
# datasets derive colors from a Rainbow gradient and need no external input.
#
# fitness_flux_colors reads only meta.colorings from the tree, so we commit a small
# tree-stripped metadata JSON (NCOV_META_JSON) as a pinned input. Like the *_mut_counts.tsv
# files it has no producing rule, so the default workflow builds it offline with no
# authentication. The full tree is large and its download requires `nextstrain login`; it is
# fetched to results/ (gitignored) and stripped only when refreshing the committed metadata:
#   snakemake fitness-flux-analysis/results/ncov_global_all-time_6k_2026-03-02_meta.json
#   cp fitness-flux-analysis/results/ncov_global_all-time_6k_2026-03-02_meta.json \
#      fitness-flux-analysis/source-data/ncov_global_all-time_6k_2026-03-02_meta.json
#   git add fitness-flux-analysis/source-data/ncov_global_all-time_6k_2026-03-02_meta.json && git commit
NCOV_TREE_URL = "https://nextstrain.org/groups/blab/ncov/global/all-time/6k/2026-03-02"
NCOV_TREE_JSON = "fitness-flux-analysis/results/ncov_global_all-time_6k_2026-03-02.json"
NCOV_META_RESULTS = "fitness-flux-analysis/results/ncov_global_all-time_6k_2026-03-02_meta.json"
NCOV_META_JSON = "fitness-flux-analysis/source-data/ncov_global_all-time_6k_2026-03-02_meta.json"


def _fitness_flux_season_inputs(wildcards):
    """The MLR results that an analysis dataset consumes: either a single full-span
    dataset (``sarscov2_clades``, ``h3n2_clades``) or per-season windows
    (``sarscov2_lineages_*``)."""
    if wildcards.analysis in config["datasets"]:
        return [f"mlr-estimates/{wildcards.analysis}/mlr_results.json"]
    members = [
        dataset
        for dataset in config["datasets"]
        if dataset.startswith(wildcards.analysis + "_")
    ]
    return expand("mlr-estimates/{member}/mlr_results.json", member=members)


rule fitness_flux_gather_fitness:
    input:
        mlr = _fitness_flux_season_inputs
    output:
        "fitness-flux-analysis/results/{analysis}_direct_fitness.tsv"
    log:
        "logs/fitness_flux/{analysis}_gather_fitness.txt"
    shell:
        """
        python -u fitness-flux-analysis/scripts/gather_fitness.py \
            --dataset {wildcards.analysis} \
            --mlr-dir mlr-estimates \
            --output {output} 2>&1 | tee {log}
        """


rule fitness_flux_scaffold_fitness:
    input:
        mlr = _fitness_flux_season_inputs
    output:
        "fitness-flux-analysis/results/{analysis}_scaffolded_fitness.tsv"
    log:
        "logs/fitness_flux/{analysis}_scaffold_fitness.txt"
    shell:
        """
        python -u fitness-flux-analysis/scripts/scaffold_fitness.py \
            --dataset {wildcards.analysis} \
            --mlr-dir mlr-estimates \
            --output {output} 2>&1 | tee {log}
        """


rule fitness_flux_gather_frequencies:
    input:
        mlr = _fitness_flux_season_inputs,
        scaffolded = "fitness-flux-analysis/results/{analysis}_scaffolded_fitness.tsv"
    output:
        frequencies = "fitness-flux-analysis/results/{analysis}_frequencies.tsv",
        mean_date = "fitness-flux-analysis/results/{analysis}_mean_date.tsv"
    log:
        "logs/fitness_flux/{analysis}_gather_frequencies.txt"
    shell:
        """
        python -u fitness-flux-analysis/scripts/gather_frequencies.py \
            --dataset {wildcards.analysis} \
            --mlr-dir mlr-estimates \
            --scaffolded {input.scaffolded} \
            --frequencies-output {output.frequencies} \
            --mean-date-output {output.mean_date} 2>&1 | tee {log}
        """


rule fitness_flux_wave:
    input:
        scaffolded = "fitness-flux-analysis/results/{analysis}_scaffolded_fitness.tsv",
        frequencies = "fitness-flux-analysis/results/{analysis}_frequencies.tsv"
    output:
        timeseries = "fitness-flux-analysis/results/{analysis}_flux_timeseries.tsv",
        summary = "fitness-flux-analysis/results/{analysis}_flux_summary.json"
    params:
        # Virus-keyed generation time (helper defined in rules/mlr_estimates.smk).
        # For SARS-CoV-2 this expands to the per-variant pre/post-Omicron flags, so
        # the velocity time-axis uses a frequency-weighted generation time.
        generation_time = lambda wildcards: _generation_time_options(wildcards.analysis)
    log:
        "logs/fitness_flux/{analysis}_wave.txt"
    shell:
        """
        python -u fitness-flux-analysis/scripts/fitness_wave.py \
            --dataset {wildcards.analysis} \
            --scaffolded {input.scaffolded} \
            --frequencies {input.frequencies} \
            {params.generation_time} \
            --timeseries-output {output.timeseries} \
            --summary-output {output.summary} 2>&1 | tee {log}
        """


# Datasets annualized for the Łuksza & Lässig (2014) per-year comparison. H3N2 has
# a single generation time (τ = 3.2 d, exact conversion); SARS-CoV-2 clades split
# pre/post-Omicron (5.0/3.2 d) so the script uses the frequency-weighted mean τ and
# flags the per-year magnitudes as approximate. Lineages are excluded (the clade-level
# series is the flux figure's basis).
ANNUALIZE_ANALYSES = ["h3n2_clades", "sarscov2_clades"]

# Clade datasets paired with an anchored time-varying clade-fitness model
# (TimeVaryingMLR) so readers can toggle Constant | Varying across all four
# interactive figures. Pango lineages stay constant-only.
TIME_VARYING_ANALYSES = ["h3n2_clades", "sarscov2_clades"]

TIME_VARYING_OUTPUTS = [
    "varying_flux_timeseries.tsv",
    "varying_flux_summary.json",
    "varying_variant_fitness.tsv",
    "varying_seasonal_frequencies.tsv",
]


rule fitness_flux_varying:
    """Compute time-varying fitness flux (Mustonen & Lässig cumulative flux Phi(t)),
    per-date clade positions y_v(t) = Phi(t) + s_v(t), Fisher variance-vs-flux check,
    and continuous modeled frequencies from TimeVaryingMLR."""
    input:
        varying_mlr = "mlr-estimates/{analysis}/mlr_varying_results.json",
        frequencies = "fitness-flux-analysis/results/{analysis}_frequencies.tsv",
        scaffolded = "fitness-flux-analysis/results/{analysis}_scaffolded_fitness.tsv"
    output:
        timeseries = "fitness-flux-analysis/results/{analysis}_varying_flux_timeseries.tsv",
        summary = "fitness-flux-analysis/results/{analysis}_varying_flux_summary.json",
        variant_fitness = "fitness-flux-analysis/results/{analysis}_varying_variant_fitness.tsv",
        seasonal = "fitness-flux-analysis/results/{analysis}_varying_seasonal_frequencies.tsv"
    wildcard_constraints:
        analysis = "|".join(TIME_VARYING_ANALYSES)
    params:
        generation_time = lambda wildcards: _generation_time_options(wildcards.analysis)
    log:
        "logs/fitness_flux/{analysis}_varying.txt"
    shell:
        """
        python -u fitness-flux-analysis/scripts/varying_fitness_flux.py \
            --dataset {wildcards.analysis} \
            --varying-mlr {input.varying_mlr} \
            --frequencies {input.frequencies} \
            --scaffolded {input.scaffolded} \
            {params.generation_time} \
            --timeseries-output {output.timeseries} \
            --summary-output {output.summary} \
            --variant-fitness-output {output.variant_fitness} \
            --seasonal-output {output.seasonal} 2>&1 | tee {log}
        """


rule fitness_flux_annualize:
    """Annualize a per-generation fitness flux/variance series (both × G², G = 365.25/τ)
    for comparison to Łuksza & Lässig (2014)'s per-year influenza fitness flux/variance.
    Writes the per-gen / per-year / L&L table as JSON and asserts the variance→flux
    Fisher slope is unchanged by the rescaling (a built-in units check)."""
    input:
        timeseries = "fitness-flux-analysis/results/{analysis}_flux_timeseries.tsv",
        summary = "fitness-flux-analysis/results/{analysis}_flux_summary.json"
    output:
        "fitness-flux-analysis/results/{analysis}_annualized_flux.json"
    wildcard_constraints:
        analysis = "|".join(ANNUALIZE_ANALYSES)
    log:
        "logs/fitness_flux/{analysis}_annualize.txt"
    shell:
        """
        python -u fitness-flux-analysis/scripts/annualize_flux.py \
            --dataset {wildcards.analysis} \
            --timeseries {input.timeseries} \
            --summary {input.summary} \
            --output {output} 2>&1 | tee {log}
        """


rule fitness_flux_mutation_fitness:
    input:
        mut_counts = "fitness-flux-analysis/source-data/{analysis}_mut_counts.tsv",
        scaffolded = "fitness-flux-analysis/results/{analysis}_scaffolded_fitness.tsv",
        mean_date = "fitness-flux-analysis/results/{analysis}_mean_date.tsv"
    output:
        "fitness-flux-analysis/results/{analysis}_mutation_fitness.tsv"
    log:
        "logs/fitness_flux/{analysis}_mutation_fitness.txt"
    shell:
        """
        python -u fitness-flux-analysis/scripts/mutation_fitness.py \
            --mut-counts {input.mut_counts} \
            --scaffolded {input.scaffolded} \
            --mean-date {input.mean_date} \
            --output {output} 2>&1 | tee {log}
        """


def _fitness_flux_colors_inputs(wildcards):
    inputs = {
        "scaffolded": f"fitness-flux-analysis/results/{wildcards.analysis}_scaffolded_fitness.tsv",
        "mean_date": f"fitness-flux-analysis/results/{wildcards.analysis}_mean_date.tsv",
        "frequencies": f"fitness-flux-analysis/results/{wildcards.analysis}_frequencies.tsv",
    }
    if wildcards.analysis == "sarscov2_clades":
        inputs["ncov"] = NCOV_META_JSON
    return inputs


rule download_ncov_tree:
    """Fetch the full Nextstrain ncov auspice tree (requires `nextstrain login`). Refresh-only:
    writes to results/ (gitignored) and is not part of the default `all` target -- the committed
    NCOV_META_JSON is what fitness_flux_colors reads. `nextstrain remote download` also writes
    _root-sequence / _tip-frequencies sidecars alongside the tree; only the tree is used."""
    output:
        NCOV_TREE_JSON
    params:
        url = NCOV_TREE_URL,
        prefix = NCOV_TREE_JSON[:-len(".json")],
    shell:
        "nextstrain remote download {params.url} {params.prefix}"


rule strip_ncov_tree:
    """Drop the heavy `tree` from the auspice JSON, keeping `meta` (colorings etc.) that
    fitness_flux_colors needs. Refresh-only: copy the output over NCOV_META_JSON and commit it."""
    input:
        NCOV_TREE_JSON
    output:
        NCOV_META_RESULTS
    shell:
        "python -u fitness-flux-analysis/scripts/strip_ncov_tree.py --tree {input} --output {output}"


rule fitness_flux_colors:
    input:
        unpack(_fitness_flux_colors_inputs)
    output:
        "fitness-flux-analysis/results/{analysis}_colors.tsv"
    params:
        ncov_flag = lambda w: f"--ncov-json {NCOV_META_JSON}" if w.analysis == "sarscov2_clades" else ""
    log:
        "logs/fitness_flux/{analysis}_colors.txt"
    shell:
        """
        python -u fitness-flux-analysis/scripts/colors.py \
            --dataset {wildcards.analysis} \
            --scaffolded {input.scaffolded} \
            --mean-date {input.mean_date} \
            --frequencies {input.frequencies} \
            {params.ncov_flag} \
            --output {output} 2>&1 | tee {log}
        """


rule fitness_flux_seasonal_frequencies:
    input:
        mlr = _fitness_flux_season_inputs
    output:
        "fitness-flux-analysis/results/{analysis}_seasonal_frequencies.tsv"
    log:
        "logs/fitness_flux/{analysis}_seasonal_frequencies.txt"
    shell:
        """
        python -u fitness-flux-analysis/scripts/seasonal_frequencies.py \
            --dataset {wildcards.analysis} \
            --mlr-dir mlr-estimates \
            --output {output} 2>&1 | tee {log}
        """


def _viz_fitness_flux_inputs(wildcards):
    inputs = {
        "frequencies": f"fitness-flux-analysis/results/{wildcards.analysis}_frequencies.tsv",
        "scaffolded": f"fitness-flux-analysis/results/{wildcards.analysis}_scaffolded_fitness.tsv",
        "colors": f"fitness-flux-analysis/results/{wildcards.analysis}_colors.tsv",
    }
    if wildcards.analysis in TIME_VARYING_ANALYSES:
        inputs["varying_fitness"] = (
            f"fitness-flux-analysis/results/{wildcards.analysis}_varying_variant_fitness.tsv"
        )
    return inputs


rule viz_fitness_flux_data:
    """Build the data.json (per dataset) for the time-vs-fitness AND
    frequency-vs-fitness components: the frequency/fitness join plus the embedded
    variant color table (and optional time-varying log fitness for clade analyses).
    The two components consume identical data (one plots it against time, the other
    against frequency), so build once and copy."""
    input:
        unpack(_viz_fitness_flux_inputs)
    output:
        fitness = "viz/time-vs-fitness/data/{analysis}.json",
        freq_vs_fitness = "viz/frequency-vs-fitness/data/{analysis}.json"
    params:
        varying_flag = lambda w: (
            f"--varying-fitness fitness-flux-analysis/results/{w.analysis}_varying_variant_fitness.tsv"
            if w.analysis in TIME_VARYING_ANALYSES
            else ""
        )
    log:
        "logs/fitness_flux/{analysis}_viz_fitness_flux.txt"
    shell:
        """
        python -u fitness-flux-analysis/scripts/viz_fitness_flux_data.py \
            --frequencies {input.frequencies} \
            --scaffolded {input.scaffolded} \
            {params.varying_flag} \
            --colors {input.colors} \
            --output {output.fitness} 2>&1 | tee {log}
        cp {output.fitness} {output.freq_vs_fitness}
        """


def _viz_frequency_panels_inputs(wildcards):
    inputs = {
        "seasonal": f"fitness-flux-analysis/results/{wildcards.analysis}_seasonal_frequencies.tsv",
        "colors": f"fitness-flux-analysis/results/{wildcards.analysis}_colors.tsv",
    }
    if wildcards.analysis in TIME_VARYING_ANALYSES:
        inputs["varying_seasonal"] = (
            f"fitness-flux-analysis/results/{wildcards.analysis}_varying_seasonal_frequencies.tsv"
        )
    return inputs


rule viz_frequency_panels_data:
    """Build the time-vs-frequency component's data.json (per dataset): the
    per-season empirical/modeled frequencies (plus optional varying modeled
    frequencies) and the embedded color table."""
    input:
        unpack(_viz_frequency_panels_inputs)
    output:
        "viz/time-vs-frequency/data/{analysis}.json"
    params:
        varying_flag = lambda w: (
            f"--varying-seasonal fitness-flux-analysis/results/{w.analysis}_varying_seasonal_frequencies.tsv"
            if w.analysis in TIME_VARYING_ANALYSES
            else ""
        )
    log:
        "logs/fitness_flux/{analysis}_viz_frequency_panels.txt"
    shell:
        """
        python -u fitness-flux-analysis/scripts/viz_frequency_panels_data.py \
            --seasonal {input.seasonal} \
            {params.varying_flag} \
            --colors {input.colors} \
            --output {output} 2>&1 | tee {log}
        """


def _viz_variance_flux_inputs(wildcards):
    inputs = {
        "timeseries": f"fitness-flux-analysis/results/{wildcards.analysis}_flux_timeseries.tsv",
        "summary": f"fitness-flux-analysis/results/{wildcards.analysis}_flux_summary.json",
    }
    if wildcards.analysis in TIME_VARYING_ANALYSES:
        inputs["varying_timeseries"] = (
            f"fitness-flux-analysis/results/{wildcards.analysis}_varying_flux_timeseries.tsv"
        )
        inputs["varying_summary"] = (
            f"fitness-flux-analysis/results/{wildcards.analysis}_varying_flux_summary.json"
        )
    return inputs


rule viz_variance_flux_data:
    """Build the variance-vs-flux component's data.json (per dataset): the daily
    fitness-wave timeseries (variance + velocity) plus the variance-vs-velocity
    regression (and optional varying series/fit), for the four-panel figure."""
    input:
        unpack(_viz_variance_flux_inputs)
    output:
        "viz/variance-vs-flux/data/{analysis}.json"
    params:
        varying_flags = lambda w: (
            f"--varying-timeseries fitness-flux-analysis/results/{w.analysis}_varying_flux_timeseries.tsv "
            f"--varying-summary fitness-flux-analysis/results/{w.analysis}_varying_flux_summary.json"
            if w.analysis in TIME_VARYING_ANALYSES
            else ""
        )
    log:
        "logs/fitness_flux/{analysis}_viz_variance_flux.txt"
    shell:
        """
        python -u fitness-flux-analysis/scripts/viz_variance_flux_data.py \
            --timeseries {input.timeseries} \
            --summary {input.summary} \
            {params.varying_flags} \
            --output {output} 2>&1 | tee {log}
        """


rule viz_meta:
    """Emit each component's meta.json manifest (dataset ids + labels + default)
    for the dashboard selector and dev harness. Content is shared, so write both."""
    output:
        fitness_flux = "viz/time-vs-fitness/meta.json",
        frequency_panels = "viz/time-vs-frequency/meta.json",
        frequency_vs_fitness = "viz/frequency-vs-fitness/meta.json",
        variance_vs_flux = "viz/variance-vs-flux/meta.json"
    log:
        "logs/fitness_flux/viz_meta.txt"
    shell:
        """
        python -u fitness-flux-analysis/scripts/viz_meta.py --output {output.fitness_flux} 2>&1 | tee {log}
        python -u fitness-flux-analysis/scripts/viz_meta.py --output {output.frequency_panels} 2>&1 | tee -a {log}
        python -u fitness-flux-analysis/scripts/viz_meta.py --output {output.frequency_vs_fitness} 2>&1 | tee -a {log}
        python -u fitness-flux-analysis/scripts/viz_meta.py --output {output.variance_vs_flux} 2>&1 | tee -a {log}
        """


# Component directories whose data/{analysis}.json the fitness-flux stage builds.
FITNESS_FLUX_VIZ_COMPONENTS = [
    "time-vs-fitness",
    "time-vs-frequency",
    "frequency-vs-fitness",
    "variance-vs-flux",
]


def fitness_flux_outputs_for(analyses):
    """Fitness-flux results + viz JSONs for the given analyses (a subset of
    FITNESS_FLUX_ANALYSES). Shared by all_fitness_flux and the per-virus targets so
    they stay in sync. The viz meta.json manifests are added by the callers (they
    are shared across all analyses, not per-analysis)."""
    outs = expand(
        "fitness-flux-analysis/results/{analysis}_{output}",
        analysis=analyses, output=FITNESS_FLUX_OUTPUTS,
    )
    outs += expand(
        "fitness-flux-analysis/results/{analysis}_annualized_flux.json",
        analysis=[a for a in analyses if a in ANNUALIZE_ANALYSES],
    )
    outs += expand(
        "fitness-flux-analysis/results/{analysis}_{output}",
        analysis=[a for a in analyses if a in TIME_VARYING_ANALYSES],
        output=TIME_VARYING_OUTPUTS,
    )
    outs += expand(
        "viz/{component}/data/{analysis}.json",
        component=FITNESS_FLUX_VIZ_COMPONENTS, analysis=analyses,
    )
    return outs


# The viz meta.json manifests list every dataset for the dashboard selector, so
# they are shared across viruses (not per-analysis) and cheap/credential-free.
FITNESS_FLUX_VIZ_META = expand(
    "viz/{component}/meta.json", component=FITNESS_FLUX_VIZ_COMPONENTS,
)


rule all_fitness_flux:
    input:
        fitness_flux_outputs_for(FITNESS_FLUX_ANALYSES),
        FITNESS_FLUX_VIZ_META
