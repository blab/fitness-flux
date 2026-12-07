#!/usr/bin/env python
# coding: utf-8

import argparse
import numpy as np
import pandas as pd
import os
import yaml
import json
import evofr as ef
from datetime import date

from generation_time import generation_time_for, load_aliasor

def parse_with_default(cf, var, dflt):
    if var in cf:
        return cf[var]
    else:
        print(f"Using default value for {var}")
        return dflt

def parse_generation_time(cf_m):
    tau = parse_with_default(cf_m, "generation_time", 4.8)
    return tau

def parse_pool_scale(cf_m):
    pool_scale = parse_with_default(cf_m, "pool_scale", 0.1)
    return pool_scale

class NUTS_from_MAP:
    def __init__(self, num_warmup, num_samples, iters, lr, dense_mass=None, max_tree_depth=None):
        self.num_warmup = num_warmup
        self.num_samples = num_samples
        self.iters = iters
        self.lr = lr
        self.dense_mass = dense_mass
        self.max_tree_depth = max_tree_depth

    def fit(self, model, data, name=None):
        init_strat, _ = ef.init_to_MAP(model, data, iters=self.iters, lr=self.lr)
        # Dense mass matrix scales O(V^2) in parameters: great for constant
        # clade fits (V <= 100), infeasible for wide Pango-lineage fits or
        # time-varying models with hundreds of active temporal modes.
        use_dense = (
            self.dense_mass
            if self.dense_mass is not None
            else (len(data.var_names) <= 100 and not isinstance(model, ef.TimeVaryingMLR))
        )
        nuts_kwargs = {
            "num_warmup": self.num_warmup,
            "num_samples": self.num_samples,
            "init_strategy": init_strat,
            "dense_mass": use_dense,
            "predict_obs": False,
        }
        if self.max_tree_depth is not None:
            nuts_kwargs["max_tree_depth"] = self.max_tree_depth
        elif isinstance(model, ef.TimeVaryingMLR):
            # Log-concave active-span GP posterior mixes identically at depth 7
            # in ~1/7th the wall time of depth 10 (~2 min vs ~13 min per virus).
            nuts_kwargs["max_tree_depth"] = 7
        depth_info = f", max_tree_depth={nuts_kwargs.get('max_tree_depth', 10)}"
        print(f"NUTS mass matrix: {'dense' if use_dense else 'diagonal'} (V={len(data.var_names)}{depth_info})")
        inference_method = ef.InferNUTS(**nuts_kwargs)
        return inference_method.fit(model, data, name=name)


def parse_inference_method(method_name, lr, iters, num_warmup, num_samples):
    if method_name == "FullRank":
        method = ef.InferFullRank(lr=lr, iters=iters, num_samples=num_samples)
    elif method_name == "MAP":
        method = ef.InferMAP(lr=lr, iters=iters)
    elif method_name == "NUTS":
        method = NUTS_from_MAP(
            num_warmup=num_warmup, num_samples=num_samples, iters=iters, lr=lr
        )
    else:  # Default is full rank
        method = ef.InferFullRank(lr=lr, iters=iters, num_samples=num_samples)
    return method


class MLRConfig:
    def __init__(self, path):
        self.path = path
        self.config = self.read_config(path)

    def read_config(self, path):
        with open(path, "r") as file:
            config = yaml.safe_load(file)
        return config

    def load_data(self, override_seq_path=None):
        data_cf = self.config["data"]

        # Load sequence count data
        seq_path = override_seq_path or data_cf["seq_path"]
        if seq_path.endswith(".tsv"):
            raw_seq = pd.read_csv(seq_path, sep="\t")
        else:
            raw_seq = pd.read_csv(seq_path)

        # Load locations
        if "locations" in data_cf:
            locations = data_cf["locations"]
        else:
            # Check if raw_seq has location column
            locations = pd.unique(raw_seq["location"])

        return raw_seq, locations

    def load_model(
        self,
        override_hier=None,
        generation_time=4.8,
        time_varying=False,
        knot_step=90,
        length_scale=180.0,
        sigma_delta=0.003,
        tv_prior="matern32",
    ):
        model_cf = self.config["model"]

        # Processing generation time
        tau = generation_time
        forecast_L = parse_with_default(model_cf, "forecast_L", dflt=30)
        hier = parse_with_default(model_cf, "hierarchical", dflt=False)
        if override_hier is not None:
            hier = override_hier

        print("hierarchical:", hier)

        # Processing likelihoods
        if time_varying:
            if hier:
                raise ValueError("--time-varying is not supported with --hier")
            print(
                f"TimeVaryingMLR: prior={tv_prior}, knot_step={knot_step}d, "
                f"length_scale={length_scale}d, sigma_delta={sigma_delta}/day"
            )
            model = ef.TimeVaryingMLR(
                tau=tau,
                knot_step=knot_step,
                prior=tv_prior,
                length_scale=length_scale,
                fixed_sigma=sigma_delta,
            )
        elif hier:
            ps = parse_pool_scale(model_cf)
            print("Hierarchical pool scale:", ps)
            model = ef.HierMLR(tau=tau, pool_scale=ps)
        else:
            model = ef.MultinomialLogisticRegression(tau=tau)
        model.forecast_L = forecast_L
        return model, hier

    def load_optim(self):
        infer_cf = self.config["inference"]
        lr = float(parse_with_default(infer_cf, "lr", dflt=1e-2))
        iters = int(parse_with_default(infer_cf, "iters", dflt=50000))
        num_warmup = int(parse_with_default(infer_cf, "num_warmup", dflt=500))
        num_samples = int(
            parse_with_default(infer_cf, "num_samples", dflt=1500)
        )

        method_name = parse_with_default(infer_cf, "method", dflt="FullRank")
        inference_method = parse_inference_method(
            method_name, lr, iters, num_warmup, num_samples
        )
        return inference_method

    def load_settings(self, override_export_path=None):
        settings_cf = self.config["settings"]
        fit = parse_with_default(settings_cf, "fit", dflt=False)
        save = parse_with_default(settings_cf, "save", dflt=False)
        load = parse_with_default(settings_cf, "load", dflt=False)
        export_json = parse_with_default(
            settings_cf, "export_json", dflt=False
        )
        export_path = override_export_path or parse_with_default(
            settings_cf, "export_path", dflt=None
        )
        return fit, save, load, export_json, export_path




def fit_models(rs, locations, model, inference_method, hier, path, save, pivot=None):
    multi_posterior = ef.MultiPosterior()

    if hier:
        # Subset data to locations of interest
        raw_seq = rs[rs.location.isin(locations)]
        data = ef.HierFrequencies(raw_seq=raw_seq, pivot=pivot, group="location")

        # Fit model
        posterior = inference_method.fit(model, data, name="hierarchical")

        multi_posterior.add_posterior(posterior=posterior)

        if save:
            posterior.save_posterior(f"{path}/models/hierarchical.json")
    else:
        for location in locations:
            # Subset to data of interest
            raw_seq = rs[rs.location == location].copy()

            # Check to see if location available
            if len(raw_seq) == 0:
                print(f"Location {location} not in data")
                continue

            data = ef.VariantFrequencies(raw_seq=raw_seq, pivot=pivot)

            # Fit model
            posterior = inference_method.fit(model, data, name=location)

            # Add posterior to group
            multi_posterior.add_posterior(posterior=posterior)

            # if save, save
            if save:
                posterior.save_posterior(f"{path}/models/{location}.json")

    return multi_posterior


def load_models(rs, locations, model, path=None):
    multi_posterior = ef.MultiPosterior()

    for location in locations:
        # Subset to data of interest
        raw_seq = rs[rs.location == location].copy()
        data = ef.VariantFrequencies(raw_seq=raw_seq)

        # Load samples
        posterior = ef.PosteriorHandler(data=data, name=location)
        posterior.load_posterior(f"{path}/models/{location}.json")

        # Add posterior to group
        multi_posterior.add_posterior(posterior=posterior)

    return multi_posterior


def make_path_if_absent(path):
    dirname = os.getcwd()
    file_path = os.path.join(dirname, path)
    if not os.path.exists(file_path):
        os.makedirs(file_path)
        print(f"{path} created.")
    return None


def make_model_directories(path):
    make_path_if_absent(path)
    make_path_if_absent(path + "/models")


def make_raw_freq_tidy(data, location, window=7):
    # Unpack HierFrequencies
    variants = data.var_names
    date_map = data.date_to_index

    # Calculate the moving sum for each of the clades over a `window`-day window
    kernel = np.ones(window)
    numerator = np.apply_along_axis(lambda x: np.convolve(x, kernel, mode='same'), axis=0, arr=data.seq_counts)

    # Moving sum of the total count across all clades (denominator)
    total_counts = data.seq_counts.sum(axis=1)
    denominator = np.convolve(total_counts, kernel, mode='same')

    # Smoothed daily frequency over the window
    weekly_raw_freq = numerator / denominator[:, None]

    # Create metadata
    metadata = {
        "dates": data.dates,
        "variants": data.var_names,
        "sites": ["weekly_raw_freq"],
        "location": [location]
    }

    # Tidy entries (for wide lineage fits, omit exact-zero rounded entries to
    # keep mlr_results.json compact — ~20 MB instead of ~220 MB — and use
    # 4 decimals so low-frequency lineages during peak sequencing stay nonzero).
    sparse_wide = len(variants) > 100
    decimals = 4 if sparse_wide else 3
    entries = []
    for v, variant in enumerate(variants):
        for day, d in date_map.items():
            raw = weekly_raw_freq[d, v]
            if np.isnan(raw):
                if sparse_wide:
                    continue
                val = None
            else:
                val = float(np.around(raw, decimals=decimals))
                if sparse_wide and val == 0.0:
                    continue
            entries.append({
                "location": location,
                "site": "weekly_raw_freq",
                "variant": variant,
                "date": day.strftime("%Y-%m-%d"),
                "value": val,
            })

    return {"metadata": metadata, "data": entries}


def make_modeled_freq_tidy(data, samples, location):
    """Export the MLR-modeled frequency as the posterior MEDIAN only.

    The posterior ``freq`` site has shape (n_samples, T, n_variants). Only its
    median is consumed downstream (``ff_io.variant_modeled_frequencies`` reads
    site ``freq`` at ps ``median``); the mean and HDI bounds that
    ``get_sites_variants_tidy`` adds for every (variant, date) are never read.
    For a wide lineage fit (~170 variants x ~365 dates) those unused entries are
    ~8x the data and require 5 reductions over the big posterior array — the bulk
    of the JSON export's memory and file size. We compute one median instead.
    """
    variants = data.var_names
    date_map = data.date_to_index
    median_freq = np.asarray(np.median(samples["freq"], axis=0))  # (T, n_variants)

    metadata = {
        "dates": data.dates,
        "variants": variants,
        "sites": ["freq"],
        "location": [location],
        "ps": ["median"],
    }
    sparse_wide = len(variants) > 100
    decimals = 4 if sparse_wide else 3
    entries = []
    n_variants = median_freq.shape[1]
    for v, variant in enumerate(variants):
        if v >= n_variants:
            continue
        for day, d in date_map.items():
            value = median_freq[d, v]
            if np.isnan(value):
                if sparse_wide:
                    continue
                val = None
            else:
                val = float(np.around(value, decimals=decimals))
                if sparse_wide and val == 0.0:
                    continue
            entries.append({
                "location": location,
                "site": "freq",
                "variant": variant,
                "date": day.strftime("%Y-%m-%d"),
                "ps": "median",
                "value": val,
            })
    return {"metadata": metadata, "data": entries}


def _estimate_omicron_knot_rate(entries, location, r_med, tau_by_variant, tau_pre, tau_ref):
    """Estimate the per-day growth rate ``r_knot`` at the pre-Omicron -> Omicron
    transition midpoint (where Omicron reaches 50% frequency) for a given location.

    Using a continuous piecewise-linear generation-time conversion around
    ``r_knot`` makes every pairwise per-generation fitness difference
    ``f_u - f_v`` 100% invariant to the choice of MLR pivot, even in a single
    multi-year window spanning both pre-Omicron (tau_pre=5.0d) and Omicron
    (tau_ref=3.2d) eras.
    """
    # Collect modeled (or empirical fallback) daily frequencies by date for this location.
    by_date = {}
    for site_pref in ("freq", "weekly_raw_freq"):
        for entry in entries:
            if entry.get("location") != location or entry.get("value") is None:
                continue
            if entry.get("site") != site_pref:
                continue
            if site_pref == "freq" and entry.get("ps") != "median":
                continue
            v = entry["variant"]
            if v == "other" or v not in r_med:
                continue
            by_date.setdefault(entry["date"], {})[v] = float(entry["value"])
        if by_date:
            break

    # Compute (p_omicron, r_bar) per date where frequencies are well-defined.
    transition_points = []
    for freqs in by_date.values():
        tot = sum(freqs.values())
        if tot <= 0.1:
            continue
        p_omi = sum(f for v, f in freqs.items() if tau_by_variant.get(v) == tau_ref) / tot
        r_bar = sum(f * r_med[v] for v, f in freqs.items()) / tot
        transition_points.append((abs(p_omi - 0.5), p_omi, r_bar))

    # Prefer dates near the 50% Omicron crossover.
    near = [pt for pt in transition_points if 0.05 <= pt[1] <= 0.95]
    if near:
        near.sort(key=lambda pt: pt[0])
        # Average the closest few days around 50% Omicron for stability.
        k = min(5, len(near))
        return float(np.mean([pt[2] for pt in near[:k]]))

    # Fallback if no frequency overlap is available: midpoint of pre/post medians.
    pre_rs = [r for v, r in r_med.items() if v != "other" and tau_by_variant.get(v) == tau_pre]
    post_rs = [r for v, r in r_med.items() if v != "other" and tau_by_variant.get(v) == tau_ref]
    if pre_rs and post_rs:
        return 0.5 * (max(pre_rs) + min(post_rs))
    return 0.0


def rescale_ga_per_variant(entries, tau_pre, tau_ref, variant_classification, aliasor, pivot=None):
    """Re-express each variant's growth advantage on its own generation time
    in a pivot-invariant way.

    evofr fits ``ga = exp(r_v * tau_ref)`` where ``r_v`` is the per-day growth
    rate relative to the pivot (``r_pivot = 0``). When a window contains only
    pre-Omicron or only post-Omicron variants, scaling every variant by
    ``tau_v / tau_ref`` is exact. When a window spans BOTH regimes (e.g. a
    single 6-year SARS-CoV-2 window), naive ``tau_v * r_v`` depends on which
    clade was chosen as pivot. Instead we apply a continuous piecewise-linear
    map around the Omicron-transition midpoint rate ``r_knot``:

        f_rel(v) = tau_v * (r_v - r_knot) - tau_piv * (0 - r_knot)
                 = tau_v * r_v + (tau_piv - tau_v) * r_knot

    This preserves ``tau_pre * (r_u - r_v)`` within pre-Omicron,
    ``tau_ref * (r_u - r_v)`` within Omicron, matches the exact integral
    ``0.5 * (tau_pre + tau_ref) * (r_omi - r_pre)`` across the Delta->Omicron
    sweep, keeps ``f_rel(pivot) = 0`` (``ga = 1``), and is completely invariant
    to pivot choice.
    """
    import math

    # Discover all variants and per-variant tau.
    all_variants = {entry["variant"] for entry in entries if "variant" in entry}
    tau_by_variant = {
        v: generation_time_for(v, variant_classification, tau_pre, tau_ref, aliasor)
        for v in all_variants
    }
    if pivot is not None and pivot not in tau_by_variant:
        tau_by_variant[pivot] = generation_time_for(
            pivot, variant_classification, tau_pre, tau_ref, aliasor
        )

    # Group median r_v per location to detect mixed-regime windows and r_knot.
    locations = sorted({entry["location"] for entry in entries if entry.get("site") == "ga"})
    knot_by_loc = {}
    tau_piv_by_loc = {}
    for loc in locations:
        r_med = {}
        for entry in entries:
            if (
                entry.get("location") == loc
                and entry.get("site") == "ga"
                and entry.get("ps") == "median"
                and entry.get("value") is not None
            ):
                r_med[entry["variant"]] = math.log(entry["value"]) / tau_ref
        # Identify pivot (variant with no ga entry) for this location.
        loc_pivot = pivot
        if loc_pivot is None:
            loc_vars = {
                entry["variant"]
                for entry in entries
                if entry.get("location") == loc and "variant" in entry
            }
            missing = [v for v in loc_vars if v not in r_med]
            loc_pivot = missing[0] if len(missing) == 1 else None
        if loc_pivot is not None:
            r_med[loc_pivot] = 0.0
            tau_piv = tau_by_variant.get(loc_pivot, tau_ref)
        else:
            tau_piv = tau_ref
        tau_piv_by_loc[loc] = tau_piv

        non_other = [v for v in r_med if v != "other"]
        has_pre = any(tau_by_variant.get(v) == tau_pre for v in non_other)
        has_post = any(tau_by_variant.get(v) == tau_ref for v in non_other)
        if has_pre and has_post:
            # For the pooled "hierarchical" location (which has no freq entries),
            # reuse the primary non-hierarchical location's frequency-based knot.
            freq_loc = loc
            if loc == "hierarchical":
                non_hier = [l for l in locations if l != "hierarchical"]
                if non_hier:
                    freq_loc = non_hier[0]
            knot_by_loc[loc] = _estimate_omicron_knot_rate(
                entries, freq_loc, r_med, tau_by_variant, tau_pre, tau_ref
            )
        else:
            knot_by_loc[loc] = 0.0

    for entry in entries:
        if entry.get("site") != "ga" or entry.get("value") is None:
            continue
        loc = entry["location"]
        variant = entry["variant"]
        tau_piv = tau_piv_by_loc.get(loc, tau_ref)
        tau_v = tau_piv if variant == "other" else tau_by_variant.get(variant, tau_ref)
        r_knot = knot_by_loc.get(loc, 0.0)
        if tau_v == tau_ref and (tau_piv == tau_v or r_knot == 0.0):
            continue
        r_val = math.log(entry["value"]) / tau_ref
        f_rel = tau_v * r_val + (tau_piv - tau_v) * r_knot
        entry["value"] = float(np.around(math.exp(f_rel), decimals=4))


def make_time_varying_r_tidy(data, samples, location):
    """Export the time-varying daily growth rate ``r(t, v)`` as posterior median.

    Only pairwise differences ``r_u(t) - r_v(t)`` (and relative rates
    ``r_v(t) - sum_w x_w(t) r_w(t)``) are gauge-invariant; exporting the full
    ``(T, V)`` posterior median lets downstream fitness-flux scripts compute
    exact empirical-frequency-weighted relative fitness ``s_v(t)`` and
    Mustonen-Lässig cumulative fitness flux ``Phi(t)`` on any frequency series.
    """
    variants = data.var_names
    date_map = data.date_to_index
    median_r = np.asarray(np.median(samples["r"], axis=0))  # (T, n_variants)

    metadata = {
        "dates": data.dates,
        "variants": variants,
        "sites": ["r"],
        "location": [location],
        "ps": ["median"],
    }
    entries = []
    n_variants = median_r.shape[1]
    for v, variant in enumerate(variants):
        if v >= n_variants:
            continue
        for day, d in date_map.items():
            value = median_r[d, v]
            val = None if np.isnan(value) else float(np.around(value, decimals=5))
            entries.append({
                "location": location,
                "site": "r",
                "variant": variant,
                "date": day.strftime("%Y-%m-%d"),
                "ps": "median",
                "value": val,
            })
    return {"metadata": metadata, "data": entries}


def export_results(multi_posterior, ps, path, data_name, hier, raw_freq_window=7,
                   tau_pre=None, tau_ref=None, variant_classification=None, aliasor=None,
                   pivot=None, time_varying_meta=None):
    # `freq` and `ga` samples are split per group for hierarchical export; `ga`
    # keeps full HDI, `freq` is exported median-only (see make_modeled_freq_tidy).
    EXPORT_SITES = ["freq", "ga"]

    # Make directories
    make_model_directories(path)

    # Split hierarchical results into group posteriors
    if hier:
        def get_group_samples(samples, sites, group):
            samples_group = dict()
            for site in sites:
                samples_group[site] = samples[site][..., group]
            return samples_group

        mp = multi_posterior
        hier_posterior = mp.locator["hierarchical"]
        hier_samples = hier_posterior.samples
        hier_data = hier_posterior.data
        multi_posterior = ef.MultiPosterior()
        for n, name in enumerate(hier_data.names):
            hier_data.groups[n].dates = hier_data.dates
            multi_posterior.add_posterior(
                 ef.PosteriorHandler(
                    samples=get_group_samples(hier_samples, EXPORT_SITES, n),
                    data=hier_data.groups[n],
                    name=name)
            )
        # Add final posterior for hierarchical growth advantages
        multi_posterior.add_posterior(
            ef.PosteriorHandler(
                samples={"ga": hier_samples["ga_loc"]},
                data=hier_data,
                name="hierarchical")
        )

    # Combine jsons from multiple model runs
    results = []
    for location, posterior in multi_posterior.locator.items():
        if location == "hierarchical":
            results.append(
                ef.posterior.get_sites_variants_tidy(
                    posterior.samples,
                    posterior.data,
                    ["ga"],
                    [False],
                    [False],
                    ps,
                    location
                )
            )
        else:
            if time_varying_meta is not None:
                # Time-varying MLR: export posterior median daily growth rates r(t, v)
                # and modeled frequencies freq(t, v).
                results.append(
                    make_time_varying_r_tidy(posterior.data, posterior.samples, location)
                )
            else:
                # Constant MLR: growth advantages (small, per-variant) keep full HDI ...
                results.append(
                    ef.posterior.get_sites_variants_tidy(
                        posterior.samples,
                        posterior.data,
                        ["ga"],
                        [False],
                        [False],
                        ps,
                        location,
                    )
                )
            # ... modeled frequency is exported as the posterior median only
            results.append(
                make_modeled_freq_tidy(posterior.data, posterior.samples, location)
            )

    # Add raw frequencies
    for location, posterior in multi_posterior.locator.items():
        if location != "hierarchical":
            results.append(
                make_raw_freq_tidy(posterior.data, location, window=raw_freq_window)
            )

    results = ef.posterior.combine_sites_tidy(results)
    if tau_pre is not None and time_varying_meta is None:
        rescale_ga_per_variant(
            results["data"], tau_pre, tau_ref, variant_classification, aliasor, pivot=pivot
        )
    if time_varying_meta is not None:
        results["metadata"]["time_varying"] = time_varying_meta
    results["metadata"]["updated"] = pd.to_datetime(date.today())
    ef.save_json(results, path=f"{path}/{data_name}_results.json")


if __name__ == "__main__":

    parser = argparse.ArgumentParser(
        description="Estimating variant growth rates."
    )
    parser.add_argument("--config", help="path to config file")
    parser.add_argument(
        "--seq-path",
        help="File path to sequence data. Overrides data.seq_path in config.",
    )
    parser.add_argument(
        "--export-path",
        help="Path to export directory. Overrides settings.export_path in config.",
    )
    parser.add_argument(
        "--data-name",
        help="Name of the data set to include in the results filename as <data_name>_results.json. "
        + "Overrides data.name in config.",
    )
    parser.add_argument(
        "--pivot",
        help="Variant to use as pivot. Overrides model.pivot in config.",
    )
    parser.add_argument(
        "--generation-time",
        type=float,
        help="Generation time to use. Overrides model.generation_time in config.",
    )
    parser.add_argument(
        "--generation-time-pre-omicron",
        type=float,
        default=None,
        help="If set, pre-Omicron SARS-CoV-2 variants use this generation time (e.g. 5.0) "
        + "while Omicron variants keep --generation-time. Requires --variant-classification. "
        + "Omit for a single generation time (e.g. H3N2).",
    )
    parser.add_argument(
        "--variant-classification",
        choices=["clades", "lineages"],
        default=None,
        help="How to read variant names for the pre/post-Omicron split.",
    )
    parser.add_argument(
        "--aliasing",
        type=str,
        default=None,
        help="Optional local Pango alias_key.json for lineage classification; "
        + "if omitted it is downloaded from GitHub (needs internet).",
    )
    parser.add_argument(
        "--hier",  action='store_true', default=False,
        help="Whether to run the model as hierarchical. Overrides model.hierarchical in config. "
        + "Default is false if unspecified."
    )
    parser.add_argument(
        "--raw-freq-window",
        type=int,
        default=7,
        help="Moving-average window in days for the empirical weekly_raw_freq. Default 7.",
    )
    parser.add_argument(
        "--time-varying",
        action="store_true",
        default=False,
        help="Fit anchored TimeVaryingMLR allowing smooth time-varying clade growth rates.",
    )
    parser.add_argument(
        "--knot-step",
        type=int,
        default=90,
        help="Spacing in days between active-span temporal knots (default 90).",
    )
    parser.add_argument(
        "--length-scale",
        type=float,
        default=180.0,
        help="GP correlation length scale in days for TimeVaryingMLR (default 180).",
    )
    parser.add_argument(
        "--sigma-delta",
        type=float,
        default=0.003,
        help="Marginal prior SD of daily growth-rate variation in TimeVaryingMLR (default 0.003/day).",
    )
    parser.add_argument(
        "--time-varying-prior",
        choices=["matern32", "rbf", "rw"],
        default="matern32",
        help="Temporal prior kernel for TimeVaryingMLR (default matern32).",
    )
    args = parser.parse_args()

    # Load configuration, data, and create model
    config = MLRConfig(args.config)
    print(f"Config loaded: {config.path}")

    raw_seq, locations = config.load_data(args.seq_path)
    print("Data loaded sucessfuly")

    override_hier = None
    if args.hier:
        override_hier = args.hier

    # Use mlr config generation time unless a dataset-specific generation time is specified
    generation_time = None
    if config.config["model"]["generation_time"]:
        generation_time = config.config["model"]["generation_time"]
    if args.generation_time and args.generation_time != "None":
        generation_time = args.generation_time
    print("generation_time", generation_time)

    mlr_model, hier = config.load_model(
        override_hier=override_hier,
        generation_time=generation_time,
        time_varying=args.time_varying,
        knot_step=args.knot_step,
        length_scale=args.length_scale,
        sigma_delta=args.sigma_delta,
        tv_prior=args.time_varying_prior,
    )
    print("Model created.")

    inference_method = config.load_optim()
    print("Inference method defined.")

    fit, save, load, export_json, export_path = config.load_settings(
        args.export_path
    )
    print("Settings loaded")

    # Find export path
    if export_path:
        make_model_directories(export_path)

    # Find pivot
    # Use mlr config pivot unless a dataset-specific pivot is specified
    pivot = None
    if config.config["model"]["pivot"]:
        pivot = config.config["model"]["pivot"]
    if args.pivot and args.pivot != "None":
        pivot = args.pivot
    print("pivot", pivot)

    # Load Pango aliasor upfront (before MCMC) so any network/file error fails fast.
    aliasor = None
    if args.generation_time_pre_omicron is not None and args.variant_classification == "lineages":
        aliasor = load_aliasor(args.aliasing)

    # Fit or load model results
    if fit:
        print("Fitting model")
        multi_posterior = fit_models(
            raw_seq,
            locations,
            mlr_model,
            inference_method,
            hier,
            export_path,
            save,
            pivot=pivot
        )
    elif load:
        print("Loading results")
        multi_posterior = load_models(
            raw_seq,
            locations,
            mlr_model,
            export_path
        )
    else:
        print("No models fit or results loaded.")
        multi_posterior = ef.MultiPosterior()

    # Export results
    if export_json and (fit or load):
        print(f"Exporting results as .json at {export_path}")
        ps = parse_with_default(
            config.config["settings"], "ps", dflt=[0.5, 0.8, 0.95]
        )
        data_name = args.data_name or config.config["data"]["name"]

        time_varying_meta = (
            {
                "prior": args.time_varying_prior,
                "knot_step_days": args.knot_step,
                "length_scale_days": args.length_scale,
                "sigma_delta_per_day": args.sigma_delta,
            }
            if args.time_varying
            else None
        )
        export_results(
            multi_posterior, ps, export_path, data_name, hier,
            raw_freq_window=args.raw_freq_window,
            tau_pre=args.generation_time_pre_omicron,
            tau_ref=generation_time,
            variant_classification=args.variant_classification,
            aliasor=aliasor,
            pivot=pivot,
            time_varying_meta=time_varying_meta,
        )
