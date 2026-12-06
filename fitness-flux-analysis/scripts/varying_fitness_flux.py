#!/usr/bin/env python3
"""Compute time-varying fitness flux, per-date clade fitnesses, and modeled
frequencies from an anchored `TimeVaryingMLR` fit (`mlr_varying_results.json`).

Given daily growth rates ``r_v(t)`` (posterior median) and the same gathered
empirical frequencies ``x_v(t)`` used by the constant-fitness analysis:

  * Population-mean daily growth rate:
        r_bar(t) = sum_v x_v(t) * r_v(t)
  * Gauge-invariant instantaneous relative per-generation log fitness:
        s_v(t) = tau_bar(t) * (r_v(t) - r_bar(t))
    where ``tau_bar(t) = sum_v x_v(t) * tau_v`` is the frequency-weighted mean
    generation time.
  * Instantaneous fitness variance:
        variance(t) = sum_v x_v(t) * s_v(t)^2
  * Cumulative fitness flux (Mustonen & Lässig 2010), integrated via the
    second-order trapezoidal rule (telescopes identically to ``f_bar(t) - f_bar(t0)``
    in the constant-fitness limit and is strictly invariant to any shared
    time-varying offset ``c(t)`` added to ``r_v(t)``):
        Phi(t_j) = Phi(t_{j-1}) + sum_v (x_v(t_j) - x_v(t_{j-1})) * 0.5 * (s_v(t_j) + s_v(t_{j-1}))
    anchored at ``Phi(t_0) = sum_v x_v(t_0) * logfit_const_v`` so both models
    share the exact same founding-clade zero baseline.
  * Per-date clade position in cumulative-fitness-flux coordinates:
        y_v(t) = Phi(t) + s_v(t)
    whose frequency-weighted mean equals ``Phi(t)`` on every day and reduces
    identically to flat horizontal lines ``logfit_v`` when fitness is constant.
  * Instantaneous per-generation fitness flux (velocity):
        velocity(t_mid) = (tau_bar(t_mid) / 365) * (Phi(t_i) - Phi(t_{i-w})) / (t_i - t_{i-w}).
"""

import argparse
import csv
import json
import math
import os
import sys

import numpy as np

import ff_io

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "..", "scripts"))
from generation_time import generation_time_for, load_aliasor  # noqa: E402

DAYS_PER_YEAR = 365.0


def parse_args():
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawTextHelpFormatter
    )
    parser.add_argument("--dataset", required=True, help="e.g. sarscov2_clades")
    parser.add_argument("--varying-mlr", required=True, help="mlr_varying_results.json")
    parser.add_argument("--frequencies", required=True, help="gathered empirical frequencies.tsv")
    parser.add_argument("--scaffolded", required=True, help="constant scaffolded_fitness.tsv (sets Phi(t0) origin)")
    parser.add_argument("--generation-time", type=float, default=3.2)
    parser.add_argument("--generation-time-pre-omicron", type=float, default=None)
    parser.add_argument("--variant-classification", choices=["clades", "lineages"], default=None)
    parser.add_argument("--aliasing", type=str, default=None)
    parser.add_argument("--velocity-window", type=int, default=None)
    parser.add_argument("--min-peak", type=float, default=0.0)
    parser.add_argument("--timeseries-output", required=True)
    parser.add_argument("--summary-output", required=True)
    parser.add_argument("--variant-fitness-output", required=True)
    parser.add_argument("--seasonal-output", required=True)
    return parser.parse_args()


def read_scaffolded(path):
    with open(path) as handle:
        return {
            row["variant"]: float(row["log_fitness"])
            for row in csv.DictReader(handle, delimiter="\t")
        }


def read_frequencies(path):
    by_date = {}
    with open(path) as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            by_date.setdefault(row["date"], {})[row["variant"]] = float(row["frequency"])
    return sorted(by_date), by_date


def extract_r_series(mlr):
    """Return {date: {variant: r_median}} for the primary location."""
    location = ff_io.primary_location(mlr)
    by_date = {}
    for rec in mlr["data"]:
        if (
            rec.get("site") == "r"
            and rec.get("ps") == "median"
            and rec.get("location") == location
            and rec.get("value") is not None
        ):
            by_date.setdefault(rec["date"], {})[rec["variant"]] = float(rec["value"])
    return by_date


def main():
    args = parse_args()
    window = args.velocity_window
    if window is None:
        window = 14 if args.dataset.startswith("sarscov2") else 60

    with open(args.varying_mlr) as handle:
        mlr = json.load(handle)

    r_by_date = extract_r_series(mlr)
    const_logfit = read_scaffolded(args.scaffolded)
    dates, emp_by_date = read_frequencies(args.frequencies)

    all_variants = set(const_logfit) | {v for f in emp_by_date.values() for v in f}
    aliasor = None
    if args.generation_time_pre_omicron is not None and args.variant_classification == "lineages":
        aliasor = load_aliasor(args.aliasing)

    if args.generation_time_pre_omicron is not None and args.variant_classification is not None:
        tau_v = {
            v: generation_time_for(
                v, args.variant_classification, args.generation_time_pre_omicron,
                args.generation_time, aliasor,
            )
            for v in all_variants
        }
    else:
        tau_v = {v: args.generation_time for v in all_variants}

    # Filter to dates present in both empirical frequencies and varying MLR.
    dates = [d for d in dates if d in r_by_date]
    tau_bar = {}
    r_bar = {}
    for d in dates:
        freqs = emp_by_date[d]
        rd = r_by_date[d]
        tot = sum(freqs.values())
        tau_bar[d] = (
            sum(f * tau_v.get(v, args.generation_time) for v, f in freqs.items()) / tot
            if tot > 0
            else args.generation_time
        )
        tot_r = sum(f for v, f in freqs.items() if v in rd)
        r_bar[d] = (
            sum(f * rd[v] for v, f in freqs.items() if v in rd) / tot_r
            if tot_r > 0
            else 0.0
        )

    # Anchor Phi(t_0) to match constant mode's initial population mean log fitness.
    if dates:
        f0 = emp_by_date[dates[0]]
        phi_0 = sum(f * const_logfit[v] for v, f in f0.items() if v in const_logfit)
    else:
        phi_0 = 0.0

    phi = []
    variance = []
    variant_fitness_rows = []
    for j, d in enumerate(dates):
        freqs = emp_by_date[d]
        rd = r_by_date[d]
        tb = tau_bar[d]
        rb = r_bar[d]

        if j == 0:
            cur_phi = phi_0
        else:
            d_prev = dates[j - 1]
            f_prev = emp_by_date[d_prev]
            rd_prev = r_by_date[d_prev]
            tb_prev = tau_bar[d_prev]
            rb_prev = r_bar[d_prev]
            dphi = 0.0
            for v in set(f_prev) | set(freqs):
                if v not in rd or v not in rd_prev:
                    continue
                dx = freqs.get(v, 0.0) - f_prev.get(v, 0.0)
                s_prev = tb_prev * (rd_prev[v] - rb_prev)
                s_cur = tb * (rd[v] - rb)
                dphi += dx * 0.5 * (s_prev + s_cur)
            cur_phi = phi[-1] + dphi

        phi.append(cur_phi)
        var_d = sum(
            f * (tb * (rd[v] - rb)) ** 2 for v, f in freqs.items() if v in rd
        )
        variance.append(var_d)

        for v, f in sorted(freqs.items()):
            if v not in rd:
                continue
            sv = tb * (rd[v] - rb)
            variant_fitness_rows.append((d, v, cur_phi + sv, sv))

    # Velocity from centered difference of cumulative fitness flux Phi(t).
    decimals = [ff_io.decimal_year(d) for d in dates]
    velocity = []
    for i in range(window, len(dates)):
        years = decimals[i] - decimals[i - window]
        if years <= 0:
            continue
        mid = i - window // 2
        midpoint = dates[mid]
        gen_years = tau_bar[midpoint] / DAYS_PER_YEAR
        vel = gen_years * (phi[i] - phi[i - window]) / years
        velocity.append((midpoint, vel))
    velocity_by_date = dict(velocity)

    with open(args.timeseries_output, "w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["date", "decimal_date", "mean_log_fitness", "variance", "velocity"])
        for d, loc, var in zip(dates, phi, variance):
            vel = velocity_by_date.get(d)
            writer.writerow([
                d,
                f"{ff_io.decimal_year(d):.4f}",
                f"{loc:.6f}",
                f"{var:.8f}",
                "" if vel is None else f"{vel:.8f}",
            ])
    ff_io.log(f"Wrote {len(dates)} varying flux-timeseries rows to {args.timeseries_output}")

    with open(args.variant_fitness_output, "w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["date", "variant", "log_fitness", "rel_fitness"])
        for d, v, lf, rf in variant_fitness_rows:
            writer.writerow([d, v, f"{lf:.5f}", f"{rf:.5f}"])
    ff_io.log(f"Wrote {len(variant_fitness_rows)} varying variant-fitness rows to {args.variant_fitness_output}")

    # Fisher check: regress velocity on variance at midpoint dates.
    var_by_date = dict(zip(dates, variance))
    paired = [(var_by_date[d], v) for d, v in velocity if d in var_by_date]
    mean_tau = sum(tau_bar[d] for d in dates) / len(dates) if dates else args.generation_time
    summary = {
        "dataset": args.dataset,
        "model": "time_varying",
        "time_varying": mlr.get("metadata", {}).get("time_varying", {}),
        "generation_time_days": args.generation_time,
        "mean_generation_time_days": mean_tau,
        "velocity_window_days": window,
        "avg_variance": float(np.mean(variance)) if variance else None,
        "avg_sd": float(np.mean([math.sqrt(v) for v in variance])) if variance else None,
        "avg_velocity": float(np.mean([v for _, v in velocity])) if velocity else None,
    }
    if len(decimals) >= 2 and decimals[-1] > decimals[0]:
        summary["simple_velocity"] = (
            (mean_tau / DAYS_PER_YEAR) * (phi[-1] - phi[0]) / (decimals[-1] - decimals[0])
        )
    if len(paired) >= 2:
        xs = np.array([p[0] for p in paired])
        ys = np.array([p[1] for p in paired])
        slope, intercept = np.polyfit(xs, ys, 1)
        r = float(np.corrcoef(xs, ys)[0, 1])
        summary["variance_vs_velocity"] = {
            "slope": float(slope),
            "intercept": float(intercept),
            "r_squared": r * r,
            "n": len(paired),
        }
    with open(args.summary_output, "w") as handle:
        json.dump(summary, handle, indent=2)
    ff_io.log(f"Wrote varying flux summary to {args.summary_output}")

    # Export varying seasonal/continuous modeled frequencies (matching seasonal_frequencies.py).
    empirical = ff_io.variant_weekly_frequencies(mlr)
    modeled = ff_io.variant_modeled_frequencies(mlr)
    all_vars = sorted(set(empirical) | set(modeled))
    all_dates = sorted({
        d for series in list(empirical.values()) + list(modeled.values()) for d in series
    })
    span_label = f"{all_dates[0][:4]}-{all_dates[-1][:4]}" if all_dates else "all"
    seas_rows = []
    for variant in all_vars:
        emp, mod = empirical.get(variant, {}), modeled.get(variant, {})
        peak = max(list(emp.values()) + list(mod.values()), default=0.0)
        if variant != "other" and peak < args.min_peak:
            continue
        for d in all_dates:
            ev, mv = emp.get(d), mod.get(d)
            if (ev is None or ev == 0) and (mv is None or mv == 0):
                continue
            seas_rows.append((span_label, d, variant, ev, mv))

    with open(args.seasonal_output, "w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["timepoint", "date", "variant", "empirical", "modeled"])
        for tp, d, v, ev, mv in seas_rows:
            writer.writerow([
                tp, d, v,
                "" if ev is None else f"{ev:.4f}",
                "" if mv is None else f"{mv:.4f}",
            ])
    ff_io.log(f"Wrote {len(seas_rows)} varying seasonal-frequency rows to {args.seasonal_output}")


if __name__ == "__main__":
    main()
