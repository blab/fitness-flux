#!/usr/bin/env python3
"""Export per-season empirical and MLR-modeled variant frequencies.

Drives the per-season small-multiple frequency panels (the notebook's
{dataset}_time_vs_frequency figure), which overlay empirical weekly frequencies
against the MLR-modeled frequencies for each variant in each season. This is the
raw per-season data, distinct from the cross-season gathered frequencies in
gather_frequencies.py.

Output {dataset}_seasonal_frequencies.tsv: timepoint, date, variant, empirical,
modeled (one row per variant-date where either series is present; the aggregated
"other" category is always retained, individual clades only above --min-peak).
"""

import argparse
import csv

import ff_io


def parse_args():
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawTextHelpFormatter
    )
    parser.add_argument("--dataset", required=True)
    parser.add_argument("--mlr-dir", default="mlr-estimates")
    parser.add_argument(
        "--min-peak",
        type=float,
        default=0.05,
        help="keep a variant in a season only if its peak frequency reaches this",
    )
    parser.add_argument("--output", required=True)
    return parser.parse_args()


def main():
    args = parse_args()
    rows = []
    timepoints = ff_io.seasonal_timepoints(args.mlr_dir, args.dataset)
    if timepoints == [""]:
        # Single-window global MLR fit: emit one continuous timepoint spanning
        # the full study period (the viz renders it as one wide plot at full
        # page width and folds to stacked rows on narrow/mobile screens).
        mlr = ff_io.load_mlr(args.mlr_dir, args.dataset, "")
        empirical = ff_io.variant_weekly_frequencies(mlr)
        modeled = ff_io.variant_modeled_frequencies(mlr)
        all_variants = sorted(set(empirical) | set(modeled))
        all_dates = sorted({
            d
            for series in list(empirical.values()) + list(modeled.values())
            for d in series
        })
        span_label = f"{all_dates[0][:4]}-{all_dates[-1][:4]}" if all_dates else "all"
        for variant in all_variants:
            emp, mod = empirical.get(variant, {}), modeled.get(variant, {})
            peak = max(list(emp.values()) + list(mod.values()), default=0.0)
            if variant != "other" and peak < args.min_peak:
                continue
            for d in all_dates:
                ev, mv = emp.get(d), mod.get(d)
                # Omit dates where both empirical and modeled frequencies are
                # absent or zero so the continuous JSON stays compact and free
                # of stacked zero-baseline dots.
                if (ev is None or ev == 0) and (mv is None or mv == 0):
                    continue
                rows.append((span_label, d, variant, ev, mv))
    else:
        for timepoint in timepoints:
            mlr = ff_io.load_mlr(args.mlr_dir, args.dataset, timepoint)
            empirical = ff_io.variant_weekly_frequencies(mlr)
            modeled = ff_io.variant_modeled_frequencies(mlr)
            for variant in sorted(set(empirical) | set(modeled)):
                emp, mod = empirical.get(variant, {}), modeled.get(variant, {})
                peak = max([v for v in list(emp.values()) + list(mod.values())], default=0.0)
                # Always retain the aggregated "other" category; apply the peak
                # threshold only to the individually-tracked clades.
                if variant != "other" and peak < args.min_peak:
                    continue
                for date in sorted(set(emp) | set(mod)):
                    rows.append((timepoint, date, variant, emp.get(date), mod.get(date)))

    with open(args.output, "w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["timepoint", "date", "variant", "empirical", "modeled"])
        for timepoint, date, variant, emp, mod in rows:
            writer.writerow([
                timepoint,
                date,
                variant,
                "" if emp is None else f"{emp:.4f}",
                "" if mod is None else f"{mod:.4f}",
            ])
    ff_io.log(f"Wrote {len(rows)} seasonal-frequency rows to {args.output}")


if __name__ == "__main__":
    main()
