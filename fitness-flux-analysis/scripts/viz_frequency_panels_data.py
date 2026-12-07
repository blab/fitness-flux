#!/usr/bin/env python3
"""
Build the frequency-panels component's data.json: per-season empirical (dots)
and modeled (lines) variant frequencies, bundled with the variant color table.
Empty cells become null; dates stay ISO strings.
"""
import argparse

import viz_io


def build_frequency_panels(seasonal_path, varying_seasonal_path=None):
    records = [
        {
            "timepoint": row["timepoint"],
            "date": row["date"],
            "variant": row["variant"],
            "empirical": viz_io.num(row["empirical"]),
            "modeled": viz_io.num(row["modeled"]),
        }
        for row in viz_io.read_tsv(seasonal_path)
    ]
    if varying_seasonal_path:
        varying_by_key = {}
        for row in viz_io.read_tsv(varying_seasonal_path):
            key = (row["timepoint"], row["date"], row["variant"])
            varying_by_key[key] = (
                viz_io.num(row["empirical"]),
                viz_io.num(row["modeled"]),
            )
        # Keep the exact variant set of the constant panel so toggling Constant |
        # Varying compares identical clades and empirical dots without clades
        # appearing/disappearing across the 5% threshold.
        allowed_variants = {rec["variant"] for rec in records}
        seen = set()
        for rec in records:
            key = (rec["timepoint"], rec["date"], rec["variant"])
            seen.add(key)
            entry = varying_by_key.get(key)
            rec["modeled_varying"] = 0.0 if entry is None else entry[1]
        for key, (ev, mv) in varying_by_key.items():
            if key in seen:
                continue
            tp, date, variant = key
            if variant not in allowed_variants:
                continue
            records.append(
                {
                    "timepoint": tp,
                    "date": date,
                    "variant": variant,
                    "empirical": ev,
                    "modeled": 0.0,
                    "modeled_varying": mv,
                }
            )
    return records


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--seasonal", required=True)
    parser.add_argument("--varying-seasonal", default=None)
    parser.add_argument("--colors", required=True)
    parser.add_argument("--output", required=True)
    args = parser.parse_args()

    viz_io.write_json(
        args.output,
        {
            "seasonal": build_frequency_panels(args.seasonal, args.varying_seasonal),
            "colors": viz_io.build_colors(args.colors),
        },
    )


if __name__ == "__main__":
    main()
