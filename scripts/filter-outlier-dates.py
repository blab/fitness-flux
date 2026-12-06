#!/usr/bin/env python3
"""Filter clade sequence-count records outside each clade's active circulation
window (e.g. metadata year-off-by-one typos, lab reference contamination, or
late persistent-infection relics).

In multi-year single-window MLR fits, even a handful of misdated sequences years
from a clade's real epidemic wave — or low-level lab reference contamination
(e.g. 0.2% Wuhan-Hu-1 `19A/B` sequences in 2021 when sequencing volume was 50x
higher than early 2020) — can sit at extreme negative logit and distort the
multinomial likelihood.

For each (location, clade), this script computes a centered rolling window sum
of clade counts S(t) and total counts N(t) within [--min-date, --max-date],
giving rolling frequency f(t) = S(t) / N(t). Days with S(t) >= --min-window-count
and f(t) >= min(--min-freq, --peak-freq-fraction * peak_f) define the clade's
supported active circulation span [t_first, t_last], and records outside
[t_first - pad_days, t_last + pad_days] are dropped. Catch-all labels
(`other`, `recombinant`, `unassigned`) are left untouched for prepare-data.py.
"""

import argparse
from datetime import timedelta
import sys

import numpy as np
import pandas as pd


SKIP_CLADES = {"other", "recombinant", "unassigned"}

SEQ_COUNTS_DTYPES = {
    "location": "string",
    "clade": "string",
    "variant": "string",
    "sequences": "int64",
}


def parse_args():
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawTextHelpFormatter
    )
    parser.add_argument(
        "--seq-counts",
        required=True,
        help="Input TSV with columns location, clade, date, sequences.",
    )
    parser.add_argument(
        "--min-date",
        default=None,
        help="Optional inclusive lower date bound (YYYY-MM-DD) for active-span detection.",
    )
    parser.add_argument(
        "--max-date",
        default=None,
        help="Optional inclusive upper date bound (YYYY-MM-DD) for active-span detection.",
    )
    parser.add_argument(
        "--window-days",
        "--outlier-window-days",
        dest="window_days",
        type=int,
        default=14,
        help="Centered rolling window width in days for active-span detection (default: 14).",
    )
    parser.add_argument(
        "--min-window-count",
        "--outlier-min-window-count",
        dest="min_window_count",
        type=int,
        default=10,
        help="Minimum rolling-window clade sequences to mark a day as supported (default: 10).",
    )
    parser.add_argument(
        "--min-freq",
        "--outlier-min-freq",
        dest="min_freq",
        type=float,
        default=0.01,
        help="Rolling frequency floor for active circulation (default: 0.01 = 1%%).",
    )
    parser.add_argument(
        "--peak-freq-fraction",
        "--outlier-peak-freq-fraction",
        dest="peak_freq_fraction",
        type=float,
        default=0.2,
        help="Fallback relative floor (fraction of clade peak rolling frequency) for minor clades (default: 0.2).",
    )
    parser.add_argument(
        "--pad-days",
        "--outlier-pad-days",
        dest="pad_days",
        type=int,
        default=None,
        help="Buffer in days added on each side of the active span. If omitted, filtering is skipped (pass-through).",
    )
    parser.add_argument(
        "--min-clade-count",
        type=int,
        default=50,
        help="Minimum total clade sequences in window required before applying filtering (default: 50).",
    )
    parser.add_argument(
        "--output-seq-counts",
        required=True,
        help="Output TSV path for date-filtered sequence counts.",
    )
    return parser.parse_args()


def filter_outlier_dates(
    df: pd.DataFrame,
    min_date=None,
    max_date=None,
    window_days: int = 14,
    min_window_count: int = 10,
    min_freq: float = 0.01,
    peak_freq_fraction: float = 0.2,
    pad_days: int = 60,
    min_clade_count: int = 50,
):
    if df.empty:
        return df.copy(), []

    vcol = "variant" if "variant" in df.columns else "clade"
    out_cols = ["location", vcol, "date", "sequences"]

    work = df.copy()
    work["date_dt"] = pd.to_datetime(work["date"])

    in_window = pd.Series(True, index=work.index)
    if min_date is not None:
        in_window &= work["date_dt"] >= pd.Timestamp(min_date)
    if max_date is not None:
        in_window &= work["date_dt"] <= pd.Timestamp(max_date)

    keep_mask = pd.Series(True, index=work.index)
    pad = timedelta(days=pad_days)
    summary = []

    win_df = work.loc[in_window]
    if win_df.empty:
        return work[out_cols].copy(), summary

    for loc, loc_grp in win_df.groupby("location", observed=True):
        d_lo = pd.Timestamp(min_date) if min_date is not None else loc_grp["date_dt"].min()
        d_hi = pd.Timestamp(max_date) if max_date is not None else loc_grp["date_dt"].max()
        all_days = pd.date_range(d_lo, d_hi, freq="D")

        # Pivot daily counts for this location onto a dense calendar grid.
        piv = (
            loc_grp.pivot_table(
                index="date_dt", columns=vcol, values="sequences", aggfunc="sum"
            )
            .reindex(all_days)
            .fillna(0.0)
        )
        roll_c = piv.rolling(window_days, center=True, min_periods=1).sum()
        roll_n = piv.sum(axis=1).rolling(window_days, center=True, min_periods=1).sum()
        roll_f = roll_c.div(roll_n.replace(0.0, np.nan), axis=0).fillna(0.0)

        for clade in piv.columns:
            if pd.isna(clade) or str(clade) in SKIP_CLADES:
                continue
            total = int(piv[clade].sum())
            if total < min_clade_count:
                continue

            valid_c = roll_c[clade] >= min_window_count
            if not valid_c.any():
                continue
            peak_f = float(roll_f.loc[valid_c, clade].max())
            freq_thr = min(min_freq, peak_freq_fraction * peak_f)
            supported = valid_c & (roll_f[clade] >= freq_thr)
            if not supported.any():
                continue

            sup_days = all_days[supported.to_numpy()]
            active_lo = sup_days[0]
            active_hi = sup_days[-1]
            lo_bound = active_lo - pad
            hi_bound = active_hi + pad

            clade_rows = loc_grp.index[loc_grp[vcol] == clade]
            clade_dates = work.loc[clade_rows, "date_dt"]
            outlier_idx = clade_rows[(clade_dates < lo_bound) | (clade_dates > hi_bound)]
            if len(outlier_idx) > 0:
                dropped = int(work.loc[outlier_idx, "sequences"].sum())
                keep_mask.loc[outlier_idx] = False
                summary.append(
                    (
                        str(loc),
                        str(clade),
                        total,
                        dropped,
                        peak_f,
                        active_lo.strftime("%Y-%m-%d"),
                        active_hi.strftime("%Y-%m-%d"),
                        lo_bound.strftime("%Y-%m-%d"),
                        hi_bound.strftime("%Y-%m-%d"),
                    )
                )

    filtered = work.loc[keep_mask, out_cols].copy()
    filtered.sort_values(["location", vcol, "date"], inplace=True)
    return filtered, summary


def main():
    args = parse_args()
    df = pd.read_csv(args.seq_counts, sep="\t", dtype=SEQ_COUNTS_DTYPES)
    in_window_mask = pd.Series(True, index=df.index)
    if args.min_date:
        in_window_mask &= df["date"] >= args.min_date
    if args.max_date:
        in_window_mask &= df["date"] <= args.max_date
    window_total = int(df.loc[in_window_mask, "sequences"].sum())

    if args.pad_days is None:
        print(
            f"Outlier-date QC disabled (--pad-days omitted); "
            f"passing through all {window_total:,} in-window sequences unchanged."
        )
        df.to_csv(args.output_seq_counts, sep="\t", index=False)
        return

    filtered, summary = filter_outlier_dates(
        df,
        min_date=args.min_date,
        max_date=args.max_date,
        window_days=args.window_days,
        min_window_count=args.min_window_count,
        min_freq=args.min_freq,
        peak_freq_fraction=args.peak_freq_fraction,
        pad_days=args.pad_days,
        min_clade_count=args.min_clade_count,
    )

    total_dropped = sum(row[3] for row in summary)
    pct = (100.0 * total_dropped / window_total) if window_total > 0 else 0.0
    print(
        f"Active-circulation date QC (rolling {args.window_days}d, count>={args.min_window_count}, "
        f"freq>=min({args.min_freq:.3g}, {args.peak_freq_fraction:.2g}*peak), ±{args.pad_days}d; "
        f"window {args.min_date}..{args.max_date}): "
        f"removed {total_dropped:,} / {window_total:,} sequences ({pct:.3f}%) "
        f"across {len(summary)} clades."
    )
    for loc, clade, total, dropped, peak_f, a_lo, a_hi, lo_b, hi_b in sorted(
        summary, key=lambda r: -r[3]
    ):
        print(
            f"  {loc}\t{clade:12s}\tdropped {dropped:5d} / {total:7d} "
            f"({100.0 * dropped / total:5.2f}%)\tpeak={100.0 * peak_f:5.1f}%\t"
            f"active [{a_lo}..{a_hi}]\tkept [{lo_b}..{hi_b}]"
        )

    filtered.to_csv(args.output_seq_counts, sep="\t", index=False)


if __name__ == "__main__":
    main()
