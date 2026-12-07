#!/usr/bin/env python3
"""
Override clade assignments in summarized sequence counts using Pango lineages
from the local metadata TSV.

Intended as a temporary, idempotent bridge when newly designated Nextstrain
clades (e.g. 26G = SW.2.1, 26H = ST.1) have not yet propagated through
Nextclade and upstream GenBank metadata. Sequences matching a configured Pango
root or any of its dot-delimited sublineages are moved from their current clade
to the target clade in ``seq_counts.tsv``. Once upstream metadata already
assigns those sequences to the target clade, this step becomes a no-op.
"""
import argparse
from datetime import datetime
import json
import re
import sys

import pandas as pd


def format_date(date_string, expected_format):
    """Format *date_string* to ISO 8601 date (YYYY-MM-DD), or None if invalid.

    Matches scripts/summarize-clade-sequence-counts so row inclusion is
    identical between summarization and override reassignment.
    """
    try:
        return datetime.strptime(date_string, expected_format).strftime("%Y-%m-%d")
    except (TypeError, ValueError):
        return None


def build_override_matcher(overrides):
    """Compile a fast prefilter regex and longest-prefix target lookup."""
    prefix_to_clade = {}
    for target_clade, prefixes in overrides.items():
        for prefix in prefixes:
            if prefix in prefix_to_clade and prefix_to_clade[prefix] != target_clade:
                raise ValueError(
                    f"Pango prefix {prefix!r} mapped to multiple clades: "
                    f"{prefix_to_clade[prefix]!r} and {target_clade!r}"
                )
            prefix_to_clade[prefix] = str(target_clade)

    # Sort longest prefix first so more specific sublineage overrides win.
    ordered_pairs = sorted(
        prefix_to_clade.items(),
        key=lambda item: len(item[0]),
        reverse=True,
    )
    if not ordered_pairs:
        return None, ordered_pairs

    pattern = re.compile(
        r"^(?:" + "|".join(re.escape(prefix) for prefix, _ in ordered_pairs) + r")(?:\.|$)"
    )
    return pattern, ordered_pairs


def resolve_target_clade(pango, ordered_pairs):
    for prefix, target_clade in ordered_pairs:
        if pango == prefix or pango.startswith(prefix + "."):
            return target_clade
    return None


def main():
    parser = argparse.ArgumentParser(
        __doc__,
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument(
        "--seq-counts",
        required=True,
        help="Input sequence counts TSV (location, clade, date, sequences).",
    )
    parser.add_argument(
        "--metadata",
        required=True,
        help="Path to local metadata TSV (may be compressed, e.g. .tsv.zst).",
    )
    parser.add_argument(
        "--overrides",
        required=True,
        help='JSON mapping target clade to Pango lineage prefixes, e.g. \'{"26G": ["SW.2.1"]}\'.',
    )
    parser.add_argument(
        "--pango-column",
        default="Nextclade_pango",
        help="Column in metadata TSV with Pango lineage assignments.",
    )
    parser.add_argument(
        "--id-column",
        default="strain",
        help="Column in metadata TSV with sequence IDs.",
    )
    parser.add_argument(
        "--date-column",
        default="date",
        help="Column in metadata TSV with ISO 8601 collection dates.",
    )
    parser.add_argument(
        "--location-column",
        default="country",
        help="Column in metadata TSV with location values.",
    )
    parser.add_argument(
        "--clade-column",
        required=True,
        help="Column in metadata TSV with current clade assignments.",
    )
    parser.add_argument(
        "--filter-columns",
        nargs="+",
        help="Columns referenced by --filter-query (must be set with --filter-query).",
    )
    parser.add_argument(
        "--filter-query",
        help="Pandas DataFrame query matching summarize-clade-sequence-counts.",
    )
    parser.add_argument(
        "--metadata-chunk-size",
        type=int,
        default=100000,
        help="Number of metadata rows to stream per chunk.",
    )
    parser.add_argument(
        "--output",
        required=True,
        help="Path to output overridden sequence counts TSV.",
    )
    args = parser.parse_args()

    if args.filter_query and not args.filter_columns:
        print(
            "ERROR: Filter columns must be provided if using a filter query.",
            file=sys.stderr,
        )
        sys.exit(1)

    overrides = json.loads(args.overrides)
    seq_counts = pd.read_csv(
        args.seq_counts,
        sep="\t",
        dtype={"location": str, "clade": str, "date": str, "sequences": int},
    )
    total_before = int(seq_counts["sequences"].sum())

    pattern, ordered_pairs = build_override_matcher(overrides)
    if pattern is None:
        seq_counts.to_csv(args.output, sep="\t", index=False)
        print(
            f"No clade overrides configured; wrote {len(seq_counts)} unchanged rows "
            f"({total_before:,} sequences) to {args.output}"
        )
        return

    metadata_usecols = {
        args.id_column,
        args.date_column,
        args.location_column,
        args.clade_column,
        args.pango_column,
    }
    if args.filter_columns:
        metadata_usecols.update(args.filter_columns)

    metadata_reader = pd.read_csv(
        args.metadata,
        sep="\t",
        usecols=metadata_usecols,
        dtype="object",
        chunksize=args.metadata_chunk_size,
    )

    matched_chunks = []
    already_labeled = 0
    for chunk in metadata_reader:
        # Fast prefilter on Pango lineage before running query/date parsing.
        pango_series = chunk[args.pango_column].fillna("")
        mask = pango_series.str.match(pattern)
        if not mask.any():
            continue

        sub = chunk.loc[mask].copy()
        if args.filter_query:
            try:
                sub.query(args.filter_query, inplace=True)
            except Exception as exc:
                print(
                    "ERROR: Failed applying --filter-query to metadata chunk. "
                    f"Ensure all referenced columns are in --filter-columns. ({exc})",
                    file=sys.stderr,
                )
                sys.exit(1)
        if sub.empty:
            continue

        extracted = pd.DataFrame(
            {
                "id": sub[args.id_column],
                "date": sub[args.date_column].apply(lambda x: format_date(x, "%Y-%m-%d")),
                "location": sub[args.location_column],
                "orig_clade": sub[args.clade_column],
                "pango": sub[args.pango_column],
            }
        )
        extracted.dropna(subset=["id", "date", "location", "orig_clade"], inplace=True)
        if extracted.empty:
            continue

        extracted["target_clade"] = extracted["pango"].apply(
            lambda p: resolve_target_clade(p, ordered_pairs)
        )
        same_mask = extracted["orig_clade"] == extracted["target_clade"]
        already_labeled += int(same_mask.sum())
        extracted = extracted.loc[~same_mask]
        if not extracted.empty:
            matched_chunks.append(
                extracted[["location", "orig_clade", "target_clade", "date", "pango"]]
            )

    if not matched_chunks:
        seq_counts.to_csv(args.output, sep="\t", index=False)
        print(
            f"Clade overrides matched 0 sequences needing reassignment "
            f"({already_labeled:,} already labeled with target clade); "
            f"wrote {len(seq_counts)} unchanged rows ({total_before:,} sequences) to {args.output}"
        )
        return

    matched = pd.concat(matched_chunks, ignore_index=True)
    moves = (
        matched.groupby(["location", "orig_clade", "target_clade", "date"], as_index=False)
        .size()
        .rename(columns={"size": "n"})
    )

    print("Reassigning sequence counts via clade_pango_overrides:")
    for (orig_clade, target_clade), grp in matched.groupby(["orig_clade", "target_clade"]):
        pangos = sorted(grp["pango"].unique())
        pango_preview = ", ".join(pangos[:5]) + (f" (+{len(pangos) - 5} more)" if len(pangos) > 5 else "")
        print(
            f"  {orig_clade} -> {target_clade}: {len(grp):,} sequences "
            f"({grp['date'].min()} to {grp['date'].max()}; pangos: {pango_preview})"
        )
    if already_labeled:
        print(f"  ({already_labeled:,} matching sequences already had target clade; unchanged)")

    subtractions = moves[["location", "orig_clade", "date", "n"]].rename(
        columns={"orig_clade": "clade", "n": "sequences"}
    )
    subtractions["sequences"] = -subtractions["sequences"]

    additions = moves[["location", "target_clade", "date", "n"]].rename(
        columns={"target_clade": "clade", "n": "sequences"}
    )

    updated = (
        pd.concat([seq_counts, subtractions, additions], ignore_index=True)
        .groupby(["location", "clade", "date"], as_index=False)["sequences"]
        .sum()
    )

    negatives = updated[updated["sequences"] < 0]
    if not negatives.empty:
        raise ValueError(
            f"Override subtraction produced {len(negatives)} negative count rows "
            f"(first: {negatives.iloc[0].to_dict()}). Check that seq_counts.tsv was "
            f"generated from the same metadata and filter query."
        )

    updated = (
        updated[updated["sequences"] > 0]
        .sort_values(["location", "clade", "date"])
        .reset_index(drop=True)
    )
    updated["sequences"] = updated["sequences"].astype(int)

    total_after = int(updated["sequences"].sum())
    if total_after != total_before:
        raise ValueError(
            f"Sequence count conservation check failed: before={total_before:,}, after={total_after:,}"
        )

    updated.to_csv(args.output, sep="\t", index=False)
    print(
        f"Wrote {len(updated):,} rows ({total_after:,} total sequences, conserved) "
        f"to {args.output}"
    )


if __name__ == "__main__":
    main()
