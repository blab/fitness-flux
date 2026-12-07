"""Shared helpers for the lineage-deltas analysis scripts.

Supports both the single-window Pango-lineage MLR fit (``mlr-estimates/sarscov2_lineages``)
and legacy multi-window fits (``mlr-estimates/sarscov2_lineages_*``). In single-window
mode every parent->child lineage edge appears once, dated by the daughter lineage's
emergence date (5th percentile of its post-QC collection dates).
"""

import csv
from datetime import date
import json
import math
import sys
from glob import glob
from pathlib import Path

DATASET = "sarscov2_lineages"
MAX_BRANCH_SPAN_YEARS = 2.0


def log(message):
    print(message, file=sys.stderr)


def decimal_year(date_str):
    """Calendar date string (``YYYY-MM-DD``) -> decimal year."""
    d = date.fromisoformat(date_str)
    year_start = date(d.year, 1, 1)
    next_year_start = date(d.year + 1, 1, 1)
    return d.year + (d - year_start).days / (next_year_start - year_start).days


def is_single_window(mlr_dir, dataset=DATASET):
    """Return True if ``dataset`` has a single full-span MLR result at
    ``mlr-estimates/{dataset}/mlr_results.json``."""
    return (Path(mlr_dir) / dataset / "mlr_results.json").exists()


def seasonal_timepoints(mlr_dir, dataset=DATASET):
    if is_single_window(mlr_dir, dataset):
        return [""]
    prefix = f"{dataset}_"
    seasons = []
    for path in glob(str(Path(mlr_dir) / f"{prefix}*")):
        if (Path(path) / "mlr_results.json").exists():
            seasons.append(Path(path).name[len(prefix):])
    return sorted(seasons)


def _primary_location(metadata):
    locations = [loc for loc in metadata["location"] if loc != "hierarchical"]
    if not locations:
        raise ValueError("No non-hierarchical location in MLR metadata")
    return locations[0]


def _dataset_subdir(dataset, timepoint):
    return dataset if timepoint == "" else f"{dataset}_{timepoint}"


def variant_log_fitness(mlr_dir, timepoint, dataset=DATASET):
    """variant -> log(growth advantage) for one window (``other`` dropped).

    Mirrors ``ff_io.variant_growth_advantages``: the MLR pivot is absent from
    the ``ga`` site and has growth advantage 1.0 (log fitness 0.0).
    """
    with open(
        Path(mlr_dir) / _dataset_subdir(dataset, timepoint) / "mlr_results.json"
    ) as handle:
        mlr = json.load(handle)
    location = _primary_location(mlr["metadata"])
    ga = {}
    for record in mlr["data"]:
        if record.get("value") is None:
            continue
        if (
            record.get("site") == "ga"
            and record.get("ps") == "median"
            and record.get("location") == location
            and record.get("variant") != "other"
        ):
            ga[record["variant"]] = record["value"]
    variants = [v for v in mlr["metadata"].get("variants", []) if v != "other"]
    if not variants:
        variants = list(ga)
    return {v: math.log(ga.get(v, 1.0)) for v in variants}


def variant_parents(seqcounts_dir, timepoint, dataset=DATASET):
    """child variant -> closest parent for one window (rootless edges dropped)."""
    path = (
        Path(seqcounts_dir)
        / _dataset_subdir(dataset, timepoint)
        / "variant_relationships.tsv"
    )
    parents = {}
    with open(path) as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        for row in reader:
            parent = row.get("closest_parent") or ""
            if parent.strip():
                parents[row["variant"]] = parent
    return parents


def variant_origin_dates(seqcounts_dir, dataset=DATASET, quantile=0.05):
    """variant -> (origin_date_iso, origin_year) from post-QC daily counts.

    Computes the weighted ``quantile`` (default 5th percentile) of each
    variant's post-QC collection dates, capturing emergence without sensitivity
    to isolated early detections.
    """
    base = Path(seqcounts_dir) / dataset
    counts_path = base / "clean_seq_counts.tsv"
    if not counts_path.exists():
        counts_path = base / "collapsed_seq_counts.tsv"
    if not counts_path.exists():
        return {}

    by_variant = {}
    with open(counts_path) as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        for row in reader:
            variant = row.get("variant") or row.get("clade")
            if not variant or variant == "other":
                continue
            seq = int(row["sequences"])
            if seq <= 0:
                continue
            by_variant.setdefault(variant, {})[row["date"]] = (
                by_variant.get(variant, {}).get(row["date"], 0) + seq
            )

    origins = {}
    for variant, date_counts in by_variant.items():
        items = sorted(date_counts.items())
        total = sum(c for _, c in items)
        target = quantile * total
        cum = 0
        chosen = items[0][0]
        for d, c in items:
            cum += c
            if cum >= target:
                chosen = d
                break
        origins[variant] = (chosen, decimal_year(chosen))
    return origins


def branches(
    mlr_dir,
    seqcounts_dir,
    dataset=DATASET,
    max_branch_span_years=MAX_BRANCH_SPAN_YEARS,
):
    """Yield every parent->child edge that has log fitness on both endpoints.

    In single-window mode, each unique parent->child branch carries the
    daughter lineage's emergence date (``origin_date``, ``origin_year``) and
    calendar-year label (``timepoint``). Contrasts whose daughter emerged more
    than ``max_branch_span_years`` (default 2.0 yr) after its retained parent
    (e.g. a multi-year saltation like B.1.1 -> BA.3.2.2 spanning 5.8 yr) are
    excluded so cross-era jumps do not distort local temporal slopes or create
    asymmetric high-leverage points across predictor comparisons. In
    multi-window mode, each row carries its season window label.
    """
    rows = []
    if is_single_window(mlr_dir, dataset):
        fitness = variant_log_fitness(mlr_dir, "", dataset)
        parents = variant_parents(seqcounts_dir, "", dataset)
        origins = variant_origin_dates(seqcounts_dir, dataset)
        skipped = []
        for child, parent in sorted(parents.items()):
            if child in fitness and parent in fitness:
                origin_date, origin_year = origins.get(child, ("", None))
                _, parent_year = origins.get(parent, ("", None))
                if (
                    max_branch_span_years is not None
                    and origin_year is not None
                    and parent_year is not None
                    and (origin_year - parent_year) > max_branch_span_years
                ):
                    skipped.append((parent, child, origin_year - parent_year))
                    continue
                rows.append(
                    {
                        "timepoint": origin_date[:4] if origin_date else "all",
                        "origin_date": origin_date,
                        "origin_year": origin_year,
                        "parent": parent,
                        "child": child,
                        "delta_log_fitness": fitness[child] - fitness[parent],
                    }
                )
        if skipped:
            summary = ", ".join(
                f"{p}->{c} ({span:.2f} yr)" for p, c, span in skipped
            )
            log(
                f"Skipped {len(skipped)} parent->child branch(es) exceeding "
                f"{max_branch_span_years:g} yr emergence span: {summary}"
            )
        return rows

    for timepoint in seasonal_timepoints(mlr_dir, dataset):
        fitness = variant_log_fitness(mlr_dir, timepoint, dataset)
        parents = variant_parents(seqcounts_dir, timepoint, dataset)
        for child, parent in parents.items():
            if child in fitness and parent in fitness:
                rows.append(
                    {
                        "timepoint": timepoint,
                        "origin_date": "",
                        "origin_year": None,
                        "parent": parent,
                        "child": child,
                        "delta_log_fitness": fitness[child] - fitness[parent],
                    }
                )
    return rows


def read_tsv_map(path, key_col, value_col, delimiter="\t", cast=float):
    """Read a two-column lookup, skipping rows that fail to cast."""
    result = {}
    with open(path) as handle:
        for row in csv.DictReader(handle, delimiter=delimiter):
            try:
                result[row[key_col]] = cast(row[value_col])
            except (ValueError, KeyError, TypeError):
                continue
    return result
