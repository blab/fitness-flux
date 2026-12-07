# Inclusion thresholds for MLR variant modeling

## v2.0.0 update (single-window 2020–2026)

When the workflow moved from per-season sliding windows to single multi-year anchored MLR fits (`defaults/config.yaml`) and extended through `2026-09-30`, declining 2026 sequencing volume exposed a failure mode in the earlier count-only Pango lineage cutoffs (`collapse_threshold: 500`, `min_core_count: 200`): together they dropped **28.1%** of 2026 sequences (`17.9%` from `min_core_count = 200` eliminating live clades and `10.1%` from `collapse_threshold = 500`), leaving 2026 severely under-represented in the temporal partial-slope analysis. Lowering a pure count floor without a frequency filter (e.g., `200–300` with `min_core_count = 0`) instead retained low-frequency basal relics such as `B.1.1.529` ($n = 304$, `0.02%` of 2022), degrading the four-region branch regression from $R^2 = 0.85$ to $R^2 \approx 0.45\text{–}0.50$.

Production v2.0.0 therefore uses uniform single-window criteria across the full span:
- **Clades (`sarscov2_clades`, `h3n2_clades`):** `clade_min_count: 50` with `drop_other: true` (dropping rare, recombinant and unassigned sequences rather than pooling them into a multi-year constant-fitness `other` bucket).
- **Pango lineages (`sarscov2_lineages`):** retain a lineage only if it reaches at least **1% peak 28-day rolling frequency** (`collapse_min_freq: 0.01`, `collapse_freq_window: 28`) **and** at least **100 sequences** (`collapse_threshold: 100`, dropping `min_core_count`), while blocking parent roll-ups across temporal gaps exceeding **365 days** (`max_rollup_gap_days: 365`) so chronic-infection saltations do not collapse into extinct ancestors. In `lineage-deltas-analysis/scripts/ld_io.py`, parent-to-daughter contrasts spanning more than 2 years between emergence dates are also excluded (`MAX_BRANCH_SPAN_YEARS = 2.0`). This brings dropped 2026 sequences down from `28.1%` to **1.4%**, retains **406 lineages** across 3,582,234 sequences (**390** unique parent-to-child branches), balances branch counts across all six Jul–Jun annual bins (`50–79` branches/bin), and preserves the clean four-region regression ($R^2 = 0.85$).

---

## Original per-window threshold sweep (v1.x)

How to set the per-window thresholds that decide which variants are modeled
separately vs collapsed before MLR fitting. Two write-ups, with figures:

- [`clade-analysis.md`](clade-analysis.md) — Nextstrain **clades** (`clade_min_count` /
  `clade_min_freq`), which collapse rare clades into a universal `other`.
- [`lineage-analysis.md`](lineage-analysis.md) — Pango **lineages** (`collapse_threshold` +
  `min_core_count`), which roll rare lineages up into their parent.

The two reach **opposite** conclusions, for a principled reason. In both, scoring
the fit on its own labels (cross-entropy, or equally MSE/MAE) is confounded — it
rewards collapsing — so neither selects on it.

- **Clades**: the binding failure mode is over-collapse into an incoherent `other`
  bucket, which scales with **frequency**. → use a mean-frequency threshold,
  `clade_min_freq = 0.1 %` (implemented as `--clade-min-freq` in `prepare-data.py`,
  set for all clade datasets in `defaults/config.yaml`).
- **Lineages**: parent-rollup makes over-collapse gentle, so the binding mode is
  estimation **noise**, which scales with absolute **count** (growth-rate
  SE ≈ 0.084/√count). → keep `collapse_threshold` a count (`500`; ~200–500 supported,
  a frequency would be worse). A second, structural failure mode — *relic residuals*
  (near-extinct ancestors padded out by scattered descendants) that corrupt the
  lineage mutation→fitness deltas — is fixed by a self-supporting `min_core_count`
  floor (`200`, `--min-core-count` in `collapse-lineage-counts.py`). Both are tuned
  for the lineage **deltas** analysis; clades carry the flux.

## Layout

```
scripts/sweep_clade_min_seq.py        # for each (dataset, theta): prepare-data (+ collapse for
                                      #   lineages) + MLR -> scratch/; clades use MAP, lineages MAP
scripts/mlr-config-map.yaml           # MAP config for the clade sweep
scripts/mlr-config-lineage-map.yaml   # MAP config for the lineage sweep (pivot auto)
scripts/mlr-config-lineage-nuts.yaml  # NUTS config for lineage re-validation at the recommended theta
scripts/score_sweep.py                # clades: coarse/fixed CE + per-clade peaks -> results/
scripts/score_lineage_sweep.py        # lineages: coarse/fixed CE, analytic SE noise, fitness-signal-lost
scripts/plot_sweep.py                 # clade figures + recommendation
scripts/plot_lineage_sweep.py         # lineage figures + recommendation
scripts/verify_offramp.py             # tunes min_core_count to the lineage deltas correlation (12 seasons)
results/                              # *.tsv metrics (not versioned)
figures/                              # ce_confound/overcollapse/clade_peaks + lineage_* (versioned)
scratch/                              # per-threshold counts + MLR fits + cached alias_key.json (not versioned)
```

## Reproduce

From the repository root (reuses the cached, threshold-independent
`sequence-counts/{dataset}/seq_counts.tsv`; does not touch the production config or
canonical outputs):

```
# clades
python inclusion-thresholds/scripts/sweep_clade_min_seq.py
python inclusion-thresholds/scripts/score_sweep.py
python inclusion-thresholds/scripts/plot_sweep.py

# lineages (per window: sarscov2_lineages_{2020-21,2021-22,2023,2025})
python inclusion-thresholds/scripts/sweep_clade_min_seq.py --dataset sarscov2_lineages_2021-22
python inclusion-thresholds/scripts/score_lineage_sweep.py
python inclusion-thresholds/scripts/plot_lineage_sweep.py
```

The sweep is idempotent — it skips any `(dataset, theta)` whose fit already exists.
Datasets and the count/frequency grids are defined at the top of
`sweep_clade_min_seq.py`. The lineage collapse step reads a cached
`scratch/alias_key.json` (pre-fetched once) via `collapse-lineage-counts.py --aliasing`.
