#!/usr/bin/env python3
"""Fit linear models relating branch mutation counts to fitness change.

Port of the "Linear model across predictors" and "Slope through time" sections of
``lineage-deltas.nb``. Three outputs:

  * linear_model_coefficients.tsv -- multiple regression of delta log fitness on
    the change in substitution count across four non-overlapping genome regions
    (spike RBD, spike S1 outside the RBD, ORF1ab, accessory), with per-term
    estimate / standard error / t / p, fit over all branches and separately over
    early vs late seasons. The multiple regression isolates each region's partial
    contribution, removing the confounding present in the marginal scatters (a
    more-evolved lineage accrues substitutions everywhere at once).
  * linear_model_predictions.tsv -- per-branch fitted value from the pooled
    ("all") model, for the predicted-vs-observed scatter.
  * slope_through_time.tsv -- locally weighted multiple-regression partial
    slopes through time (Gaussian kernel over daughter lineage emergence date,
    with HC1 heteroskedasticity-robust standard errors) alongside unsmoothed
    per-calendar-year OLS estimates and 95% confidence intervals, or legacy
    per-season simple slopes when ``origin_year`` is absent.
  * combined_predictor_models.tsv (optional, when ``--predictor-deltas``,
    ``--esm-deltas`` and ``--combined-output`` are supplied) -- nested
    multiple regressions on the matched complete-case branch set comparing
    substitution-count baselines (spike S1, RBD + non-RBD S1, and the four-region
    model) with and without EvEscape and ESM-2 semanticity scores, alongside
    HC1 robust p-values, standardized partial slopes and cross-validated error.
"""

import argparse
import csv
from datetime import date

import numpy as np
from scipy import stats

import ld_io

# regression design: delta_log_fitness ~ these non-overlapping region deltas
PREDICTOR_COLUMNS = [
    "delta_rbd_muts",
    "delta_s1_nonrbd_muts",
    "delta_orf1ab_muts",
    "delta_accessory_muts",
]


def parse_args():
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawTextHelpFormatter
    )
    parser.add_argument("--branch-deltas", required=True)
    parser.add_argument("--predictor-deltas", default=None)
    parser.add_argument("--esm-deltas", default=None)
    parser.add_argument("--coefficients-output", required=True)
    parser.add_argument("--predictions-output", required=True)
    parser.add_argument("--slope-output", required=True)
    parser.add_argument("--combined-output", default=None)
    parser.add_argument(
        "--late-from",
        default="2022",
        help="legacy season-string cutoff when origin_date is absent",
    )
    parser.add_argument(
        "--late-from-date",
        default="2022-07-01",
        help="ISO date cutoff for early (<) vs late (>=) when origin_date is present",
    )
    parser.add_argument(
        "--kernel-sigma",
        type=float,
        default=0.35,
        help="Gaussian kernel bandwidth in years for locally weighted partial slopes (default: 0.35)",
    )
    parser.add_argument(
        "--min-neff",
        type=float,
        default=10.0,
        help="minimum effective sample size (and annual-bin branch count) to emit a time point (default: 10)",
    )
    return parser.parse_args()


def read_rows(path):
    with open(path) as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def design_matrix(rows):
    return np.array(
        [[1.0] + [float(r[c]) for c in PREDICTOR_COLUMNS] for r in rows]
    )


def collapse_to_pairs(rows):
    """Collapse to one row per unique parent->child pair.

    A pair recurs across every window it co-circulates in with identical mutation
    deltas (structural) and only a window-varying fitness delta, so treating each
    window as a separate observation is pseudoreplication that shrinks OLS standard
    errors. We keep the shared covariates and average the fitness delta, giving one
    independent phylogenetic contrast per pair for the regression inference.
    """
    by_pair = {}
    for row in rows:
        by_pair.setdefault((row["parent"], row["child"]), []).append(row)
    collapsed = []
    for group in by_pair.values():
        base = dict(group[0])
        base["delta_log_fitness"] = float(
            np.mean([float(g["delta_log_fitness"]) for g in group])
        )
        collapsed.append(base)
    return collapsed


def fit_multiple(rows):
    """Fit OLS ``delta_log_fitness ~ 1 + PREDICTOR_COLUMNS`` on unique pairs.

    Rows are first collapsed to one observation per parent->child pair (see
    ``collapse_to_pairs``) so p-values are not inflated by the same contrast
    recurring across windows. Return a dict with per-term estimate / standard error
    / t / p (ordinary OLS inference: coefficient covariance ``sigma^2 (X'X)^-1``,
    two-sided Student-t p-values on ``n - k`` degrees of freedom), plus
    ``r_squared``, ``n`` and the raw coefficient vector. ``None`` if too few rows.
    """
    rows = collapse_to_pairs(rows)
    k = len(PREDICTOR_COLUMNS) + 1  # predictors + intercept
    n = len(rows)
    if n <= k:
        return None
    x = design_matrix(rows)
    y = np.array([float(r["delta_log_fitness"]) for r in rows])
    coef, *_ = np.linalg.lstsq(x, y, rcond=None)
    residuals = y - x @ coef
    ss_res = float(np.sum(residuals**2))
    ss_tot = float(np.sum((y - y.mean()) ** 2))
    r_squared = 1 - ss_res / ss_tot if ss_tot > 0 else float("nan")

    dof = n - k
    sigma2 = ss_res / dof
    cov = sigma2 * np.linalg.inv(x.T @ x)
    se = np.sqrt(np.diag(cov))
    tvals = coef / se
    pvals = 2.0 * stats.t.sf(np.abs(tvals), dof)

    terms = ["intercept"] + PREDICTOR_COLUMNS
    term_rows = [
        {
            "term": term,
            "estimate": float(coef[i]),
            "se": float(se[i]),
            "t": float(tvals[i]),
            "p": float(pvals[i]),
        }
        for i, term in enumerate(terms)
    ]
    return {"terms": term_rows, "r_squared": r_squared, "n": n, "coef": coef}


def simple_slope(rows, column):
    if len(rows) < 3:
        return None
    x = np.array([float(r[column]) for r in rows])
    y = np.array([float(r["delta_log_fitness"]) for r in rows])
    if np.ptp(x) == 0:
        return None
    slope, intercept = np.polyfit(x, y, 1)
    return float(slope)


def _monthly_grid(min_year, max_year):
    """Return (iso_date, decimal_year) on the 1st of each month spanning [min_year, max_year]."""
    start_yr = int(np.floor(min_year))
    end_yr = int(np.ceil(max_year))
    grid = []
    for yr in range(start_yr, end_yr + 1):
        for mo in range(1, 13):
            iso = f"{yr:04d}-{mo:02d}-01"
            dy = ld_io.decimal_year(iso)
            if min_year <= dy <= max_year:
                grid.append((iso, dy))
    return grid


def fit_kernel_partial_slopes(rows, sigma=0.35, min_neff=10.0):
    """Gaussian-kernel locally weighted 4-region multiple regression over
    daughter lineage emergence date, returning HC1 sandwich SEs on a monthly grid."""
    dated = [r for r in collapse_to_pairs(rows) if r.get("origin_year")]
    if len(dated) <= len(PREDICTOR_COLUMNS) + 1:
        return []
    t_vals = np.array([float(r["origin_year"]) for r in dated])
    x = design_matrix(dated)
    y = np.array([float(r["delta_log_fitness"]) for r in dated])
    k = x.shape[1]

    lo = max(float(np.min(t_vals)), 2020.42)
    hi = float(np.max(t_vals))
    out = []
    for iso, t0 in _monthly_grid(lo, hi):
        w = np.exp(-0.5 * ((t_vals - t0) / sigma) ** 2)
        w_sum = float(np.sum(w))
        w2_sum = float(np.sum(w * w))
        if w2_sum <= 0:
            continue
        n_eff = (w_sum * w_sum) / w2_sum
        if n_eff < min_neff or n_eff <= k + 1:
            continue
        xtwx = x.T @ (x * w[:, None])
        if np.linalg.cond(xtwx) > 1e10:
            continue
        xtwx_inv = np.linalg.inv(xtwx)
        coef = xtwx_inv @ (x.T @ (w * y))
        resid = y - x @ coef
        # HC1 finite-sample heteroskedasticity-robust sandwich covariance for WLS
        xw_r = x * (w * resid)[:, None]
        meat = xw_r.T @ xw_r
        scale = n_eff / (n_eff - k)
        cov = scale * (xtwx_inv @ meat @ xtwx_inv)
        se = np.sqrt(np.maximum(np.diag(cov), 0.0))
        for i, col in enumerate(PREDICTOR_COLUMNS, start=1):
            out.append(
                {
                    "kind": "kernel",
                    "date": iso,
                    "decimal_year": t0,
                    "term": col,
                    "estimate": float(coef[i]),
                    "se": float(se[i]),
                    "ci_half": float(se[i]),
                    "n_eff": n_eff,
                }
            )
    return out


def fit_yearly_partial_slopes(rows, late_from_date="2022-07-01", min_n=10):
    """Unsmoothed non-overlapping annual (Jul-Jun) 4-region OLS estimates with
    95% Student-t CIs, aligned cleanly to the mid-2022 Early/Late cutoff.

    The initial bin spans Jan 2020-Jun 2021 (Jan-Jun 2020 alone has no RBD
    substitutions) and subsequent bins span Jul-Jun annual windows; bins with
    fewer than ``min_n`` branches are omitted so low-dof tail bins do not
    produce uninformative wide confidence intervals. Each bin is plotted at its
    Jan 1 midpoint so Early (2020-21, 2021-22) and Late (2022-23 onward) bins
    sit strictly on their side of the 2022-07-01 split.
    """
    dated = [r for r in collapse_to_pairs(rows) if r.get("origin_date")]
    max_date = max((r["origin_date"] for r in dated), default="2025-12-31")
    bins = [
        ("Jan 2020–Jun 2021", "2020-01-01", "2021-07-01", "2021-01-01"),
        ("Jul 2021–Jun 2022", "2021-07-01", "2022-07-01", "2022-01-01"),
        ("Jul 2022–Jun 2023", "2022-07-01", "2023-07-01", "2023-01-01"),
        ("Jul 2023–Jun 2024", "2023-07-01", "2024-07-01", "2024-01-01"),
    ]
    if max_date >= "2026-01-01":
        bins.extend(
            [
                ("Jul 2024–Jun 2025", "2024-07-01", "2025-07-01", "2025-01-01"),
                ("Jul 2025–Sep 2026", "2025-07-01", "2027-01-01", "2026-01-01"),
            ]
        )
    else:
        bins.append(("Jul 2024–Dec 2025", "2024-07-01", "2026-01-01", "2025-01-01"))
    out = []
    k = len(PREDICTOR_COLUMNS) + 1
    for label, lo, hi, mid_iso in bins:
        bin_rows = [r for r in dated if lo <= r["origin_date"] < hi]
        fit = fit_multiple(bin_rows)
        if fit is None:
            continue
        n = fit["n"]
        dof = n - k
        if n < min_n or dof <= 0:
            continue
        t_crit = float(stats.t.ppf(0.975, dof))
        dy = ld_io.decimal_year(mid_iso)
        period = "early" if mid_iso < late_from_date else "late"
        for term in fit["terms"]:
            if term["term"] == "intercept":
                continue
            out.append(
                {
                    "kind": "yearly",
                    "date": mid_iso,
                    "decimal_year": dy,
                    "bin_label": label,
                    "period": period,
                    "term": term["term"],
                    "estimate": term["estimate"],
                    "se": term["se"],
                    "ci_half": t_crit * term["se"],
                    "n_eff": float(n),
                }
            )
    return out


PLM_COLUMNS = [
    "evescape",
    "esm_650M_pretrained",
    "esm_650M_fine_tuned",
]


def _attach_plm_predictors(branch_rows, predictor_path, esm_path):
    """Attach per-pair mean EvEscape and ESM-2 deltas onto collapsed branch rows.

    Returns only unique (parent, child) pairs that have non-null values for all
    PLM predictors so nested model comparisons share an identical branch set.
    """
    collapsed = collapse_to_pairs(branch_rows)
    by_pair = {(r["parent"], r["child"]): dict(r) for r in collapsed}

    eve_vals = {}
    for r in read_rows(predictor_path):
        if r.get("predictor") != "evescape":
            continue
        val = r.get("delta_predictor", "")
        if val not in ("", "nan", "NaN"):
            eve_vals.setdefault((r["parent"], r["child"]), []).append(float(val))

    esm_vals = {}
    for r in read_rows(esm_path):
        key = (r["parent"], r["child"])
        for col in ("esm_650M_pretrained", "esm_650M_fine_tuned"):
            val = r.get(col, "")
            if val not in ("", "nan", "NaN"):
                esm_vals.setdefault(key, {}).setdefault(col, []).append(float(val))

    matched = []
    for key, row in by_pair.items():
        if key not in eve_vals or key not in esm_vals:
            continue
        if not all(col in esm_vals[key] for col in ("esm_650M_pretrained", "esm_650M_fine_tuned")):
            continue
        row["evescape"] = float(np.mean(eve_vals[key]))
        row["esm_650M_pretrained"] = float(np.mean(esm_vals[key]["esm_650M_pretrained"]))
        row["esm_650M_fine_tuned"] = float(np.mean(esm_vals[key]["esm_650M_fine_tuned"]))
        matched.append(row)
    return matched


def _fit_ols_diagnostics(rows, columns, cv_folds=10, cv_reps=50, seed=42):
    """Fit OLS on ``columns`` with HC1 robust inference, LOOCV, and repeated K-fold CV."""
    n = len(rows)
    k = len(columns) + 1
    if n <= k + 1:
        return None
    x_raw = np.array([[float(r[c]) for c in columns] for r in rows], dtype=float)
    y = np.array([float(r["delta_log_fitness"]) for r in rows], dtype=float)
    x = np.column_stack([np.ones(n), x_raw])
    xtx_inv = np.linalg.pinv(x.T @ x)
    beta = xtx_inv @ (x.T @ y)
    resid = y - x @ beta
    rss = float(np.sum(resid**2))
    tss = float(np.sum((y - y.mean()) ** 2))
    r2 = 1.0 - rss / tss if tss > 0 else float("nan")
    dof = n - k

    # Classical OLS and HC1 heteroskedasticity-robust inference.
    se_ols = np.sqrt(np.maximum(np.diag((rss / dof) * xtx_inv), 0.0))
    p_ols = 2.0 * stats.t.sf(np.abs(beta / np.maximum(se_ols, 1e-15)), dof)
    meat = x.T @ (x * (resid[:, None] ** 2))
    cov_hc1 = (n / dof) * (xtx_inv @ meat @ xtx_inv)
    se_hc1 = np.sqrt(np.maximum(np.diag(cov_hc1), 0.0))
    p_hc1 = 2.0 * stats.t.sf(np.abs(beta / np.maximum(se_hc1, 1e-15)), dof)

    sd_y = float(np.std(y, ddof=1))
    sd_x = np.std(x_raw, axis=0, ddof=1)
    beta_std = beta[1:] * sd_x / sd_y if sd_y > 0 else np.full(len(columns), float("nan"))

    # Exact analytical LOOCV via hat-matrix diagonal.
    h_diag = np.sum((x @ xtx_inv) * x, axis=1)
    loo_err = resid / np.maximum(1.0 - h_diag, 1e-12)
    loo_rmse = float(np.sqrt(np.mean(loo_err**2)))
    loo_r2 = 1.0 - float(np.sum(loo_err**2)) / tss if tss > 0 else float("nan")

    # Deterministic repeated K-fold CV RMSE.
    rng = np.random.default_rng(seed)
    cv_rmses = []
    k_eff = min(cv_folds, n)
    for _ in range(cv_reps):
        idx = rng.permutation(n)
        preds = np.empty(n)
        for fold in np.array_split(idx, k_eff):
            train = np.setdiff1d(idx, fold)
            x_tr, y_tr = x[train], y[train]
            b_tr = np.linalg.pinv(x_tr.T @ x_tr) @ (x_tr.T @ y_tr)
            preds[fold] = x[fold] @ b_tr
        cv_rmses.append(float(np.sqrt(np.mean((y - preds) ** 2))))

    return {
        "n": n,
        "k": k,
        "dof": dof,
        "rss": rss,
        "r_squared": r2,
        "p_ols": p_ols[1:],
        "p_hc1": p_hc1[1:],
        "beta_std": beta_std,
        "loocv_r_squared": loo_r2,
        "loocv_rmse": loo_rmse,
        "cv10_rmse": float(np.mean(cv_rmses)),
    }


def fit_combined_predictor_models(branch_rows, predictor_path, esm_path, late_from_date="2022-07-01"):
    """Compare substitution-count models with and without PLM scores on matched branches."""
    matched = _attach_plm_predictors(branch_rows, predictor_path, esm_path)
    has_origin = any(r.get("origin_date") for r in matched)
    if has_origin:
        groups = {
            "all": matched,
            "early": [r for r in matched if r.get("origin_date", "") < late_from_date],
            "late": [r for r in matched if r.get("origin_date", "") >= late_from_date],
        }
    else:
        groups = {"all": matched}

    specs = [
        # Single predictors and count baselines
        ("evescape", None, "", ["evescape"]),
        ("esm_650M_pretrained", None, "", ["esm_650M_pretrained"]),
        ("esm_650M_fine_tuned", None, "", ["esm_650M_fine_tuned"]),
        ("s1", None, "", ["delta_s1_muts"]),
        ("rbd_s1nonrbd", "s1", "rbd_split", ["delta_rbd_muts", "delta_s1_nonrbd_muts"]),
        ("four_region", None, "", list(PREDICTOR_COLUMNS)),
        # Adding each PLM to S1 count alone
        ("s1+evescape", "s1", "evescape", ["delta_s1_muts", "evescape"]),
        ("s1+esm_650M_pretrained", "s1", "esm_650M_pretrained", ["delta_s1_muts", "esm_650M_pretrained"]),
        ("s1+esm_650M_fine_tuned", "s1", "esm_650M_fine_tuned", ["delta_s1_muts", "esm_650M_fine_tuned"]),
        # Reverse: adding S1 count to each PLM alone
        ("evescape+s1", "evescape", "delta_s1_muts", ["evescape", "delta_s1_muts"]),
        ("esm_650M_pretrained+s1", "esm_650M_pretrained", "delta_s1_muts", ["esm_650M_pretrained", "delta_s1_muts"]),
        ("esm_650M_fine_tuned+s1", "esm_650M_fine_tuned", "delta_s1_muts", ["esm_650M_fine_tuned", "delta_s1_muts"]),
        # Adding each PLM to RBD + non-RBD S1
        ("rbd_s1nonrbd+evescape", "rbd_s1nonrbd", "evescape", ["delta_rbd_muts", "delta_s1_nonrbd_muts", "evescape"]),
        ("rbd_s1nonrbd+esm_650M_pretrained", "rbd_s1nonrbd", "esm_650M_pretrained", ["delta_rbd_muts", "delta_s1_nonrbd_muts", "esm_650M_pretrained"]),
        ("rbd_s1nonrbd+esm_650M_fine_tuned", "rbd_s1nonrbd", "esm_650M_fine_tuned", ["delta_rbd_muts", "delta_s1_nonrbd_muts", "esm_650M_fine_tuned"]),
        # Adding PLMs to the four-region multiple regression
        ("four_region+evescape", "four_region", "evescape", list(PREDICTOR_COLUMNS) + ["evescape"]),
        ("four_region+esm_650M_pretrained", "four_region", "esm_650M_pretrained", list(PREDICTOR_COLUMNS) + ["esm_650M_pretrained"]),
        ("four_region+esm_650M_fine_tuned", "four_region", "esm_650M_fine_tuned", list(PREDICTOR_COLUMNS) + ["esm_650M_fine_tuned"]),
        ("four_region+all_plms", "four_region", "all_plms", list(PREDICTOR_COLUMNS) + list(PLM_COLUMNS)),
    ]

    results = []
    for group, group_rows in groups.items():
        fitted = {}
        for name, base_name, added_term, cols in specs:
            fit = _fit_ols_diagnostics(group_rows, cols)
            if fit is None:
                continue
            fitted[name] = fit
            row = {
                "group": group,
                "model": name,
                "baseline": base_name or "",
                "added_term": added_term,
                "n": fit["n"],
                "r_squared": fit["r_squared"],
                "delta_r_squared": None,
                "f_stat": None,
                "p_ols": None,
                "p_hc1": None,
                "added_beta_std": None,
                "loocv_r_squared": fit["loocv_r_squared"],
                "loocv_rmse": fit["loocv_rmse"],
                "cv10_rmse": fit["cv10_rmse"],
            }
            if base_name and base_name in fitted:
                base = fitted[base_name]
                df1 = fit["k"] - base["k"]
                if df1 > 0 and fit["rss"] > 0:
                    f_stat = ((base["rss"] - fit["rss"]) / df1) / (fit["rss"] / fit["dof"])
                    p_ols = float(stats.f.sf(f_stat, df1, fit["dof"]))
                    row["delta_r_squared"] = fit["r_squared"] - base["r_squared"]
                    row["f_stat"] = float(f_stat)
                    row["p_ols"] = p_ols
                    if df1 == 1 and added_term in cols:
                        idx = cols.index(added_term)
                        row["p_hc1"] = float(fit["p_hc1"][idx])
                        row["added_beta_std"] = float(fit["beta_std"][idx])
            results.append(row)
    return results


def main():
    args = parse_args()
    rows = read_rows(args.branch_deltas)
    has_origin_dates = any(r.get("origin_date") for r in rows)

    if has_origin_dates:
        groups = {
            "all": rows,
            "early": [r for r in rows if r.get("origin_date", "") < args.late_from_date],
            "late": [r for r in rows if r.get("origin_date", "") >= args.late_from_date],
        }
    else:
        groups = {
            "all": rows,
            "early": [r for r in rows if r["timepoint"] < args.late_from],
            "late": [r for r in rows if r["timepoint"] >= args.late_from],
        }

    fits = {group: fit_multiple(group_rows) for group, group_rows in groups.items()}

    with open(args.coefficients_output, "w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(
            ["group", "term", "estimate", "se", "t", "p", "r_squared", "n"]
        )
        for group, fit in fits.items():
            if fit is None:
                continue
            for term in fit["terms"]:
                writer.writerow(
                    [
                        group,
                        term["term"],
                        f"{term['estimate']:.6f}",
                        f"{term['se']:.6f}",
                        f"{term['t']:.4f}",
                        f"{term['p']:.3e}",
                        f"{fit['r_squared']:.4f}",
                        fit["n"],
                    ]
                )
    ld_io.log(f"Wrote linear-model coefficients to {args.coefficients_output}")

    # Per-branch fitted values from the pooled ("all") model.
    all_fit = fits["all"]
    with open(args.predictions_output, "w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["timepoint", "parent", "child", "lm_predicted"])
        if all_fit is not None:
            predicted = design_matrix(rows) @ all_fit["coef"]
            for row, pred in zip(rows, predicted):
                writer.writerow(
                    [row["timepoint"], row["parent"], row["child"], f"{pred:.6f}"]
                )
    ld_io.log(f"Wrote linear-model predictions to {args.predictions_output}")

    if has_origin_dates:
        kernel_rows = fit_kernel_partial_slopes(
            rows, sigma=args.kernel_sigma, min_neff=args.min_neff
        )
        yearly_rows = fit_yearly_partial_slopes(
            rows, late_from_date=args.late_from_date, min_n=args.min_neff
        )
        all_slope_rows = kernel_rows + yearly_rows
        with open(args.slope_output, "w", newline="") as handle:
            writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
            writer.writerow(
                [
                    "kind",
                    "date",
                    "decimal_year",
                    "bin_label",
                    "period",
                    "term",
                    "estimate",
                    "se",
                    "ci_half",
                    "n_eff",
                ]
            )
            for kr in all_slope_rows:
                writer.writerow(
                    [
                        kr["kind"],
                        kr["date"],
                        f"{kr['decimal_year']:.4f}",
                        kr.get("bin_label", ""),
                        kr.get("period", ""),
                        kr["term"],
                        f"{kr['estimate']:.6f}",
                        f"{kr['se']:.6f}",
                        f"{kr['ci_half']:.6f}",
                        f"{kr['n_eff']:.2f}",
                    ]
                )
        ld_io.log(
            f"Wrote {len(kernel_rows)} Gaussian-kernel (sigma={args.kernel_sigma} yr) "
            f"and {len(yearly_rows)} annual-bin partial-slope rows to {args.slope_output}"
        )
    else:
        timepoints = sorted({r["timepoint"] for r in rows})
        with open(args.slope_output, "w", newline="") as handle:
            writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
            writer.writerow(["timepoint", "predictor", "slope", "n"])
            for timepoint in timepoints:
                season_rows = [r for r in rows if r["timepoint"] == timepoint]
                for column, label in [
                    ("delta_spike_muts", "spike"),
                    ("delta_nonspike_muts", "nonspike"),
                    ("delta_nuc_muts", "all"),
                ]:
                    slope = simple_slope(season_rows, column)
                    if slope is not None:
                        writer.writerow(
                            [timepoint, label, f"{slope:.6f}", len(season_rows)]
                        )
        ld_io.log(f"Wrote slope-through-time to {args.slope_output}")

    if args.combined_output and args.predictor_deltas and args.esm_deltas:
        combined_rows = fit_combined_predictor_models(
            rows,
            args.predictor_deltas,
            args.esm_deltas,
            late_from_date=args.late_from_date,
        )
        with open(args.combined_output, "w", newline="") as handle:
            writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
            writer.writerow(
                [
                    "group",
                    "model",
                    "baseline",
                    "added_term",
                    "n",
                    "r_squared",
                    "delta_r_squared",
                    "f_stat",
                    "p_ols",
                    "p_hc1",
                    "added_beta_std",
                    "loocv_r_squared",
                    "loocv_rmse",
                    "cv10_rmse",
                ]
            )
            for cr in combined_rows:
                writer.writerow(
                    [
                        cr["group"],
                        cr["model"],
                        cr["baseline"],
                        cr["added_term"],
                        cr["n"],
                        f"{cr['r_squared']:.4f}",
                        "" if cr["delta_r_squared"] is None else f"{cr['delta_r_squared']:.4f}",
                        "" if cr["f_stat"] is None else f"{cr['f_stat']:.3f}",
                        "" if cr["p_ols"] is None else f"{cr['p_ols']:.3e}",
                        "" if cr["p_hc1"] is None else f"{cr['p_hc1']:.3e}",
                        "" if cr["added_beta_std"] is None else f"{cr['added_beta_std']:.4f}",
                        f"{cr['loocv_r_squared']:.4f}",
                        f"{cr['loocv_rmse']:.4f}",
                        f"{cr['cv10_rmse']:.4f}",
                    ]
                )
        ld_io.log(
            f"Wrote {len(combined_rows)} combined predictor model rows to {args.combined_output}"
        )


if __name__ == "__main__":
    main()
