"""Phase C benchmarking, baselines, permutation tests, and power simulations.

All statistical helpers use plain numpy/scipy so every formula is transparent
and easy to explain line by line.
"""

from __future__ import annotations

from typing import Any

import numpy as np
import pandas as pd
from scipy.stats import rankdata

# Kyte-Doolittle (1982) hydropathy index for the 20 standard amino acids.
# Used for our zero-training physico-chemical baseline: |H(alt) - H(ref)|.
# NEEDS HUMAN VERIFICATION against original paper: Kyte & Doolittle, J Mol Biol 1982.
KYTE_DOOLITTLE = {
    "I": 4.5, "V": 4.2, "L": 3.8, "F": 2.8, "C": 2.5,
    "M": 1.9, "A": 1.8, "G": -0.4, "T": -0.7, "S": -0.8,
    "W": -0.9, "Y": -1.3, "P": -1.6, "H": -3.2, "E": -3.5,
    "Q": -3.5, "D": -3.5, "N": -3.5, "K": -3.9, "R": -4.5,
}

REGION_ORDER = ["pore_loop", "tm_non_pore", "linker", "c_terminus", "n_terminus"]


def add_hydropathy_delta(df: pd.DataFrame) -> pd.DataFrame:
    """Add |ΔH| (absolute Kyte-Doolittle hydropathy change) for missense rows."""
    out = df.copy()
    h_ref = out["ref_aa1"].map(KYTE_DOOLITTLE)
    h_alt = out["alt_aa1"].map(KYTE_DOOLITTLE)
    out["delta_hydropathy_abs"] = (h_alt - h_ref).abs()
    return out


def roc_auc_mann_whitney(y_true: np.ndarray, scores: np.ndarray) -> float:
    """Exact ROC-AUC via the Mann-Whitney U statistic with average-rank ties.

    Returns np.nan if all labels are 0 or all labels are 1.
    """
    y = np.asarray(y_true, dtype=bool)
    s = np.asarray(scores, dtype=float)
    n_pos = int(y.sum())
    n_neg = int(len(y) - n_pos)
    if n_pos == 0 or n_neg == 0:
        return float("nan")
    ranks = rankdata(s, method="average")
    rank_sum_pos = float(ranks[y].sum())
    u_stat = rank_sum_pos - (n_pos * (n_pos + 1)) / 2.0
    return u_stat / (n_pos * n_neg)


def spearman_corr(x: np.ndarray, y: np.ndarray) -> float:
    """Exact Spearman rank correlation coefficient with average-rank ties."""
    xv = np.asarray(x, dtype=float)
    yv = np.asarray(y, dtype=float)
    if len(xv) < 3 or np.all(xv == xv[0]) or np.all(yv == yv[0]):
        return float("nan")
    rx = rankdata(xv, method="average")
    ry = rankdata(yv, method="average")
    rx_c = rx - rx.mean()
    ry_c = ry - ry.mean()
    denom = float(np.sqrt(np.sum(rx_c * rx_c) * np.sum(ry_c * ry_c)))
    if denom == 0.0:
        return float("nan")
    return float(np.sum(rx_c * ry_c) / denom)


def wilson_ci(k: int, n: int, z: float = 1.959963984540054) -> tuple[float, float]:
    """Wilson score 95% confidence interval for a binomial proportion k / n."""
    if n == 0:
        return (float("nan"), float("nan"))
    p = k / n
    z2 = z * z
    denom = 1.0 + z2 / n
    center = (p + z2 / (2.0 * n)) / denom
    half = (z * np.sqrt((p * (1.0 - p) + z2 / (4.0 * n)) / n)) / denom
    return (max(0.0, float(center - half)), min(1.0, float(center + half)))


def brier_score(y_true: np.ndarray, probs: np.ndarray) -> float:
    """Mean squared error between binary outcomes (0/1) and probability scores."""
    y = np.asarray(y_true, dtype=float)
    p = np.asarray(probs, dtype=float)
    if len(y) == 0:
        return float("nan")
    return float(np.mean((p - y) ** 2))


def classify_supporting(scores: np.ndarray, path_min: float, benign_max: float) -> np.ndarray:
    """Apply supporting-level pathogenic / indeterminate / benign thresholds."""
    s = np.asarray(scores, dtype=float)
    labels = np.full(len(s), "indeterminate", dtype=object)
    labels[s >= path_min] = "pathogenic_supporting"
    labels[s <= benign_max] = "benign_supporting"
    return labels


def confusion_stats(y_true: np.ndarray, call_labels: np.ndarray) -> dict[str, Any]:
    """Compute a 3-way confusion table plus BOTH called-only and all-variant sens/spec.

    - 'called' sens/spec exclude indeterminate variants (always reported with call_rate!).
    - 'all' sens/spec count indeterminate as 'not called pathogenic' (for sensitivity)
      or 'not called benign' (for specificity), showing real-world rule firing rate.
    """
    y = np.asarray(y_true, dtype=bool)
    c = np.asarray(call_labels, dtype=object)
    n = int(len(y))
    n_pos = int(y.sum())
    n_neg = int(n - n_pos)

    tp = int((y & (c == "pathogenic_supporting")).sum())
    fn = int((y & (c == "benign_supporting")).sum())
    indet_pos = int((y & (c == "indeterminate")).sum())

    fp = int((~y & (c == "pathogenic_supporting")).sum())
    tn = int((~y & (c == "benign_supporting")).sum())
    indet_neg = int((~y & (c == "indeterminate")).sum())

    called_pos = tp + fn
    called_neg = tn + fp
    called_total = called_pos + called_neg

    sens_called = tp / called_pos if called_pos > 0 else float("nan")
    spec_called = tn / called_neg if called_neg > 0 else float("nan")
    sens_all = tp / n_pos if n_pos > 0 else float("nan")
    spec_all = tn / n_neg if n_neg > 0 else float("nan")
    call_rate = called_total / n if n > 0 else float("nan")

    return {
        "n": n,
        "n_abnormal": n_pos,
        "n_normal": n_neg,
        "TP": tp,
        "FN": fn,
        "indet_abnormal": indet_pos,
        "FP": fp,
        "TN": tn,
        "indet_normal": indet_neg,
        "called_n": called_total,
        "call_rate": call_rate,
        "sens_called": sens_called,
        "spec_called": spec_called,
        "sens_all": sens_all,
        "spec_all": spec_all,
    }


def region_only_oof_baseline(
    df: pd.DataFrame,
    target_col: str,
    block_width: int = 50,
) -> np.ndarray:
    """Out-of-fold region-only baseline grouped by contiguous residue blocks (Control C6).

    For each variant in residue block b, its predicted probability is the abnormal
    fraction among OTHER residue blocks (block != b) in the same region. This prevents
    neighbouring-residue leakage. If no other block exists in that region, it falls
    back to the global abnormal rate outside block b.
    """
    blocks = (df["pos_2015"].to_numpy() // block_width).astype(int)
    regions = df["region"].to_numpy()
    y = df[target_col].to_numpy(dtype=float)

    preds = np.empty(len(df), dtype=float)
    for b in np.unique(blocks):
        holdout = blocks == b
        train = ~holdout
        global_rate = float(y[train].mean())
        for idx in np.where(holdout)[0]:
            reg = regions[idx]
            reg_train = train & (regions == reg)
            if reg_train.any():
                preds[idx] = float(y[reg_train].mean())
            else:
                preds[idx] = global_rate
    return preds


def bootstrap_metrics(
    y_true: np.ndarray,
    z_scores: np.ndarray,
    pred_scores: np.ndarray,
    path_min: float | None,
    benign_max: float | None,
    n_boot: int,
    rng: np.random.Generator,
) -> dict[str, Any]:
    """Bootstrap 95% CIs (resampling variants with replacement)."""
    y = np.asarray(y_true, dtype=bool)
    z = np.asarray(z_scores, dtype=float)
    s = np.asarray(pred_scores, dtype=float)
    n = len(y)

    aucs = np.empty(n_boot, dtype=float)
    rhos = np.empty(n_boot, dtype=float)
    has_thr = path_min is not None and benign_max is not None
    if has_thr:
        calls = classify_supporting(s, path_min, benign_max)
        is_path = calls == "pathogenic_supporting"
        is_ben = calls == "benign_supporting"
        sens_c = np.empty(n_boot, dtype=float)
        spec_c = np.empty(n_boot, dtype=float)
        sens_a = np.empty(n_boot, dtype=float)
        spec_a = np.empty(n_boot, dtype=float)
        briers = np.empty(n_boot, dtype=float)

    for b in range(n_boot):
        idx = rng.integers(0, n, size=n)
        yb = y[idx]
        zb = z[idx]
        sb = s[idx]
        aucs[b] = roc_auc_mann_whitney(yb, sb)
        rhos[b] = spearman_corr(sb, zb)
        if has_thr:
            pb = is_path[idx]
            bb = is_ben[idx]
            tp = int((yb & pb).sum())
            fn = int((yb & bb).sum())
            tn = int((~yb & bb).sum())
            fp = int((~yb & pb).sum())
            n_pos = int(yb.sum())
            n_neg = n - n_pos
            sens_c[b] = tp / (tp + fn) if (tp + fn) > 0 else np.nan
            spec_c[b] = tn / (tn + fp) if (tn + fp) > 0 else np.nan
            sens_a[b] = tp / n_pos if n_pos > 0 else np.nan
            spec_a[b] = tn / n_neg if n_neg > 0 else np.nan
            briers[b] = float(np.mean((sb - yb.astype(float)) ** 2))

    def ci_bounds(arr: np.ndarray) -> tuple[float, float, int]:
        valid = arr[~np.isnan(arr)]
        if len(valid) == 0:
            return (float("nan"), float("nan"), 0)
        lo, hi = np.percentile(valid, [2.5, 97.5])
        return (float(lo), float(hi), int(len(valid)))

    auc_lo, auc_hi, auc_valid = ci_bounds(aucs)
    rho_lo, rho_hi, rho_valid = ci_bounds(rhos)
    out: dict[str, Any] = {
        "auc_ci_low": auc_lo,
        "auc_ci_high": auc_hi,
        "auc_valid_boots": auc_valid,
        "spearman_ci_low": rho_lo,
        "spearman_ci_high": rho_hi,
        "spearman_valid_boots": rho_valid,
    }
    if has_thr:
        out["sens_called_ci_low"], out["sens_called_ci_high"], _ = ci_bounds(sens_c)
        out["spec_called_ci_low"], out["spec_called_ci_high"], _ = ci_bounds(spec_c)
        out["sens_all_ci_low"], out["sens_all_ci_high"], _ = ci_bounds(sens_a)
        out["spec_all_ci_low"], out["spec_all_ci_high"], _ = ci_bounds(spec_a)
        out["brier_ci_low"], out["brier_ci_high"], _ = ci_bounds(briers)
    return out


def calibration_table(
    y_true: np.ndarray,
    scores: np.ndarray,
    bin_edges: list[float] | None = None,
) -> pd.DataFrame:
    """Compute binned calibration table (predicted score vs observed abnormal rate)."""
    if bin_edges is None:
        bin_edges = [0.0, 0.2, 0.4, 0.6, 0.8, 1.0]
    y = np.asarray(y_true, dtype=int)
    s = np.asarray(scores, dtype=float)
    rows = []
    for i in range(len(bin_edges) - 1):
        lo, hi = bin_edges[i], bin_edges[i + 1]
        if i == len(bin_edges) - 2:
            mask = (s >= lo) & (s <= hi)
        else:
            mask = (s >= lo) & (s < hi)
        n = int(mask.sum())
        k = int(y[mask].sum()) if n > 0 else 0
        obs = k / n if n > 0 else float("nan")
        ci_lo, ci_hi = wilson_ci(k, n)
        rows.append({
            "bin_label": f"[{lo:.1f}, {hi:.1f}{']' if i == len(bin_edges) - 2 else ')'}",
            "bin_low": lo,
            "bin_high": hi,
            "n": n,
            "n_abnormal": k,
            "mean_pred_score": float(s[mask].mean()) if n > 0 else float("nan"),
            "obs_abnormal_rate": obs,
            "wilson_ci_low": ci_lo,
            "wilson_ci_high": ci_hi,
        })
    return pd.DataFrame(rows)


def run_permutation_test(
    df: pd.DataFrame,
    predictor_col: str,
    target_col: str,
    z_col: str,
    path_min: float,
    benign_max: float,
    n_perm: int,
    seed: int,
) -> pd.DataFrame:
    """Permutation test: shuffle (Z, abnormal) labels globally across variants.

    For each region and each metric (AUC, Spearman rho, called sensitivity,
    called specificity), tests:
        H0: region_metric - rest_of_gene_metric == 0 under random label shuffling.

    IMPORTANT: This tests "difference beyond chance," NOT "difference explained
    by protein structure."
    """
    rng = np.random.default_rng(seed)
    y_obs = df[target_col].to_numpy(dtype=bool)
    z_obs = df[z_col].to_numpy(dtype=float)
    s = df[predictor_col].to_numpy(dtype=float)
    regions = df["region"].to_numpy()
    calls = classify_supporting(s, path_min, benign_max)
    is_path = calls == "pathogenic_supporting"
    is_ben = calls == "benign_supporting"

    # Precompute region masks and predictor ranks once per region (since s stays fixed).
    reg_info = {}
    for reg in REGION_ORDER:
        in_r = regions == reg
        out_r = ~in_r
        s_in = s[in_r]
        s_out = s[out_r]
        rs_in = rankdata(s_in, method="average")
        rs_out = rankdata(s_out, method="average")
        rs_in_c = rs_in - rs_in.mean()
        rs_out_c = rs_out - rs_out.mean()
        reg_info[reg] = {
            "in_r": in_r,
            "out_r": out_r,
            "n_reg": int(in_r.sum()),
            "rs_in": rs_in,
            "rs_out": rs_out,
            "rs_in_c": rs_in_c,
            "rs_out_c": rs_out_c,
            "s_in_ss": float(np.sum(rs_in_c * rs_in_c)),
            "s_out_ss": float(np.sum(rs_out_c * rs_out_c)),
            "p_in": is_path[in_r],
            "b_in": is_ben[in_r],
            "p_out": is_path[out_r],
            "b_out": is_ben[out_r],
        }

    def fast_auc(y_sub: np.ndarray, rs_sub: np.ndarray) -> float:
        n_pos = int(y_sub.sum())
        n_neg = int(len(y_sub) - n_pos)
        if n_pos == 0 or n_neg == 0:
            return float("nan")
        return (float(rs_sub[y_sub].sum()) - n_pos * (n_pos + 1) / 2.0) / (n_pos * n_neg)

    def fast_rho(rs_c: np.ndarray, s_ss: float, z_sub: np.ndarray) -> float:
        if len(z_sub) < 3 or s_ss == 0.0:
            return float("nan")
        # z_pcd_90 is continuous (no ties in shuffled slices), so argsort ranks match average ranks.
        rz = np.argsort(np.argsort(z_sub)).astype(float)
        rz_c = rz - rz.mean()
        z_ss = float(np.sum(rz_c * rz_c))
        if z_ss == 0.0:
            return float("nan")
        return float(np.sum(rs_c * rz_c) / np.sqrt(s_ss * z_ss))

    def compute_metric_diffs(y_vec: np.ndarray, z_vec: np.ndarray, exact_ties: bool = False) -> dict[str, dict[str, float]]:
        out: dict[str, dict[str, float]] = {}
        for reg in REGION_ORDER:
            ri = reg_info[reg]
            y_in = y_vec[ri["in_r"]]
            y_out = y_vec[ri["out_r"]]
            z_in = z_vec[ri["in_r"]]
            z_out = z_vec[ri["out_r"]]

            auc_in = fast_auc(y_in, ri["rs_in"])
            auc_out = fast_auc(y_out, ri["rs_out"])
            if exact_ties:
                rho_in = spearman_corr(s[ri["in_r"]], z_in)
                rho_out = spearman_corr(s[ri["out_r"]], z_out)
            else:
                rho_in = fast_rho(ri["rs_in_c"], ri["s_in_ss"], z_in)
                rho_out = fast_rho(ri["rs_out_c"], ri["s_out_ss"], z_out)

            tp_in = int((y_in & ri["p_in"]).sum())
            fn_in = int((y_in & ri["b_in"]).sum())
            tn_in = int((~y_in & ri["b_in"]).sum())
            fp_in = int((~y_in & ri["p_in"]).sum())

            tp_out = int((y_out & ri["p_out"]).sum())
            fn_out = int((y_out & ri["b_out"]).sum())
            tn_out = int((~y_out & ri["b_out"]).sum())
            fp_out = int((~y_out & ri["p_out"]).sum())

            sc_in = tp_in / (tp_in + fn_in) if (tp_in + fn_in) > 0 else float("nan")
            sc_out = tp_out / (tp_out + fn_out) if (tp_out + fn_out) > 0 else float("nan")
            sp_in = tn_in / (tn_in + fp_in) if (tn_in + fp_in) > 0 else float("nan")
            sp_out = tn_out / (tn_out + fp_out) if (tn_out + fp_out) > 0 else float("nan")

            out[reg] = {
                "auc": auc_in - auc_out,
                "spearman": rho_in - rho_out,
                "sens_called": sc_in - sc_out,
                "spec_called": sp_in - sp_out,
                "_val_auc": auc_in,
                "_val_spearman": rho_in,
                "_val_sens_called": sc_in,
                "_val_spec_called": sp_in,
                "_rest_auc": auc_out,
                "_rest_spearman": rho_out,
                "_rest_sens_called": sc_out,
                "_rest_spec_called": sp_out,
            }
        return out

    obs = compute_metric_diffs(y_obs, z_obs, exact_ties=True)
    # Verify continuous Z has no ties so argsort ranks are exact!
    has_z_ties = len(np.unique(z_obs)) < len(z_obs)
    metrics = ["auc", "spearman", "sens_called", "spec_called"]
    exceed_counts = {reg: {m: 0 for m in metrics} for reg in REGION_ORDER}
    valid_counts = {reg: {m: 0 for m in metrics} for reg in REGION_ORDER}

    n = len(df)
    for _ in range(n_perm):
        perm = rng.permutation(n)
        res = compute_metric_diffs(y_obs[perm], z_obs[perm], exact_ties=has_z_ties)
        for reg in REGION_ORDER:
            for m in metrics:
                ov = obs[reg][m]
                pv = res[reg][m]
                if not np.isnan(ov) and not np.isnan(pv):
                    valid_counts[reg][m] += 1
                    if abs(pv) >= abs(ov) - 1e-12:
                        exceed_counts[reg][m] += 1

    rows = []
    for reg in REGION_ORDER:
        n_reg = reg_info[reg]["n_reg"]
        for m in metrics:
            ov = obs[reg][m]
            v = valid_counts[reg][m]
            # Phipson-Smyth (+1) correction prevents impossible p = 0.0.
            pval = (exceed_counts[reg][m] + 1) / (v + 1) if v > 0 else float("nan")
            rows.append({
                "region": reg,
                "region_n": n_reg,
                "descriptive_only": n_reg < 30,
                "metric": m,
                "region_value": obs[reg][f"_val_{m}"],
                "rest_of_gene_value": obs[reg][f"_rest_{m}"],
                "obs_diff_region_minus_rest": ov,
                "valid_permutations": v,
                "perm_p_two_sided": pval,
                "interpretation_note": "Tests difference beyond random chance, NOT structural mechanism.",
            })
    return pd.DataFrame(rows)


def run_power_simulation(
    df: pd.DataFrame,
    predictor_col: str,
    target_col: str,
    path_min: float,
    benign_max: float,
    fractions: list[float],
    n_sim: int,
    seed: int,
) -> pd.DataFrame:
    """Subsample power simulation showing how sensitivity & specificity CI widths change.

    For fractions < 1.0: draws without replacement to mimic a smaller study.
    For fraction == 1.0: draws with replacement (bootstrap) to measure CI width at full N.
    """
    rng = np.random.default_rng(seed)
    n_total = len(df)
    y = df[target_col].to_numpy(dtype=bool)
    s = df[predictor_col].to_numpy(dtype=float)
    calls = classify_supporting(s, path_min, benign_max)
    is_path = calls == "pathogenic_supporting"
    is_ben = calls == "benign_supporting"
    regions = df["region"].to_numpy()

    rows = []
    for frac in fractions:
        sample_n = int(round(frac * n_total))
        replace = frac >= 1.0
        for reg in REGION_ORDER:
            sens_all_vals, spec_all_vals = [], []
            sens_c_vals, spec_c_vals = [], []
            sens_all_w, spec_all_w = [], []
            sens_c_w, spec_c_w = [], []
            reg_ns, pos_ns, neg_ns = [], [], []

            for _ in range(n_sim):
                idx = rng.choice(n_total, size=sample_n, replace=replace)
                in_r = regions[idx] == reg
                yr = y[idx][in_r]
                pr = is_path[idx][in_r]
                br = is_ben[idx][in_r]

                nr = int(len(yr))
                n_pos = int(yr.sum())
                n_neg = nr - n_pos
                tp = int((yr & pr).sum())
                fn = int((yr & br).sum())
                tn = int((~yr & br).sum())
                fp = int((~yr & pr).sum())

                reg_ns.append(nr)
                pos_ns.append(n_pos)
                neg_ns.append(n_neg)

                if n_pos > 0:
                    sens_all_vals.append(tp / n_pos)
                    lo, hi = wilson_ci(tp, n_pos)
                    sens_all_w.append(hi - lo)
                if n_neg > 0:
                    spec_all_vals.append(tn / n_neg)
                    lo, hi = wilson_ci(tn, n_neg)
                    spec_all_w.append(hi - lo)
                if (tp + fn) > 0:
                    sens_c_vals.append(tp / (tp + fn))
                    lo, hi = wilson_ci(tp, tp + fn)
                    sens_c_w.append(hi - lo)
                if (tn + fp) > 0:
                    spec_c_vals.append(tn / (tn + fp))
                    lo, hi = wilson_ci(tn, tn + fp)
                    spec_c_w.append(hi - lo)

            def emp_width(vals: list[float]) -> float:
                if len(vals) < 10:
                    return float("nan")
                lo, hi = np.percentile(vals, [2.5, 97.5])
                return float(hi - lo)

            rows.append({
                "fraction": frac,
                "total_subsample_n": sample_n,
                "region": reg,
                "mean_region_n": float(np.mean(reg_ns)),
                "mean_abnormal_n": float(np.mean(pos_ns)),
                "mean_normal_n": float(np.mean(neg_ns)),
                "sens_all_mean": float(np.mean(sens_all_vals)) if sens_all_vals else float("nan"),
                "sens_all_mean_wilson_width": float(np.mean(sens_all_w)) if sens_all_w else float("nan"),
                "sens_all_emp95_width": emp_width(sens_all_vals),
                "spec_all_mean": float(np.mean(spec_all_vals)) if spec_all_vals else float("nan"),
                "spec_all_mean_wilson_width": float(np.mean(spec_all_w)) if spec_all_w else float("nan"),
                "spec_all_emp95_width": emp_width(spec_all_vals),
                "sens_called_mean": float(np.mean(sens_c_vals)) if sens_c_vals else float("nan"),
                "sens_called_mean_wilson_width": float(np.mean(sens_c_w)) if sens_c_w else float("nan"),
                "spec_called_mean": float(np.mean(spec_c_vals)) if spec_c_vals else float("nan"),
                "spec_called_mean_wilson_width": float(np.mean(spec_c_w)) if spec_c_w else float("nan"),
            })
    return pd.DataFrame(rows)
