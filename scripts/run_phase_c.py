"""Phase C runner: complete reproducible benchmark, baselines, simulations, and plots.

Single-command reproduction from the repository root:
    python scripts/run_phase_c.py

Scope: Loss-of-function analysis relevant to Brugada syndrome only.
Cohort selection bias (Control C1): AUC and calibration do NOT transfer to
unselected clinical or population variants.
"""

from __future__ import annotations

import json
import sys
import time
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parent.parent
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from src.benchmark import (
    REGION_ORDER,
    add_hydropathy_delta,
    bootstrap_metrics,
    brier_score,
    calibration_table,
    classify_supporting,
    confusion_stats,
    region_only_oof_baseline,
    roc_auc_mann_whitney,
    run_permutation_test,
    run_power_simulation,
    spearman_corr,
)
from src.scn5a_parser import load_config

TABLES_DIR = REPO_ROOT / "results" / "tables"
FIGS_DIR = REPO_ROOT / "results" / "figures"
PROC_DIR = REPO_ROOT / "data" / "processed"
TABLES_DIR.mkdir(parents=True, exist_ok=True)
FIGS_DIR.mkdir(parents=True, exist_ok=True)

# Nice colorblind-safe palette for plots.
COLORS = {
    "alphamissense": "#1f77b4",
    "revel": "#d95f02",
    "hydropathy": "#7570b3",
    "region_only": "#666666",
    "pore_loop": "#1b9e77",
    "tm_non_pore": "#377eb8",
    "linker": "#e6ab02",
    "c_terminus": "#d95f02",
    "n_terminus": "#984ea3",
}


def evaluate_subset(
    sub_df: pd.DataFrame,
    splice_set: str,
    z_cutoff_name: str,
    target_col: str,
    model_name: str,
    score_col: str,
    path_min: float | None,
    benign_max: float | None,
    n_boot: int,
    min_n: int,
    rng: np.random.Generator,
    include_overall: bool = True,
) -> tuple[list[dict], list[dict]]:
    """Compute overall + per-region metrics and 3-way confusion tables."""
    metric_rows: list[dict] = []
    conf_rows: list[dict] = []

    scopes = (["overall"] if include_overall else []) + REGION_ORDER
    for scope in scopes:
        part = sub_df if scope == "overall" else sub_df.loc[sub_df["region"] == scope]
        y = part[target_col].to_numpy(dtype=bool)
        z = part["z_pcd_90"].to_numpy(dtype=float)
        s = part[score_col].to_numpy(dtype=float)
        n = int(len(part))
        n_pos = int(y.sum())
        n_neg = n - n_pos

        auc = roc_auc_mann_whitney(y, s)
        rho = spearman_corr(s, z)
        brier = brier_score(y, s) if (path_min is not None or model_name == "region_only_oof") else float("nan")
        boot = bootstrap_metrics(y, z, s, path_min, benign_max, n_boot, rng)

        row = {
            "splice_set": splice_set,
            "z_cutoff": z_cutoff_name,
            "model": model_name,
            "scope": scope,
            "n": n,
            "n_abnormal": n_pos,
            "n_normal": n_neg,
            "abnormal_rate": n_pos / n if n > 0 else float("nan"),
            "descriptive_only": (scope != "overall") and (n < min_n),
            "auc": auc,
            "auc_ci_low": boot["auc_ci_low"],
            "auc_ci_high": boot["auc_ci_high"],
            "auc_valid_boots": boot["auc_valid_boots"],
            "spearman_vs_z": rho,
            "spearman_ci_low": boot["spearman_ci_low"],
            "spearman_ci_high": boot["spearman_ci_high"],
            "brier_score": brier,
        }

        if path_min is not None and benign_max is not None:
            calls = classify_supporting(s, path_min, benign_max)
            cs = confusion_stats(y, calls)
            row.update({
                "call_rate": cs["call_rate"],
                "sens_called": cs["sens_called"],
                "sens_called_ci_low": boot["sens_called_ci_low"],
                "sens_called_ci_high": boot["sens_called_ci_high"],
                "spec_called": cs["spec_called"],
                "spec_called_ci_low": boot["spec_called_ci_low"],
                "spec_called_ci_high": boot["spec_called_ci_high"],
                "sens_all": cs["sens_all"],
                "sens_all_ci_low": boot["sens_all_ci_low"],
                "sens_all_ci_high": boot["sens_all_ci_high"],
                "spec_all": cs["spec_all"],
                "spec_all_ci_low": boot["spec_all_ci_low"],
                "spec_all_ci_high": boot["spec_all_ci_high"],
                "brier_ci_low": boot["brier_ci_low"],
                "brier_ci_high": boot["brier_ci_high"],
            })
            conf_rows.append({
                "splice_set": splice_set,
                "z_cutoff": z_cutoff_name,
                "model": model_name,
                "scope": scope,
                "descriptive_only": (scope != "overall") and (n < min_n),
                **cs,
            })
        metric_rows.append(row)

    return metric_rows, conf_rows


def build_revel_sensitivity_table(
    miss_df: pd.DataFrame,
    cfg: dict,
    rng: np.random.Generator,
) -> pd.DataFrame:
    """Compare S7 REVEL (primary) vs CDS-matched Zenodo v1.3 REVEL for the 4 audited mismatches."""
    audit_path = PROC_DIR / "phase_b_audit_report.json"
    with open(audit_path, "r", encoding="utf-8") as handle:
        audit = json.load(handle)

    patches = {r["hgvsp_2015"]: r["zenodo_revel_v13"] for r in audit["extended_revel_mismatches"]}
    patched_df = miss_df.copy()
    patched_df["revel_zenodo_patched"] = patched_df["revel_score"]
    for hgvsp, new_val in patches.items():
        patched_df.loc[patched_df["hgvsp_2015"] == hgvsp, "revel_zenodo_patched"] = new_val

    rv_thr = cfg["predictor_thresholds"]["revel"]
    rows = []
    for scope in ["overall", "tm_non_pore", "linker", "c_terminus"]:
        part = patched_df if scope == "overall" else patched_df.loc[patched_df["region"] == scope]
        y = part["abnormal_z2"].to_numpy(dtype=bool)
        z = part["z_pcd_90"].to_numpy(dtype=float)

        s_old = part["revel_score"].to_numpy(dtype=float)
        s_new = part["revel_zenodo_patched"].to_numpy(dtype=float)
        cs_old = confusion_stats(y, classify_supporting(s_old, rv_thr["pathogenic_min"], rv_thr["benign_max"]))
        cs_new = confusion_stats(y, classify_supporting(s_new, rv_thr["pathogenic_min"], rv_thr["benign_max"]))
        auc_old = roc_auc_mann_whitney(y, s_old)
        auc_new = roc_auc_mann_whitney(y, s_new)
        rho_old = spearman_corr(s_old, z)
        rho_new = spearman_corr(s_new, z)

        rows.append({
            "scope": scope,
            "n": len(part),
            "auc_s7_primary": auc_old,
            "auc_zenodo_4_patched": auc_new,
            "auc_diff": auc_new - auc_old,
            "spearman_s7_primary": rho_old,
            "spearman_zenodo_4_patched": rho_new,
            "spearman_diff": rho_new - rho_old,
            "TN_s7": cs_old["TN"],
            "TN_zenodo_4_patched": cs_new["TN"],
            "TP_s7": cs_old["TP"],
            "TP_zenodo_4_patched": cs_new["TP"],
            "FN_s7": cs_old["FN"],
            "FN_zenodo_4_patched": cs_new["FN"],
            "FP_s7": cs_old["FP"],
            "FP_zenodo_4_patched": cs_new["FP"],
            "indet_normal_s7": cs_old["indet_normal"],
            "indet_normal_zenodo_4_patched": cs_new["indet_normal"],
            "spec_called_s7": cs_old["spec_called"],
            "spec_called_zenodo_4_patched": cs_new["spec_called"],
            "spec_all_s7": cs_old["spec_all"],
            "spec_all_zenodo_4_patched": cs_new["spec_all"],
            "note": "4 audited mismatches patched; 86 non-gnomAD missense variants remain unaudited.",
        })
    return pd.DataFrame(rows)


def plot_regional_auc_forest(metrics_df: pd.DataFrame) -> None:
    """Forest plot of AUC with 95% bootstrap CIs (Z <= -2, all vs non-splice)."""
    fig, axes = plt.subplots(1, 2, figsize=(13, 5.8), sharey=True)
    scopes = ["overall"] + REGION_ORDER
    nice_names = {
        "overall": "Overall (cohort)",
        "pore_loop": "Pore loops",
        "tm_non_pore": "TM non-pore",
        "linker": "Linkers",
        "c_terminus": "C-terminus*",
        "n_terminus": "N-terminus*",
    }
    am_all = metrics_df.loc[(metrics_df["model"] == "alphamissense") & (metrics_df["z_cutoff"] == "Z<=-2") & (metrics_df["splice_set"] == "all_missense")].set_index("scope")
    am_nos = metrics_df.loc[(metrics_df["model"] == "alphamissense") & (metrics_df["z_cutoff"] == "Z<=-2") & (metrics_df["splice_set"] == "no_splice_flagged")].set_index("scope")
    y_labels = [
        f"{nice_names[s]} (n={int(am_all.loc[s, 'n'])} / {int(am_nos.loc[s, 'n'])})"
        for s in scopes
    ]
    model_specs = [
        ("alphamissense", "AlphaMissense", +0.20),
        ("revel_s7", "REVEL (S7 primary)", 0.0),
        ("hydropathy_delta", "|ΔH| Kyte-Doolittle", -0.20),
    ]

    for ax, splice_set, title in zip(
        axes,
        ["all_missense", "no_splice_flagged"],
        ["All missense (n=243)", "Excluding SpliceAI > 0.2 (n=215)"],
    ):
        sub = metrics_df.loc[(metrics_df["splice_set"] == splice_set) & (metrics_df["z_cutoff"] == "Z<=-2")]
        ax.axvline(0.5, color="#888888", linestyle="--", linewidth=1, label="Random (0.50)")
        for model_key, label, offset in model_specs:
            color = COLORS["alphamissense"] if "alpha" in model_key else (COLORS["revel"] if "revel" in model_key else COLORS["hydropathy"])
            xs, xerr_l, xerr_h, ys = [], [], [], []
            for i, scope in enumerate(scopes):
                row = sub.loc[(sub["model"] == model_key) & (sub["scope"] == scope)]
                if len(row) == 0 or pd.isna(row.iloc[0]["auc"]):
                    continue
                r = row.iloc[0]
                xs.append(r["auc"])
                xerr_l.append(r["auc"] - r["auc_ci_low"])
                xerr_h.append(r["auc_ci_high"] - r["auc"])
                ys.append(i + offset)
            ax.errorbar(xs, ys, xerr=[xerr_l, xerr_h], fmt="o", color=color, capsize=3, markersize=5.5, label=label)

        # Region-only OOF baseline point at Overall only (within-region is constant).
        reg_row = sub.loc[(sub["model"] == "region_only_oof") & (sub["scope"] == "overall")]
        if len(reg_row):
            rr = reg_row.iloc[0]
            ax.errorbar(
                [rr["auc"]], [-0.36],
                xerr=[[rr["auc"] - rr["auc_ci_low"]], [rr["auc_ci_high"] - rr["auc"]]],
                fmt="s", color=COLORS["region_only"], capsize=3, markersize=5, label="Region-only OOF (overall)",
            )

        ax.set_yticks(range(len(scopes)))
        ax.set_yticklabels(y_labels)
        ax.invert_yaxis()
        ax.set_xlim(0.0, 1.05)
        ax.set_xlabel("ROC-AUC (95% bootstrap CI)")
        ax.set_title(title, fontsize=11, fontweight="bold")
        ax.grid(axis="x", alpha=0.3)

    axes[0].legend(loc="lower left", fontsize=8, framealpha=0.9)
    fig.suptitle(
        "SCN5A Missense Predictor ROC-AUC by Region (Z <= -2)\n"
        "*n < 30: descriptive only | Brugada patient cohort: AUC does NOT transfer to unselected variants",
        fontsize=11,
        fontweight="bold",
    )
    plt.tight_layout(rect=[0, 0, 1, 0.92])
    fig.savefig(FIGS_DIR / "regional_auc_forest.png", dpi=160)
    plt.close(fig)


def plot_calibration(cal_df: pd.DataFrame) -> None:
    """Calibration reliability curves (Z <= -2, all vs non-splice)."""
    fig, axes = plt.subplots(1, 2, figsize=(12, 5.2), sharey=True)
    for ax, splice_set, title in zip(
        axes,
        ["all_missense", "no_splice_flagged"],
        ["All missense (n=243)", "Excluding SpliceAI > 0.2 (n=215)"],
    ):
        ax.plot([0, 1], [0, 1], "--", color="#777777", linewidth=1, label="Perfect calibration")
        for model_key, label, color in [
            ("alphamissense", "AlphaMissense", COLORS["alphamissense"]),
            ("revel_s7", "REVEL (S7 primary)", COLORS["revel"]),
        ]:
            sub = cal_df.loc[(cal_df["splice_set"] == splice_set) & (cal_df["model"] == model_key) & (cal_df["n"] > 0)]
            yerr_l = sub["obs_abnormal_rate"] - sub["wilson_ci_low"]
            yerr_h = sub["wilson_ci_high"] - sub["obs_abnormal_rate"]
            ax.errorbar(
                sub["mean_pred_score"],
                sub["obs_abnormal_rate"],
                yerr=[yerr_l, yerr_h],
                fmt="-o",
                color=color,
                capsize=3,
                linewidth=1.8,
                label=label,
            )
            for _, r in sub.iterrows():
                ax.annotate(
                    f"n={int(r['n'])}",
                    (r["mean_pred_score"], r["obs_abnormal_rate"]),
                    textcoords="offset points",
                    xytext=(0, 7 if model_key == "alphamissense" else -13),
                    ha="center",
                    fontsize=7,
                    color=color,
                )
        ax.set_xlim(-0.02, 1.02)
        ax.set_ylim(-0.02, 1.05)
        ax.set_xlabel("Mean predictor score in bin")
        ax.set_title(title, fontsize=11, fontweight="bold")
        ax.grid(alpha=0.3)
    axes[0].set_ylabel("Observed abnormal rate (Z <= -2, Wilson 95% CI)")
    axes[0].legend(loc="upper left", fontsize=8.5)
    fig.suptitle(
        "Calibration on SCN5A Brugada Cohort (Z <= -2)\n"
        "Scores are NOT calibrated for a Brugada-enriched patient cohort (selection bias)",
        fontsize=11,
        fontweight="bold",
    )
    plt.tight_layout(rect=[0, 0, 1, 0.92])
    fig.savefig(FIGS_DIR / "calibration_plots.png", dpi=160)
    plt.close(fig)


def plot_power_simulation(power_df: pd.DataFrame) -> None:
    """Plot mean Wilson 95% CI width vs subsample fraction for both predictors."""
    fig, axes = plt.subplots(2, 2, figsize=(12.5, 8.5), sharex=True, sharey=True)
    panels = [
        (axes[0, 0], "alphamissense", "sens_all_mean_wilson_width", "AlphaMissense — Sensitivity (all abn.)"),
        (axes[0, 1], "alphamissense", "spec_all_mean_wilson_width", "AlphaMissense — Specificity (all norm.)"),
        (axes[1, 0], "revel_s7", "sens_all_mean_wilson_width", "REVEL (S7) — Sensitivity (all abn.)"),
        (axes[1, 1], "revel_s7", "spec_all_mean_wilson_width", "REVEL (S7) — Specificity (all norm.)"),
    ]
    sub_all = power_df.loc[power_df["splice_set"] == "all_missense"]
    for ax, model_key, col, title in panels:
        ax.axhline(0.30, color="#444444", linestyle="--", linewidth=1, label="Width = 0.30 (±15%)")
        for reg in REGION_ORDER:
            s = sub_all.loc[(sub_all["model"] == model_key) & (sub_all["region"] == reg)].sort_values("fraction")
            ax.plot(
                s["fraction"] * 100,
                s[col],
                "-o",
                color=COLORS[reg],
                linewidth=1.8,
                markersize=5,
                label=reg,
            )
        ax.set_title(title, fontsize=10.5, fontweight="bold")
        ax.set_xticks([25, 50, 75, 100])
        ax.set_ylim(0.0, 1.0)
        ax.grid(alpha=0.3)

    axes[1, 0].set_xlabel("Subsample fraction of 243 missense variants (%)")
    axes[1, 1].set_xlabel("Subsample fraction of 243 missense variants (%)")
    axes[0, 0].set_ylabel("Mean Wilson 95% CI width")
    axes[1, 0].set_ylabel("Mean Wilson 95% CI width")
    axes[0, 0].legend(loc="upper right", fontsize=8, framealpha=0.9)
    fig.suptitle(
        "Power Simulation: 95% CI Width vs Subsample Size (500 draws, seed=42)\n"
        "Lower is more precise; widths above 0.30 mean the region is too small for tight claims",
        fontsize=11,
        fontweight="bold",
    )
    plt.tight_layout(rect=[0, 0, 1, 0.93])
    fig.savefig(FIGS_DIR / "power_simulation_ci_width.png", dpi=160)
    plt.close(fig)


def plot_regional_error_breakdown(conf_df: pd.DataFrame) -> None:
    """Stacked bar chart showing TP, Indet(abn), FN, TN, Indet(norm), FP counts per region."""
    fig, axes = plt.subplots(1, 2, figsize=(13, 5.2), sharey=True)
    parts = [
        ("TP", "TP (abn called path)", "#1b9e77"),
        ("indet_abnormal", "Indet (abn)", "#a6d854"),
        ("FN", "FN (abn called ben)", "#d73027"),
        ("TN", "TN (norm called ben)", "#377eb8"),
        ("indet_normal", "Indet (norm)", "#bdbdbd"),
        ("FP", "FP (norm called path)", "#fc8d59"),
    ]
    for ax, model_key, title in zip(
        axes,
        ["alphamissense", "revel_s7"],
        ["AlphaMissense (all missense, Z <= -2)", "REVEL S7 primary (all missense, Z <= -2)"],
    ):
        sub = conf_df.loc[
            (conf_df["splice_set"] == "all_missense")
            & (conf_df["z_cutoff"] == "Z<=-2")
            & (conf_df["model"] == model_key)
        ].set_index("scope").loc[REGION_ORDER]
        bottoms = np.zeros(len(REGION_ORDER))
        x = np.arange(len(REGION_ORDER))
        for col, label, color in parts:
            vals = sub[col].to_numpy(dtype=float)
            ax.bar(x, vals, bottom=bottoms, color=color, label=label, width=0.68)
            bottoms += vals
        ax.set_xticks(x)
        ax.set_xticklabels(["pore_loop\n(92)", "tm_non_pore\n(85)", "linker\n(36)", "c_term*\n(18)", "n_term*\n(12)"])
        ax.set_title(title, fontsize=10.5, fontweight="bold")
        ax.grid(axis="y", alpha=0.25)

    axes[0].set_ylabel("Number of missense variants")
    axes[0].legend(loc="upper right", fontsize=8)
    fig.suptitle(
        "Supporting-Threshold Classification Outcomes by Region (*n < 30: descriptive only)\n"
        "AM: >=0.792 path / <=0.169 ben | REVEL: >=0.644 path / <=0.29 ben",
        fontsize=11,
        fontweight="bold",
    )
    plt.tight_layout(rect=[0, 0, 1, 0.92])
    fig.savefig(FIGS_DIR / "regional_error_breakdown.png", dpi=160)
    plt.close(fig)


def main() -> None:
    t0 = time.time()
    cfg = load_config(REPO_ROOT / "config.yaml")
    seed = int(cfg["stats"]["random_seed"])
    n_boot = int(cfg["stats"]["bootstrap_iterations"])
    n_perm = int(cfg["stats"]["permutation_iterations"])
    n_power = int(cfg["stats"]["power_sim_iterations"])
    fracs = [float(x) for x in cfg["stats"]["power_sim_fractions"]]
    block_w = int(cfg["stats"]["baseline_block_width_aa"])
    min_n = int(cfg["stats"]["min_region_n_for_inference"])

    rng = np.random.default_rng(seed)

    df = pd.read_csv(cfg["paths"]["tidy_csv"])
    miss = df.loc[df["has_alphamissense"] & df["has_revel"]].copy().reset_index(drop=True)
    miss = add_hydropathy_delta(miss)
    assert len(miss) == 243, f"Expected 243 scored missense variants, got {len(miss)}"

    am_thr = cfg["predictor_thresholds"]["alphamissense"]
    rv_thr = cfg["predictor_thresholds"]["revel"]

    splice_sets = [
        ("all_missense", miss),
        ("no_splice_flagged", miss.loc[~miss["splice_flagged"]].copy().reset_index(drop=True)),
    ]
    z_cutoffs = [
        ("Z<=-2", "abnormal_z2"),
        ("Z<=-3", "abnormal_z3"),
        ("Z<=-4", "abnormal_z4"),
    ]

    all_metrics: list[dict] = []
    all_conf: list[dict] = []
    all_cal: list[pd.DataFrame] = []
    all_perm: list[pd.DataFrame] = []
    all_power: list[pd.DataFrame] = []

    print("=== PHASE C: BENCHMARK, BASELINES, PERMUTATIONS & POWER SIM ===", flush=True)
    print(f"Seed={seed} | bootstrap={n_boot} | permutations={n_perm} | power_sim={n_power}", flush=True)
    print("Cohort bias warning (C1): BrS-enriched cohort; AUC/calibration do NOT transfer to unselected variants.", flush=True)

    for splice_name, sub_df in splice_sets:
        print(f"\n--- Running splice_set={splice_name} (n={len(sub_df)}) ---", flush=True)
        for z_name, target_col in z_cutoffs:
            # Out-of-fold region-only baseline (grouped by 50-aa residue block, Control C6).
            sub_work = sub_df.copy()
            sub_work["region_only_oof"] = region_only_oof_baseline(sub_work, target_col, block_width=block_w)

            m_am, c_am = evaluate_subset(
                sub_work, splice_name, z_name, target_col, "alphamissense", "alphamissense_score",
                am_thr["pathogenic_min"], am_thr["benign_max"], n_boot, min_n, rng,
            )
            m_rv, c_rv = evaluate_subset(
                sub_work, splice_name, z_name, target_col, "revel_s7", "revel_score",
                rv_thr["pathogenic_min"], rv_thr["benign_max"], n_boot, min_n, rng,
            )
            m_hd, _ = evaluate_subset(
                sub_work, splice_name, z_name, target_col, "hydropathy_delta", "delta_hydropathy_abs",
                None, None, n_boot, min_n, rng,
            )
            m_ro, _ = evaluate_subset(
                sub_work, splice_name, z_name, target_col, "region_only_oof", "region_only_oof",
                None, None, n_boot, min_n, rng, include_overall=True,
            )
            # Keep only 'overall' for region_only_oof because inside one region its score is ~constant.
            m_ro = [r for r in m_ro if r["scope"] == "overall"]

            all_metrics.extend(m_am + m_rv + m_hd + m_ro)
            all_conf.extend(c_am + c_rv)

        # Calibration tables (primary cutoff Z <= -2).
        for model_key, col in [("alphamissense", "alphamissense_score"), ("revel_s7", "revel_score")]:
            ct = calibration_table(sub_df["abnormal_z2"].to_numpy(), sub_df[col].to_numpy())
            ct.insert(0, "model", model_key)
            ct.insert(0, "splice_set", splice_name)
            all_cal.append(ct)

        # Permutation tests (primary cutoff Z <= -2).
        for idx, (model_key, col, thr) in enumerate([
            ("alphamissense", "alphamissense_score", am_thr),
            ("revel_s7", "revel_score", rv_thr),
        ]):
            print(f"  running {n_perm} permutations: {splice_name} / {model_key} ...", flush=True)
            pt = run_permutation_test(
                sub_df, col, "abnormal_z2", "z_pcd_90",
                thr["pathogenic_min"], thr["benign_max"],
                n_perm=n_perm, seed=seed + 100 * idx + (1 if splice_name == "no_splice_flagged" else 0),
            )
            pt.insert(0, "model", model_key)
            pt.insert(0, "splice_set", splice_name)
            all_perm.append(pt)

        # Power simulation (primary cutoff Z <= -2).
        for idx, (model_key, col, thr) in enumerate([
            ("alphamissense", "alphamissense_score", am_thr),
            ("revel_s7", "revel_score", rv_thr),
        ]):
            pw = run_power_simulation(
                sub_df, col, "abnormal_z2",
                thr["pathogenic_min"], thr["benign_max"],
                fractions=fracs, n_sim=n_power,
                seed=seed + 1000 + 100 * idx + (1 if splice_name == "no_splice_flagged" else 0),
            )
            pw.insert(0, "model", model_key)
            pw.insert(0, "splice_set", splice_name)
            all_power.append(pw)

    metrics_df = pd.DataFrame(all_metrics)
    conf_df = pd.DataFrame(all_conf)
    cal_df = pd.concat(all_cal, ignore_index=True)
    perm_df = pd.concat(all_perm, ignore_index=True)
    power_df = pd.concat(all_power, ignore_index=True)
    sens_df = build_revel_sensitivity_table(miss, cfg, rng)

    # Save CSV outputs.
    metrics_df.to_csv(TABLES_DIR / "benchmark_metrics.csv", index=False)
    conf_df.to_csv(TABLES_DIR / "confusion_tables.csv", index=False)
    cal_df.to_csv(TABLES_DIR / "calibration_bins.csv", index=False)
    perm_df.to_csv(TABLES_DIR / "permutation_tests.csv", index=False)
    power_df.to_csv(TABLES_DIR / "power_simulation.csv", index=False)
    sens_df.to_csv(TABLES_DIR / "revel_s7_vs_zenodo_sensitivity.csv", index=False)

    # Generate figures.
    plot_regional_auc_forest(metrics_df)
    plot_calibration(cal_df)
    plot_power_simulation(power_df)
    plot_regional_error_breakdown(conf_df)

    # Print key human-readable tables.
    print("\n=== KEY RESULTS: Z <= -2 (ALL MISSENSE, n=243) ===")
    k1 = metrics_df.loc[(metrics_df["splice_set"] == "all_missense") & (metrics_df["z_cutoff"] == "Z<=-2")]
    cols_show = ["model", "scope", "n", "n_abnormal", "auc", "auc_ci_low", "auc_ci_high", "spearman_vs_z", "call_rate", "sens_called", "spec_called", "descriptive_only"]
    print(k1[cols_show].to_string(index=False))

    print("\n=== REVEL SENSITIVITY CHECK: S7 PRIMARY vs 4 ZENODO v1.3 MISMATCHES PATCHED ===")
    print(sens_df[["scope", "n", "auc_s7_primary", "auc_zenodo_4_patched", "TN_s7", "TN_zenodo_4_patched", "indet_normal_s7", "indet_normal_zenodo_4_patched", "spec_called_s7", "spec_called_zenodo_4_patched"]].to_string(index=False))

    print("\n=== PERMUTATION P-VALUES (Z <= -2, ALL MISSENSE, region - rest) ===")
    p_show = perm_df.loc[perm_df["splice_set"] == "all_missense", ["model", "region", "region_n", "metric", "region_value", "rest_of_gene_value", "obs_diff_region_minus_rest", "perm_p_two_sided"]]
    print(p_show.to_string(index=False))

    print("\n=== POWER SIMULATION SUMMARY AT 100% SUBSAMPLE (Z <= -2, ALL MISSENSE) ===")
    pw_show = power_df.loc[
        (power_df["splice_set"] == "all_missense") & (power_df["fraction"] == 1.0),
        ["model", "region", "mean_region_n", "mean_abnormal_n", "mean_normal_n", "sens_all_mean_wilson_width", "spec_all_mean_wilson_width"],
    ]
    print(pw_show.to_string(index=False))

    summary = {
        "runtime_seconds": round(time.time() - t0, 2),
        "seed": seed,
        "bootstrap_iterations": n_boot,
        "permutation_iterations": n_perm,
        "power_sim_iterations": n_power,
        "n_all_missense": int(len(miss)),
        "n_no_splice_flagged": int((~miss["splice_flagged"]).sum()),
        "n_splice_flagged_missense": int(miss["splice_flagged"].sum()),
        "revel_primary_source": "S7 Excel (per user approval; sensitivity check patches 4 audited mismatches; 86 non-gnomAD missense unaudited)",
        "tables_written": sorted([p.name for p in TABLES_DIR.glob("*.csv")]),
        "figures_written": sorted([p.name for p in FIGS_DIR.glob("*.png")]),
    }
    with open(PROC_DIR / "phase_c_summary.json", "w", encoding="utf-8") as handle:
        json.dump(summary, handle, indent=2)
    print(f"\nCompleted Phase C in {summary['runtime_seconds']}s.")


if __name__ == "__main__":
    main()
