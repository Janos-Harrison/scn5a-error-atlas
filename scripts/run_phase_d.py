"""Phase D runner: structural feature extraction, numbering checks, and error analysis.

Run from the repository root:
    python scripts/run_phase_d.py
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu, spearmanr

REPO_ROOT = Path(__file__).resolve().parent.parent
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from src.benchmark import REGION_ORDER, classify_supporting
from src.scn5a_parser import load_config
from src.structure_features import load_chain_features, pos_2015_to_2016

STRUCT_DIR = REPO_ROOT / "data" / "raw" / "structures"
PROC_DIR = REPO_ROOT / "data" / "processed"
TABLES_DIR = REPO_ROOT / "results" / "tables"
FIGS_DIR = REPO_ROOT / "results" / "figures"
TABLES_DIR.mkdir(parents=True, exist_ok=True)
FIGS_DIR.mkdir(parents=True, exist_ok=True)


def mann_whitney_summary(a: np.ndarray, b: np.ndarray) -> dict[str, float]:
    """Plain Mann-Whitney U summary comparing group a vs group b."""
    a = np.asarray(a, dtype=float)
    b = np.asarray(b, dtype=float)
    a = a[~np.isnan(a)]
    b = b[~np.isnan(b)]
    if len(a) < 2 or len(b) < 2:
        return {"n_a": len(a), "n_b": len(b), "median_a": float("nan"), "median_b": float("nan"), "p_value": float("nan")}
    stat = mannwhitneyu(a, b, alternative="two-sided")
    return {
        "n_a": int(len(a)),
        "n_b": int(len(b)),
        "median_a": float(np.median(a)),
        "median_b": float(np.median(b)),
        "p_value": float(stat.pvalue),
    }


def make_plots(df: pd.DataFrame) -> None:
    """Create 3 clear Phase D diagnostic plots."""
    miss = df.loc[df["has_alphamissense"] & df["has_revel"]].copy()

    # 1. Coverage by region (resolved in 8VYJ vs missing in 8VYJ).
    fig, ax = plt.subplots(figsize=(8.8, 4.6))
    cov = miss.groupby("region")["in_8vyj"].agg(["sum", "count"]).loc[REGION_ORDER]
    x = np.arange(len(REGION_ORDER))
    resolved = cov["sum"].to_numpy()
    missing = (cov["count"] - cov["sum"]).to_numpy()
    ax.bar(x, resolved, color="#1b9e77", label="Resolved in 8VYJ cryo-EM")
    ax.bar(x, missing, bottom=resolved, color="#d95f02", alpha=0.85, label="Missing in 8VYJ (in AlphaFold only)")
    for i, (r, m) in enumerate(zip(resolved, missing)):
        ax.text(i, r + m + 1.5, f"{r}/{r+m}", ha="center", fontsize=9, fontweight="bold")
    ax.set_xticks(x)
    ax.set_xticklabels(["pore_loop", "tm_non_pore", "linker", "c_terminus*", "n_terminus*"])
    ax.set_ylabel("Number of missense variants")
    ax.set_title("8VYJ Cryo-EM Structural Coverage by SCN5A Region (Missense, n=243)\n*n < 30: descriptive only | AlphaFold covers 243/243", fontweight="bold")
    ax.legend(loc="upper right")
    ax.grid(axis="y", alpha=0.25)
    plt.tight_layout()
    fig.savefig(FIGS_DIR / "phase_d_8vyj_coverage.png", dpi=160)
    plt.close(fig)

    # 2. Structural features vs AlphaMissense outcome (TP, FN, TN, FP, Indet) on normal vs abnormal variants.
    fig, axes = plt.subplots(1, 3, figsize=(14.5, 4.8))
    groups = ["TP", "Indet(abn)", "FN", "TN", "Indet(norm)", "FP"]
    g_colors = ["#1b9e77", "#a6d854", "#d73027", "#377eb8", "#bdbdbd", "#fc8d59"]
    feats = [
        ("af_plddt", "AlphaFold pLDDT (all n=243)"),
        ("cryo_rsa", "8VYJ Relative SASA* (resolved n)"),
        ("cryo_dist_deka_min_A", "8VYJ Min dist to DEKA filter (Å)"),
    ]
    for ax, (col, title) in zip(axes, feats):
        data = [miss.loc[miss["am_outcome"] == g, col].dropna().to_numpy() for g in groups]
        bp = ax.boxplot(data, tick_labels=groups, patch_artist=True, showfliers=True)
        for patch, color in zip(bp["boxes"], g_colors):
            patch.set_facecolor(color)
            patch.set_alpha(0.8)
        ax.set_title(title, fontsize=10, fontweight="bold")
        ax.tick_params(axis="x", rotation=25, labelsize=8.5)
        ax.grid(axis="y", alpha=0.25)
    fig.suptitle(
        "Structural Features by AlphaMissense Classification Outcome (Z <= -2)\n"
        "*SASA computed on monomer Chain A without lipid bilayer/beta subunits",
        fontsize=11,
        fontweight="bold",
    )
    plt.tight_layout(rect=[0, 0, 1, 0.90])
    fig.savefig(FIGS_DIR / "phase_d_features_vs_am_errors.png", dpi=160)
    plt.close(fig)

    # 3. Scatter: AlphaFold pLDDT vs AlphaMissense score colored by Z <= -2 (with tm_non_pore FP highlighted!).
    fig, axes = plt.subplots(1, 2, figsize=(12.8, 5.2), sharey=True)
    for ax, col, xlabel, title in [
        (axes[0], "af_plddt", "AlphaFold pLDDT (0–100)", "pLDDT vs AlphaMissense Score"),
        (axes[1], "cryo_dist_deka_min_A", "8VYJ Min distance to DEKA filter (Å)", "Distance to DEKA vs AlphaMissense Score"),
    ]:
        norm = miss.loc[~miss["abnormal_z2"]]
        abn = miss.loc[miss["abnormal_z2"]]
        ax.scatter(norm[col], norm["alphamissense_score"], c="#377eb8", alpha=0.65, s=28, label="Normal (Z > -2)")
        ax.scatter(abn[col], abn["alphamissense_score"], c="#d73027", alpha=0.65, s=28, label="Abnormal (Z <= -2)")
        # Outline tm_non_pore AlphaMissense false positives.
        tm_fp = miss.loc[(miss["region"] == "tm_non_pore") & (miss["am_outcome"] == "FP")]
        ax.scatter(tm_fp[col], tm_fp["alphamissense_score"], facecolors="none", edgecolors="black", s=70, linewidths=1.3, label="TM non-pore AM FP (n=23)")
        ax.axhline(0.792, color="#d73027", linestyle="--", linewidth=0.9, alpha=0.7)
        ax.axhline(0.169, color="#377eb8", linestyle="--", linewidth=0.9, alpha=0.7)
        ax.set_xlabel(xlabel)
        ax.set_title(title, fontsize=10.5, fontweight="bold")
        ax.grid(alpha=0.25)
    axes[0].set_ylabel("AlphaMissense score")
    axes[0].legend(loc="lower left", fontsize=8, framealpha=0.9)
    fig.suptitle(
        "Where Do TM Non-Pore AlphaMissense False Positives Sit Structurally?\n"
        "Dashed lines: supporting thresholds (0.792 path / 0.169 ben) | Brugada patient cohort",
        fontsize=11,
        fontweight="bold",
    )
    plt.tight_layout(rect=[0, 0, 1, 0.91])
    fig.savefig(FIGS_DIR / "phase_d_tm_fp_structure_scatter.png", dpi=160)
    plt.close(fig)


def main() -> None:
    cfg = load_config(REPO_ROOT / "config.yaml")
    df = pd.read_csv(cfg["paths"]["tidy_csv"])

    print("=== PHASE D: 3D STRUCTURE ANALYSIS (8VYJ + ALPHAFOLD Q14524) ===")
    print("Computing Biopython Shrake-Rupley SASA, RSA, pLDDT, and DEKA distances ...")
    cryo_df, cryo_sum = load_chain_features(STRUCT_DIR / "8VYJ.cif", "8VYJ", chain_id="A", is_alphafold=False)
    af_df, af_sum = load_chain_features(STRUCT_DIR / "AF-Q14524-F1.cif", "AF-Q14524-F1", chain_id="A", is_alphafold=True)

    print(f"8VYJ resolved: {cryo_sum['resolved_count']}/2016 | missing: {cryo_sum['missing_count_of_2016']} | HET/non-std in chain A: {cryo_sum['non_standard_or_het_residues_in_chain']}")
    print(f"8VYJ DEKA check: {cryo_sum['deka_verification']}")
    print(f"AF   resolved: {af_sum['resolved_count']}/2016 | DEKA check: {af_sum['deka_verification']}")

    # Derive canonical 2016 residue coordinate from MANE Select pos_2015 (NOT from S1's typo-prone hgvsp_2016 column!).
    df["pos_2016_calc"] = df["pos_2015"].apply(pos_2015_to_2016)

    # Merge features from 8VYJ and AlphaFold on pos_2016_calc.
    cryo_ren = cryo_df.rename(columns={
        "aa1": "cryo_aa1", "aa3": "cryo_aa3",
        "sasa_A2": "cryo_sasa_A2", "rsa": "cryo_rsa",
        "dist_deka_centroid_A": "cryo_dist_deka_centroid_A",
        "dist_deka_min_A": "cryo_dist_deka_min_A",
        "bfactor": "cryo_bfactor",
    }).drop(columns=["plddt"])

    af_ren = af_df.rename(columns={
        "aa1": "af_aa1", "aa3": "af_aa3",
        "sasa_A2": "af_sasa_A2", "rsa": "af_rsa",
        "dist_deka_centroid_A": "af_dist_deka_centroid_A",
        "dist_deka_min_A": "af_dist_deka_min_A",
        "plddt": "af_plddt",
    }).drop(columns=["bfactor"])

    merged = (
        df.merge(cryo_ren, left_on="pos_2016_calc", right_on="pos_2016", how="left")
        .drop(columns=["pos_2016"])
        .merge(af_ren, left_on="pos_2016_calc", right_on="pos_2016", how="left")
        .drop(columns=["pos_2016"])
    )
    merged["in_8vyj"] = merged["cryo_aa1"].notna()
    merged["in_af"] = merged["af_aa1"].notna()

    # Check reference amino acid identity match for EVERY missense variant!
    miss_mask = merged["is_missense_syntax"]
    merged["af_ref_match"] = np.where(miss_mask & merged["in_af"], merged["ref_aa1"] == merged["af_aa1"], pd.NA)
    merged["cryo_ref_match"] = np.where(miss_mask & merged["in_8vyj"], merged["ref_aa1"] == merged["cryo_aa1"], pd.NA)

    af_mismatch = merged.loc[miss_mask & merged["in_af"] & (merged["ref_aa1"] != merged["af_aa1"]), ["hgvsp_2015", "pos_2015", "pos_2016_calc", "ref_aa1", "af_aa1"]]
    cryo_mismatch = merged.loc[miss_mask & merged["in_8vyj"] & (merged["ref_aa1"] != merged["cryo_aa1"]), ["hgvsp_2015", "pos_2015", "pos_2016_calc", "ref_aa1", "cryo_aa1"]]

    # Also verify what would happen if we had wrongly used pos_2015 directly (educational check!).
    af_map = af_df.set_index("pos_2016")["aa1"].to_dict()
    wrong_2015_matches = int((merged.loc[miss_mask, "ref_aa1"] == merged.loc[miss_mask, "pos_2015"].map(af_map)).sum())

    # Label AM and REVEL supporting-threshold outcomes (TP, FN, TN, FP, Indet(abn), Indet(norm)).
    am_thr = cfg["predictor_thresholds"]["alphamissense"]
    rv_thr = cfg["predictor_thresholds"]["revel"]

    def outcome_label(score_col: str, path_min: float, ben_max: float) -> pd.Series:
        out = pd.Series("no_score", index=merged.index, dtype=object)
        has = merged[score_col].notna()
        calls = classify_supporting(merged.loc[has, score_col].to_numpy(), path_min, ben_max)
        abn = merged.loc[has, "abnormal_z2"].to_numpy(dtype=bool)
        labels = []
        for c, y in zip(calls, abn):
            if y and c == "pathogenic_supporting":
                labels.append("TP")
            elif y and c == "benign_supporting":
                labels.append("FN")
            elif y:
                labels.append("Indet(abn)")
            elif (not y) and c == "benign_supporting":
                labels.append("TN")
            elif (not y) and c == "pathogenic_supporting":
                labels.append("FP")
            else:
                labels.append("Indet(norm)")
        out.loc[has] = labels
        return out

    merged["am_outcome"] = outcome_label("alphamissense_score", am_thr["pathogenic_min"], am_thr["benign_max"])
    merged["revel_outcome"] = outcome_label("revel_score", rv_thr["pathogenic_min"], rv_thr["benign_max"])

    # Save enriched variant table!
    merged.to_csv(PROC_DIR / "variants_with_structure.csv", index=False)

    # Coverage summary by region (all 252 and missense 243).
    cov_rows = []
    for subset_name, sub in [("all_252", merged), ("missense_243", merged.loc[miss_mask])]:
        for reg in REGION_ORDER:
            part = sub.loc[sub["region"] == reg]
            cov_rows.append({
                "subset": subset_name,
                "region": reg,
                "n_total": int(len(part)),
                "n_in_8vyj": int(part["in_8vyj"].sum()),
                "pct_in_8vyj": float(part["in_8vyj"].mean() * 100.0) if len(part) else float("nan"),
                "n_missing_8vyj": int((~part["in_8vyj"]).sum()),
                "n_in_af": int(part["in_af"].sum()),
            })
    cov_df = pd.DataFrame(cov_rows)
    cov_df.to_csv(TABLES_DIR / "phase_d_structure_coverage.csv", index=False)

    # Error-explanation tests (all missense + excluding SpliceAI > 0.2).
    feat_cols = [
        "af_plddt",
        "af_rsa",
        "af_dist_deka_min_A",
        "cryo_rsa",
        "cryo_dist_deka_min_A",
        "cryo_dist_deka_centroid_A",
    ]
    error_rows = []
    miss = merged.loc[miss_mask].copy()
    for splice_name, sub in [("all_missense", miss), ("no_splice_flagged", miss.loc[~miss["splice_flagged"]])]:
        y_num = sub["abnormal_z2"].astype(float)
        # Signed error: score - actual_binary (positive = over-predicting pathogenicity).
        sub = sub.copy()
        sub["am_signed_err"] = sub["alphamissense_score"] - y_num
        sub["revel_signed_err"] = sub["revel_score"] - y_num
        sub["am_abs_err"] = sub["am_signed_err"].abs()
        sub["revel_abs_err"] = sub["revel_signed_err"].abs()

        for feat in feat_cols:
            # 1. Overall correlation with AM score, AM abs error, and Z-score
            for target_name, tcol in [
                ("z_pcd_90", "z_pcd_90"),
                ("alphamissense_score", "alphamissense_score"),
                ("revel_score", "revel_score"),
                ("am_abs_err", "am_abs_err"),
                ("revel_abs_err", "revel_abs_err"),
            ]:
                valid = sub[[feat, tcol]].dropna()
                rho, pval = spearmanr(valid[feat], valid[tcol])
                error_rows.append({
                    "splice_set": splice_name,
                    "scope": "overall",
                    "test_type": "spearman",
                    "feature": feat,
                    "comparison": f"{feat}_vs_{target_name}",
                    "n_a": int(len(valid)),
                    "n_b": 0,
                    "stat_or_median_a": float(rho),
                    "median_b": float("nan"),
                    "p_value": float(pval),
                })

            # 2. AlphaMissense FP vs TN (overall and inside tm_non_pore!)
            for scope_name, sp in [("overall", sub), ("tm_non_pore", sub.loc[sub["region"] == "tm_non_pore"])]:
                fp_vals = sp.loc[sp["am_outcome"] == "FP", feat].to_numpy()
                tn_vals = sp.loc[sp["am_outcome"] == "TN", feat].to_numpy()
                mw = mann_whitney_summary(fp_vals, tn_vals)
                error_rows.append({
                    "splice_set": splice_name,
                    "scope": scope_name,
                    "test_type": "mann_whitney_AM_FP_vs_TN",
                    "feature": feat,
                    "comparison": "FP_vs_TN",
                    "n_a": mw["n_a"],
                    "n_b": mw["n_b"],
                    "stat_or_median_a": mw["median_a"],
                    "median_b": mw["median_b"],
                    "p_value": mw["p_value"],
                })

            # 3. Normal variants: AM FP vs (TN or Indet(norm)) inside tm_non_pore (higher n!)
            tm_norm = sub.loc[(sub["region"] == "tm_non_pore") & (~sub["abnormal_z2"])]
            mw2 = mann_whitney_summary(
                tm_norm.loc[tm_norm["am_outcome"] == "FP", feat].to_numpy(),
                tm_norm.loc[tm_norm["am_outcome"] != "FP", feat].to_numpy(),
            )
            error_rows.append({
                "splice_set": splice_name,
                "scope": "tm_non_pore_normal_only",
                "test_type": "mann_whitney_AM_FP_vs_nonFP",
                "feature": feat,
                "comparison": "FP_vs_TN_or_Indet",
                "n_a": mw2["n_a"],
                "n_b": mw2["n_b"],
                "stat_or_median_a": mw2["median_a"],
                "median_b": mw2["median_b"],
                "p_value": mw2["p_value"],
            })

    err_df = pd.DataFrame(error_rows)
    err_df.to_csv(TABLES_DIR / "phase_d_error_associations.csv", index=False)

    # Save report JSON.
    report = {
        "cryo_8vyj": cryo_sum,
        "alphafold_q14524": af_sum,
        "numbering_verification": {
            "missense_total": int(miss_mask.sum()),
            "af_checked": int((miss_mask & merged["in_af"]).sum()),
            "af_ref_matches_at_pos_2016": int((miss_mask & merged["in_af"] & (merged["ref_aa1"] == merged["af_aa1"])).sum()),
            "af_ref_mismatches_at_pos_2016": af_mismatch.to_dict(orient="records"),
            "af_ref_matches_if_wrongly_using_pos_2015": wrong_2015_matches,
            "cryo_8vyj_checked": int((miss_mask & merged["in_8vyj"]).sum()),
            "cryo_8vyj_ref_matches_at_pos_2016": int((miss_mask & merged["in_8vyj"] & (merged["ref_aa1"] == merged["cryo_aa1"])).sum()),
            "cryo_8vyj_ref_mismatches_at_pos_2016": cryo_mismatch.to_dict(orient="records"),
        },
        "coverage_missense_by_region": cov_df.loc[cov_df["subset"] == "missense_243"].to_dict(orient="records"),
        "caveats": [
            "SASA/RSA computed on monomer Chain A without lipid bilayer or beta subunits.",
            "DEKA selectivity filter positions (372, 898, 1419, 1711 in Q14524 2016-aa numbering) verified in structure coordinates; mark NEEDS HUMAN VERIFICATION against primary literature.",
            "Tien et al. (2013) theoretical maxASA table marked NEEDS HUMAN VERIFICATION.",
            "All error-feature correlations are exploratory on a BrS-enriched cohort (Control C1).",
        ],
    }
    with open(PROC_DIR / "phase_d_structure_report.json", "w", encoding="utf-8") as handle:
        json.dump(report, handle, indent=2)

    make_plots(merged)

    print("\n=== NUMBERING VERIFICATION (MISSENSE, n=243) ===")
    nv = report["numbering_verification"]
    print(f"AlphaFold Q14524 match at pos_2016_calc: {nv['af_ref_matches_at_pos_2016']} / {nv['af_checked']} (vs {nv['af_ref_matches_if_wrongly_using_pos_2015']} / 243 if wrongly using pos_2015!)")
    print(f"8VYJ cryo-EM match at pos_2016_calc:     {nv['cryo_8vyj_ref_matches_at_pos_2016']} / {nv['cryo_8vyj_checked']}")

    print("\n=== 8VYJ COVERAGE (MISSENSE, n=243) ===")
    print(cov_df.loc[cov_df["subset"] == "missense_243"].to_string(index=False))

    print("\n=== KEY ERROR-FEATURE TESTS (ALL MISSENSE, AM FP vs TN) ===")
    k1 = err_df.loc[(err_df["splice_set"] == "all_missense") & (err_df["test_type"] == "mann_whitney_AM_FP_vs_TN")]
    print(k1[["scope", "feature", "n_a", "n_b", "stat_or_median_a", "median_b", "p_value"]].to_string(index=False))

    print("\n=== KEY SPEARMAN CORRELATIONS (ALL MISSENSE, OVERALL) ===")
    k2 = err_df.loc[
        (err_df["splice_set"] == "all_missense")
        & (err_df["test_type"] == "spearman")
        & (err_df["comparison"].str.contains("alphamissense_score|am_abs_err|z_pcd_90"))
    ]
    print(k2[["feature", "comparison", "n_a", "stat_or_median_a", "p_value"]].to_string(index=False))


if __name__ == "__main__":
    main()
