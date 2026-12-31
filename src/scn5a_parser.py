"""Shared loading, parsing, and region-assignment functions for SCN5A.

All sheets come from O'Neill et al. (2025), Supplemental Data_V2.xlsx
(European Heart Journal, doi:10.1093/eurheartj/ehaf874, CC BY 4.0).
Every function here is kept small and explicit so it is easy to audit.
"""

from __future__ import annotations

import re
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import yaml

# Three-letter to one-letter amino acid lookup table for missense parsing.
AA3_TO_AA1 = {
    "Ala": "A", "Arg": "R", "Asn": "N", "Asp": "D", "Cys": "C",
    "Gln": "Q", "Glu": "E", "Gly": "G", "His": "H", "Ile": "I",
    "Leu": "L", "Lys": "K", "Met": "M", "Phe": "F", "Pro": "P",
    "Ser": "S", "Thr": "T", "Trp": "W", "Tyr": "Y", "Val": "V",
}

# Regex patterns for MANE Select HGVSp strings.
MISSENSE_RE = re.compile(r"^p\.([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2})$")
LEADING_POS_RE = re.compile(r"^p\.[A-Z][a-z]{2}(\d+)")


def load_config(config_path: str | Path = "config.yaml") -> dict[str, Any]:
    """Load YAML project settings from disk."""
    with open(config_path, "r", encoding="utf-8") as handle:
        return yaml.safe_load(handle)


def parse_hgvsp(hgvsp: str) -> dict[str, Any]:
    """Extract amino acid change and starting residue number from HGVSp.

    Examples:
        'p.Arg18Gln' -> pos=18, ref_aa3='Arg', alt_aa3='Gln', ref_aa1='R', alt_aa1='Q'
        'p.Phe393del' -> pos=393, ref_aa3=None, alt_aa3=None, ...
        'p.Leu236_Lys237delinsProTrp' -> pos=236 (starting residue)
    """
    text = str(hgvsp).strip()
    missense_match = MISSENSE_RE.match(text)
    if missense_match:
        ref_aa3, pos_str, alt_aa3 = missense_match.groups()
        return {
            "pos_2015": int(pos_str),
            "ref_aa3": ref_aa3,
            "alt_aa3": alt_aa3,
            "ref_aa1": AA3_TO_AA1.get(ref_aa3),
            "alt_aa1": AA3_TO_AA1.get(alt_aa3),
            "is_missense_syntax": True,
        }

    pos_match = LEADING_POS_RE.match(text)
    if pos_match:
        return {
            "pos_2015": int(pos_match.group(1)),
            "ref_aa3": None,
            "alt_aa3": None,
            "ref_aa1": None,
            "alt_aa1": None,
            "is_missense_syntax": False,
        }

    raise ValueError(f"Could not parse residue position from HGVSp string: {text!r}")


def assign_region(pos_2015: int, regions_cfg: dict[str, list[list[int]]]) -> str:
    """Assign a 2015-numbering residue position to one of the 5 SCN5A regions.

    Pore loops are checked BEFORE tm_non_pore because the pore loop intervals
    lie inside the broader transmembrane segment intervals.
    """
    # Check in strict priority order: pore_loop first, then the remaining regions.
    priority_order = ["pore_loop", "tm_non_pore", "n_terminus", "linker", "c_terminus"]
    for region_name in priority_order:
        for start, end in regions_cfg[region_name]:
            if start <= pos_2015 <= end:
                return region_name
    raise ValueError(f"Residue position {pos_2015} does not fall in any defined region.")


def verify_region_coverage(regions_cfg: dict[str, list[list[int]]], protein_len: int = 2015) -> None:
    """Verify that every residue 1..2015 maps to exactly one region."""
    for pos in range(1, protein_len + 1):
        matches = []
        for region_name, intervals in regions_cfg.items():
            # tm_non_pore explicitly excludes pore loops by definition.
            for start, end in intervals:
                if start <= pos <= end:
                    matches.append(region_name)
                    break
        if "pore_loop" in matches and "tm_non_pore" in matches:
            matches.remove("tm_non_pore")
        if len(matches) != 1:
            raise ValueError(f"Residue {pos} maps to {matches} instead of exactly 1 region.")


def load_raw_sheets(config: dict[str, Any]) -> dict[str, pd.DataFrame]:
    """Read S1, S6, S7, and S3 sheets from the raw Excel workbook."""
    excel_path = Path(config["paths"]["raw_excel"])
    if not excel_path.exists():
        raise FileNotFoundError(f"Raw Excel file not found: {excel_path}")

    sheets_cfg = config["sheets"]
    return {
        "s1": pd.read_excel(
            excel_path,
            sheet_name=sheets_cfg["s1_cohort"]["name"],
            header=sheets_cfg["s1_cohort"]["header_row"],
            engine="openpyxl",
        ),
        "s6": pd.read_excel(
            excel_path,
            sheet_name=sheets_cfg["s6_apc"]["name"],
            header=sheets_cfg["s6_apc"]["header_row"],
            engine="openpyxl",
        ),
        "s7": pd.read_excel(
            excel_path,
            sheet_name=sheets_cfg["s7_evidence"]["name"],
            header=sheets_cfg["s7_evidence"]["header_row"],
            engine="openpyxl",
        ),
        "s3": pd.read_excel(
            excel_path,
            sheet_name=sheets_cfg["s3_spliceai"]["name"],
            header=sheets_cfg["s3_spliceai"]["header_row"],
            engine="openpyxl",
        ),
    }


def _clean_key_series(series: pd.Series) -> pd.Series:
    """Strip accidental leading/trailing whitespace from a join key column."""
    return series.astype("string").str.strip()


def build_tidy_table(config: dict[str, Any]) -> tuple[pd.DataFrame, dict[str, Any]]:
    """Load S1, S6, S7, S3, apply the duplicate fix, verify joins, and return one tidy table.

    Returns:
        (tidy_df, join_report):
            tidy_df: 252-row DataFrame with one row per studied variant.
            join_report: dict recording row counts, duplicate drops, unmatched keys,
                         and basic integrity checks.
    """
    verify_region_coverage(config["regions_2015"], protein_len=2015)
    raw = load_raw_sheets(config)
    sc = config["sheets"]

    # Copy each sheet and standardize the join key column name to 'hgvsp_2015'.
    s1 = raw["s1"].copy()
    s6 = raw["s6"].copy()
    s7 = raw["s7"].copy()
    s3 = raw["s3"].copy()

    s1["hgvsp_2015"] = _clean_key_series(s1[sc["s1_cohort"]["key_col"]])
    s6["hgvsp_2015"] = _clean_key_series(s6[sc["s6_apc"]["key_col"]])
    s7["hgvsp_2015"] = _clean_key_series(s7[sc["s7_evidence"]["key_col"]])
    s3["hgvsp_2015"] = _clean_key_series(s3[sc["s3_spliceai"]["key_col"]])

    s1_raw_rows = int(len(s1))

    # Record any duplicate keys in S1 before applying the documented fix.
    dup_mask = s1.duplicated("hgvsp_2015", keep=False)
    s1_duplicates_before = (
        s1.loc[dup_mask, ["hgvsp_2015", "CDS", "Vartype"]]
        .to_dict(orient="records")
    )

    # Drop the unstudied duplicate row (p.Asn1379Lys c.4137C>G), keeping c.4137C>A.
    dup_fix = config["duplicate_fix"]
    drop_mask = (s1["hgvsp_2015"] == dup_fix["hgvsp_2015"]) & (s1["CDS"] == dup_fix["drop_cds"])
    dropped_rows = s1.loc[drop_mask, ["hgvsp_2015", "CDS", "Vartype"]].to_dict(orient="records")
    s1 = s1.loc[~drop_mask].copy()

    # Check uniqueness of join keys across all four tables before merging.
    for table_name, table_df in [("S1 (dedup)", s1), ("S6", s6), ("S7", s7), ("S3", s3)]:
        if table_df["hgvsp_2015"].isna().any():
            raise ValueError(f"{table_name} contains missing join keys.")
        if table_df["hgvsp_2015"].duplicated().any():
            dups = table_df.loc[table_df["hgvsp_2015"].duplicated(keep=False), "hgvsp_2015"].tolist()
            raise ValueError(f"{table_name} still has duplicate join keys: {dups}")

    # Check unmatched rows in both directions for every join.
    set_s1 = set(s1["hgvsp_2015"])
    unmatched = {}
    for table_name, table_df in [("s6", s6), ("s7", s7), ("s3", s3)]:
        set_other = set(table_df["hgvsp_2015"])
        unmatched[table_name] = {
            "in_s1_only": sorted(set_s1 - set_other),
            f"in_{table_name}_only": sorted(set_other - set_s1),
        }

    # Select only the columns we need from each sheet and rename to clear snake_case.
    old_hgvsp_col = "HGVSp (ENST00000413689; MANE Plus Clinical; literature precedent)"
    s1_sel = s1.rename(
        columns={
            "Gene": "gene",
            old_hgvsp_col: "hgvsp_2016",
            "CDS": "cds",
            "Vartype": "vartype",
            "Cases-Europe": "cases_europe",
            "Cases-Japan": "cases_japan",
        }
    )[["hgvsp_2015", "hgvsp_2016", "gene", "cds", "vartype", "cases_europe", "cases_japan"]]

    s6_cfg = sc["s6_apc"]
    s6_sel = s6.rename(
        columns={
            s6_cfg["z_primary_col"]: "z_pcd_90",
            s6_cfg["equiv_col"]: "paper_functional_equiv",
            s6_cfg["z_weighted_col"]: "z_weighted_pcd",
            s6_cfg["z_alt1_col"]: "z_alt1_pcd_rfi",
            s6_cfg["cells_vumc_col"]: "n_cells_vumc",
            s6_cfg["cells_vccri_col"]: "n_cells_vccri",
        }
    )[
        [
            "hgvsp_2015",
            "z_pcd_90",
            "paper_functional_equiv",
            "z_weighted_pcd",
            "z_alt1_pcd_rfi",
            "n_cells_vumc",
            "n_cells_vccri",
        ]
    ]

    s7_cfg = sc["s7_evidence"]
    s7_sel = s7.rename(
        columns={
            s7_cfg["revel_col"]: "revel_score",
            s7_cfg["revel_rule_col"]: "revel_rule",
            s7_cfg["am_col"]: "alphamissense_score",
            s7_cfg["am_rule_col"]: "alphamissense_rule",
            s7_cfg["gnomad_af_col"]: "gnomad_v41_af",
            s7_cfg["gnomad_faf_col"]: "gnomad_v41_faf",
        }
    )[
        [
            "hgvsp_2015",
            "revel_score",
            "revel_rule",
            "alphamissense_score",
            "alphamissense_rule",
            "gnomad_v41_af",
            "gnomad_v41_faf",
        ]
    ]

    s3_cfg = sc["s3_spliceai"]
    s3_sel = s3.rename(
        columns={
            s3_cfg["short_hgvsp_col"]: "hgvsp_short",
            "SpliceAI_pred_DS_AG": "spliceai_ds_ag",
            "SpliceAI_pred_DS_AL": "spliceai_ds_al",
            "SpliceAI_pred_DS_DG": "spliceai_ds_dg",
            "SpliceAI_pred_DS_DL": "spliceai_ds_dl",
            s3_cfg["agg_col"]: "spliceai_agg",
            s3_cfg["label_col"]: "spliceai_label",
        }
    )[
        [
            "hgvsp_2015",
            "hgvsp_short",
            "spliceai_ds_ag",
            "spliceai_ds_al",
            "spliceai_ds_dg",
            "spliceai_ds_dl",
            "spliceai_agg",
            "spliceai_label",
        ]
    ]

    # Merge left from S1 so any missing row in S6/S7/S3 would remain visible as NaN.
    tidy = (
        s1_sel
        .merge(s6_sel, on="hgvsp_2015", how="left", validate="one_to_one")
        .merge(s7_sel, on="hgvsp_2015", how="left", validate="one_to_one")
        .merge(s3_sel, on="hgvsp_2015", how="left", validate="one_to_one")
    )

    # Parse HGVSp into residue number and amino acids.
    parsed_df = pd.DataFrame([parse_hgvsp(h) for h in tidy["hgvsp_2015"]])
    tidy = pd.concat([tidy.reset_index(drop=True), parsed_df], axis=1)

    # Flag any S1 2016-vs-2015 numbering offset outside the expected {0, +1} shift.
    old_pos = tidy["hgvsp_2016"].apply(lambda x: parse_hgvsp(x)["pos_2015"])
    tidy["pos_2016_minus_2015"] = old_pos - tidy["pos_2015"]
    hgvsp_2016_anomalies = tidy.loc[
        ~tidy["pos_2016_minus_2015"].isin([0, 1]),
        ["hgvsp_2015", "hgvsp_2016", "cds", "pos_2016_minus_2015"],
    ].to_dict(orient="records")

    # Assign protein region (2015 numbering).
    tidy["region"] = tidy["pos_2015"].apply(lambda p: assign_region(p, config["regions_2015"]))
    tidy["cases_total"] = tidy["cases_europe"].fillna(0) + tidy["cases_japan"].fillna(0)

    # Ensure numeric columns have numeric dtype.
    for num_col in [
        "z_pcd_90", "z_weighted_pcd", "z_alt1_pcd_rfi",
        "revel_score", "alphamissense_score",
        "spliceai_agg", "gnomad_v41_af", "gnomad_v41_faf",
    ]:
        tidy[num_col] = pd.to_numeric(tidy[num_col], errors="coerce")

    # Add functional outcome flags at the primary (-2) and sensitivity (-3, -4) cutoffs.
    z_thr = config["z_thresholds"]
    tidy["abnormal_z2"] = tidy["z_pcd_90"] <= z_thr["primary"]
    tidy["abnormal_z3"] = tidy["z_pcd_90"] <= z_thr["sensitivity_moderate"]
    tidy["abnormal_z4"] = tidy["z_pcd_90"] <= z_thr["sensitivity_strong"]

    # Add splicing flag (Control C3: aggregate SpliceAI > 0.2).
    tidy["splice_flagged"] = tidy["spliceai_agg"] > config["spliceai_threshold"]

    # Add predictor availability flags.
    tidy["has_alphamissense"] = tidy["alphamissense_score"].notna()
    tidy["has_revel"] = tidy["revel_score"].notna()

    # Keep a clean, readable column order.
    ordered_cols = [
        "hgvsp_2015", "hgvsp_short", "hgvsp_2016", "pos_2016_minus_2015",
        "gene", "cds", "vartype", "pos_2015", "ref_aa3", "alt_aa3",
        "ref_aa1", "alt_aa1", "is_missense_syntax", "region",
        "cases_europe", "cases_japan", "cases_total",
        "z_pcd_90", "paper_functional_equiv", "z_weighted_pcd", "z_alt1_pcd_rfi",
        "n_cells_vumc", "n_cells_vccri",
        "abnormal_z2", "abnormal_z3", "abnormal_z4",
        "alphamissense_score", "alphamissense_rule", "has_alphamissense",
        "revel_score", "revel_rule", "has_revel",
        "spliceai_ds_ag", "spliceai_ds_al", "spliceai_ds_dg", "spliceai_ds_dl",
        "spliceai_agg", "spliceai_label", "splice_flagged",
        "gnomad_v41_af", "gnomad_v41_faf",
    ]
    tidy = tidy[ordered_cols]

    # Build a plain-English audit report dictionary.
    join_report: dict[str, Any] = {
        "raw_excel": str(config["paths"]["raw_excel"]),
        "s1_rows_raw": s1_raw_rows,
        "s1_duplicates_before_fix": s1_duplicates_before,
        "s1_rows_dropped": dropped_rows,
        "s1_rows_after_dedup": int(len(s1)),
        "s6_rows": int(len(s6)),
        "s7_rows": int(len(s7)),
        "s3_rows": int(len(s3)),
        "tidy_rows": int(len(tidy)),
        "unmatched": unmatched,
        "hgvsp_2016_anomalies": hgvsp_2016_anomalies,
        "vartype_counts": tidy["vartype"].value_counts().to_dict(),
        "abnormal_counts": {
            "z_le_minus2": int(tidy["abnormal_z2"].sum()),
            "z_le_minus3": int(tidy["abnormal_z3"].sum()),
            "z_le_minus4": int(tidy["abnormal_z4"].sum()),
            "z_gt_minus2": int((~tidy["abnormal_z2"]).sum()),
        },
        "predictor_missing": {
            "alphamissense_missing_n": int((~tidy["has_alphamissense"]).sum()),
            "revel_missing_n": int((~tidy["has_revel"]).sum()),
            "variants_missing_predictors": tidy.loc[
                ~tidy["has_alphamissense"] | ~tidy["has_revel"], "hgvsp_2015"
            ].tolist(),
        },
        "splice_flagged_gt_0_2": int(tidy["splice_flagged"].sum()),
        "region_counts": (
            tidy.groupby("region")
            .agg(
                n=("hgvsp_2015", "count"),
                abnormal_z2=("abnormal_z2", "sum"),
                normal_z2=("abnormal_z2", lambda s: int((~s).sum())),
                missense=("vartype", lambda s: int((s == "missense").sum())),
                inframe_indel=("vartype", lambda s: int((s == "inframe_indel").sum())),
                splice_flagged=("splice_flagged", "sum"),
            )
            .reset_index()
            .to_dict(orient="records")
        ),
        "small_n_descriptive_regions": sorted(
            tidy.groupby("region")["hgvsp_2015"]
            .count()
            .loc[lambda s: s < config["stats"]["min_region_n_for_inference"]]
            .index.tolist()
        ),
    }

    return tidy, join_report


def save_tidy_outputs(
    tidy: pd.DataFrame,
    join_report: dict[str, Any],
    config: dict[str, Any],
) -> tuple[Path, Path]:
    """Write tidy CSV and Phase A JSON join report to disk."""
    import json

    csv_path = Path(config["paths"]["tidy_csv"])
    report_path = Path(config["paths"]["join_report_json"])
    csv_path.parent.mkdir(parents=True, exist_ok=True)
    report_path.parent.mkdir(parents=True, exist_ok=True)

    tidy.to_csv(csv_path, index=False)
    with open(report_path, "w", encoding="utf-8") as handle:
        json.dump(join_report, handle, indent=2)

    return csv_path, report_path
