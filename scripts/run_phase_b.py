"""Phase B predictor audit: verify AlphaMissense and REVEL v1.3 against Zenodo originals.

Run from the repository root:
    python scripts/run_phase_b.py
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import pandas as pd

REPO_ROOT = Path(__file__).resolve().parent.parent
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from src.scn5a_parser import load_config

PROC_DIR = REPO_ROOT / "data" / "processed"

# Exact GRCh38 plus-strand coordinates for the 3 variants in our 10-variant random sample
# (seed=42) that do not appear in the workbook's gnomAD v4.1 sheet.
# Obtained from Ensembl VEP REST API on ENST00000423572 (strand -1, reverse-complemented to + strand).
ENSEMBL_REST_COORDS = {
    "p.Phe93Ser": (38630425, "A", "G"),     # c.278T>C on minus strand
    "p.Ser1381Ile": (38560247, "C", "A"),   # c.4142G>T on minus strand
    "p.Cys1727Tyr": (38551189, "C", "T"),   # c.5180G>A on minus strand
}


def load_alphamissense_extract(path: Path) -> tuple[list[str], pd.DataFrame]:
    """Load the SCN5A subset extracted from Zenodo 10813168 AlphaMissense_hg38.tsv.gz."""
    comments: list[str] = []
    with open(path, "r", encoding="utf-8") as handle:
        for line in handle:
            if line.startswith("#") and not line.startswith("#CHROM"):
                comments.append(line.strip())
            else:
                break
    am = pd.read_csv(path, sep="\t", skiprows=len(comments))
    am = am.rename(columns={"#CHROM": "chrom", "POS": "grch38_pos", "REF": "ref", "ALT": "alt"})
    return comments, am


def main() -> None:
    cfg = load_config(REPO_ROOT / "config.yaml")
    df = pd.read_csv(cfg["paths"]["tidy_csv"])
    rv = pd.read_csv(PROC_DIR / "revel_v13_scn5a.csv")
    am_comments, am = load_alphamissense_extract(PROC_DIR / "alphamissense_scn5a_hg38.tsv")

    # Coverage and missingness summary (the 9 in-frame indels).
    missing_mask = df["alphamissense_score"].isna() | df["revel_score"].isna()
    missing_df = df.loc[missing_mask, ["hgvsp_2015", "cds", "vartype", "region", "z_pcd_90", "splice_flagged"]].copy()

    # Exact (HGVSp + CDS) GRCh38 coordinates from the workbook's gnomAD v4.1 sheet.
    g = pd.read_excel(
        cfg["paths"]["raw_excel"],
        sheet_name="gnomAD_v4.1.0_ENST00000423572.7",
        engine="openpyxl",
    )
    g_sub = g.loc[
        g["Protein Consequence"].notna(),
        ["Position", "Reference", "Alternate", "Protein Consequence", "Transcript Consequence"],
    ].copy()

    miss = df.loc[~missing_mask].copy()
    miss_g = miss.merge(
        g_sub,
        left_on=["hgvsp_2015", "cds"],
        right_on=["Protein Consequence", "Transcript Consequence"],
        how="left",
    )
    miss_g = miss_g.rename(columns={"Position": "grch38_pos", "Reference": "ref", "Alternate": "alt"})

    # Fill the 3 non-gnomAD sample variants with Ensembl VEP REST coordinates.
    for hgvsp, (pos, ref, alt) in ENSEMBL_REST_COORDS.items():
        mask = miss_g["hgvsp_2015"] == hgvsp
        if mask.any() and pd.isna(miss_g.loc[mask, "grch38_pos"]).all():
            miss_g.loc[mask, ["grch38_pos", "ref", "alt"]] = [pos, ref, alt]

    # Attach exact original scores from Zenodo extracts.
    merged = miss_g.merge(
        rv[["grch38_pos", "ref", "alt", "REVEL", "aaref", "aaalt", "Ensembl_transcriptid"]],
        on=["grch38_pos", "ref", "alt"],
        how="left",
    )
    merged = merged.merge(
        am[["grch38_pos", "ref", "alt", "am_pathogenicity", "am_class", "uniprot_id", "transcript_id", "protein_variant"]],
        on=["grch38_pos", "ref", "alt"],
        how="left",
    )
    merged["revel_diff"] = (merged["revel_score"] - merged["REVEL"]).abs()
    merged["am_diff"] = (merged["alphamissense_score"] - merged["am_pathogenicity"]).abs()

    # Draw the exact 10-variant random sample (reproducible from config seed).
    sample10_ids = (
        miss.sample(n=10, random_state=cfg["stats"]["random_seed"])
        .sort_values("pos_2015")["hgvsp_2015"]
        .tolist()
    )
    sample10 = merged.loc[merged["hgvsp_2015"].isin(sample10_ids)].sort_values("pos_2015").copy()
    sample10["coord_source"] = sample10["hgvsp_2015"].apply(
        lambda h: "Ensembl REST VEP" if h in ENSEMBL_REST_COORDS else "Workbook gnomAD v4.1"
    )
    sample10_cols = [
        "hgvsp_2015", "hgvsp_2016", "cds", "region", "grch38_pos", "ref", "alt", "coord_source",
        "alphamissense_score", "am_pathogenicity", "am_diff", "transcript_id", "protein_variant",
        "revel_score", "REVEL", "revel_diff",
    ]
    sample10[sample10_cols].to_csv(PROC_DIR / "phase_b_sample10.csv", index=False)

    # Full audit across all missense variants that have exact GRCh38 coordinates (154 gnomAD + 3 Ensembl = 157).
    has_both = merged["REVEL"].notna() & merged["am_pathogenicity"].notna()
    checked_all = merged.loc[has_both].copy()
    am_mism = checked_all.loc[checked_all["am_diff"] >= 1e-6]
    rv_mism = checked_all.loc[checked_all["revel_diff"] >= 1e-6]

    print("=== PHASE B: PREDICTOR AUDIT ===")
    print("\n--- AlphaMissense file header comments ---")
    for line in am_comments:
        print(f"  {line}")
    print(f"AlphaMissense SCN5A rows extracted: {len(am)}")
    print(f"AlphaMissense transcript_id values: {am['transcript_id'].unique().tolist()}")
    print(f"AlphaMissense uniprot_id values:    {am['uniprot_id'].unique().tolist()}")
    print(f"REVEL v1.3 SCN5A rows extracted:    {len(rv)}")

    print("\n--- Coverage summary ---")
    print(f"Total variants:       {len(df)}")
    print(f"AlphaMissense scored: {int(df['alphamissense_score'].notna().sum())} / {len(df)} (missing {int(df['alphamissense_score'].isna().sum())})")
    print(f"REVEL scored:         {int(df['revel_score'].notna().sum())} / {len(df)} (missing {int(df['revel_score'].isna().sum())})")
    print("\nMissing variants (all in-frame indels):")
    print(missing_df.to_string(index=False))

    print("\n--- 10-variant random sample (seed=42) ---")
    print(sample10[sample10_cols].to_string(index=False))

    print("\n--- Extended audit (all variants with exact GRCh38 coords) ---")
    print(f"Variants with exact GRCh38 coords checked: {len(checked_all)} / {len(miss)}")
    print(f"  AlphaMissense exact match (<1e-6): {int((checked_all['am_diff'] < 1e-6).sum())} / {len(checked_all)}")
    print(f"  AlphaMissense mismatches:          {len(am_mism)}")
    print(f"  REVEL v1.3 exact match (<1e-6):    {int((checked_all['revel_diff'] < 1e-6).sum())} / {len(checked_all)}")
    print(f"  REVEL v1.3 mismatches:             {len(rv_mism)}")

    if len(am_mism):
        print("\nAlphaMissense mismatches:")
        print(
            am_mism[
                ["hgvsp_2015", "cds", "grch38_pos", "ref", "alt", "alphamissense_score", "am_pathogenicity", "am_diff"]
            ].to_string(index=False)
        )
    if len(rv_mism):
        print("\nREVEL v1.3 mismatches:")
        print(
            rv_mism[
                ["hgvsp_2015", "cds", "grch38_pos", "ref", "alt", "revel_score", "REVEL", "revel_diff"]
            ].to_string(index=False)
        )

    # Check if any REVEL mismatch changes the supporting PP3/BP4 call.
    rv_thr = cfg["predictor_thresholds"]["revel"]
    rv_threshold_flips = []
    for _, r in rv_mism.iterrows():
        def call_revel(x: float) -> str:
            if x >= rv_thr["pathogenic_min"]:
                return "pathogenic_supporting"
            if x <= rv_thr["benign_max"]:
                return "benign_supporting"
            return "indeterminate"
        old_call = call_revel(r["revel_score"])
        new_call = call_revel(r["REVEL"])
        rv_threshold_flips.append({
            "hgvsp_2015": r["hgvsp_2015"],
            "cds": r["cds"],
            "s7_revel": float(r["revel_score"]),
            "zenodo_revel_v13": float(r["REVEL"]),
            "s7_call": old_call,
            "zenodo_call": new_call,
            "flips_supporting_call": old_call != new_call,
        })

    # Write JSON report.
    report = {
        "random_seed": cfg["stats"]["random_seed"],
        "total_variants": int(len(df)),
        "alphamissense_scored": int(df["alphamissense_score"].notna().sum()),
        "revel_scored": int(df["revel_score"].notna().sum()),
        "missing_indels": missing_df.to_dict(orient="records"),
        "alphamissense_header_comments": am_comments,
        "alphamissense_transcript_ids": am["transcript_id"].unique().tolist(),
        "alphamissense_uniprot_ids": am["uniprot_id"].unique().tolist(),
        "sample10_ids": sample10_ids,
        "sample10_am_exact_matches": int((sample10["am_diff"] < 1e-6).sum()),
        "sample10_revel_exact_matches": int((sample10["revel_diff"] < 1e-6).sum()),
        "extended_checked_n": int(len(checked_all)),
        "extended_am_exact_matches": int((checked_all["am_diff"] < 1e-6).sum()),
        "extended_am_mismatches": am_mism[
            ["hgvsp_2015", "cds", "grch38_pos", "ref", "alt", "alphamissense_score", "am_pathogenicity", "am_diff"]
        ].to_dict(orient="records"),
        "extended_revel_exact_matches": int((checked_all["revel_diff"] < 1e-6).sum()),
        "extended_revel_mismatches": rv_threshold_flips,
    }
    report_path = PROC_DIR / "phase_b_audit_report.json"
    with open(report_path, "w", encoding="utf-8") as handle:
        json.dump(report, handle, indent=2)
    print(f"\nSaved audit report -> {report_path}")
    print(f"Saved sample 10 table -> {PROC_DIR / 'phase_b_sample10.csv'}")


if __name__ == "__main__":
    main()
