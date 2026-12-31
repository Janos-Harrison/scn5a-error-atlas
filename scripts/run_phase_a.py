"""Phase A runner: build the tidy SCN5A dataset and print audit checks.

Run from the repository root:
    python scripts/run_phase_a.py
"""

from __future__ import annotations

import sys
from pathlib import Path

# Add the repo root to sys.path so `from src.scn5a_parser import ...` works
# regardless of how the script is invoked.
REPO_ROOT = Path(__file__).resolve().parent.parent
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

import pandas as pd

from src.scn5a_parser import build_tidy_table, load_config, save_tidy_outputs


def main() -> None:
    config = load_config(REPO_ROOT / "config.yaml")
    tidy, report = build_tidy_table(config)
    csv_path, report_path = save_tidy_outputs(tidy, report, config)

    print("=== PHASE A: DATA BUILD & JOIN AUDIT ===")
    print(f"Saved tidy table: {csv_path} ({len(tidy)} rows x {len(tidy.columns)} cols)")
    print(f"Saved join report: {report_path}")

    print("\n--- Row counts & duplicate fix ---")
    print(f"S1 raw rows:          {report['s1_rows_raw']}")
    print(f"S1 duplicates found:  {report['s1_duplicates_before_fix']}")
    print(f"S1 row dropped:       {report['s1_rows_dropped']}")
    print(f"S1 after dedup:       {report['s1_rows_after_dedup']}")
    print(f"S6 / S7 / S3 rows:    {report['s6_rows']} / {report['s7_rows']} / {report['s3_rows']}")
    print(f"Variant types:        {report['vartype_counts']}")

    print("\n--- Join verification (unmatched rows) ---")
    for sheet_name, info in report["unmatched"].items():
        print(f"  S1 vs {sheet_name.upper()}: {info}")

    print("\n--- S1 2016-vs-2015 numbering anomalies (outside {0, +1}) ---")
    for item in report["hgvsp_2016_anomalies"]:
        print(f"  {item}")

    print("\n--- Functional outcome counts (all 252 variants) ---")
    ab = report["abnormal_counts"]
    ref = config["paper_reference_counts"]
    print(f"  Z <= -2 (abnormal): {ab['z_le_minus2']} (paper text says {ref['abnormal_z2_in_paper_text']}; unexplained +1 discrepancy logged)")
    print(f"  Z <= -3:            {ab['z_le_minus3']}")
    print(f"  Z <= -4:            {ab['z_le_minus4']}")
    print(f"  Z >  -2 (normal):   {ab['z_gt_minus2']}")

    # Confirm agreement between numeric Z <= -2 and the Excel 'equiv.' label.
    ps3_mask = tidy["paper_functional_equiv"].astype(str).str.startswith("PS3")
    agree = int((ps3_mask == tidy["abnormal_z2"]).sum())
    print(f"  Numeric Z<=-2 vs Excel 'equiv.' PS3/BS3 agreement: {agree}/{len(tidy)}")

    print("\n--- Predictor coverage & SpliceAI ---")
    print(f"  AlphaMissense missing: {report['predictor_missing']['alphamissense_missing_n']}")
    print(f"  REVEL missing:         {report['predictor_missing']['revel_missing_n']}")
    print(f"  SpliceAI > 0.2:        {report['splice_flagged_gt_0_2']}")

    print("\n--- Regional counts (all 252 variants) ---")
    reg_df = pd.DataFrame(report["region_counts"]).sort_values("n", ascending=False)
    print(reg_df.to_string(index=False))
    print(f"\nRegions with n < {config['stats']['min_region_n_for_inference']} (DESCRIPTIVE ONLY): {report['small_n_descriptive_regions']}")

    print("\n--- Comparison to paper regional counts ---")
    by_reg = {row["region"]: row for row in report["region_counts"]}
    print(
        f"  Pore loops abnormal: {by_reg['pore_loop']['abnormal_z2']} of {by_reg['pore_loop']['n']} "
        f"(paper: {ref['pore_loop_abnormal']} of {ref['pore_loop_total']})"
    )
    print(
        f"  Linkers normal:      {by_reg['linker']['normal_z2']} of {by_reg['linker']['n']} "
        f"(paper: {ref['linker_normal']} of {ref['linker_total']})"
    )
    print(
        f"  C-terminus normal:   {by_reg['c_terminus']['normal_z2']} of {by_reg['c_terminus']['n']} "
        f"(paper: {ref['c_terminus_normal']} of {ref['c_terminus_total']})"
    )

    print("\n--- 5 suggested real variants for student hand-check in Excel ---")
    sample_ids = ["p.Arg18Gln", "p.His151Arg", "p.Arg104Trp", "p.Cys683Gly", "p.Asn1379Lys"]
    sample_cols = [
        "hgvsp_2015", "hgvsp_2016", "cds", "region",
        "z_pcd_90", "alphamissense_score", "revel_score", "spliceai_agg", "splice_flagged",
    ]
    print(tidy.loc[tidy["hgvsp_2015"].isin(sample_ids), sample_cols].to_string(index=False))


if __name__ == "__main__":
    main()
