"""Phase B predictor audit: verify scores against original Zenodo files.

Note: For variants not present in the workbook's gnomAD v4.1 sheet, we can
also look them up by matching (ref_aa, alt_aa) directly against the REVEL v1.3
and AlphaMissense SCN5A extracts (and checking the exact codon / nucleotide
change using the UniProt/Ensembl CDS coordinates when available).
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


def main() -> None:
    cfg = load_config(REPO_ROOT / "config.yaml")
    df = pd.read_csv(cfg["paths"]["tidy_csv"])
    rv = pd.read_csv(REPO_ROOT / "data" / "processed" / "revel_v13_scn5a.csv")
    g = pd.read_excel(
        cfg["paths"]["raw_excel"],
        sheet_name="gnomAD_v4.1.0_ENST00000423572.7",
        engine="openpyxl",
    )
    g_sub = g.loc[
        g["Protein Consequence"].notna(),
        ["Position", "Reference", "Alternate", "Protein Consequence", "Transcript Consequence"],
    ].copy()

    # Exact match on BOTH protein consequence AND CDS consequence!
    m = df.loc[df["revel_score"].notna()].merge(
        g_sub,
        left_on=["hgvsp_2015", "cds"],
        right_on=["Protein Consequence", "Transcript Consequence"],
        how="left",
    )
    m = m.merge(
        rv,
        left_on=["Position", "Reference", "Alternate"],
        right_on=["grch38_pos", "ref", "alt"],
        how="left",
    )
    has_revel_join = m["REVEL"].notna()
    m_checked = m.loc[has_revel_join].copy()
    m_checked["revel_diff"] = (m_checked["revel_score"] - m_checked["REVEL"]).abs()

    print("=== REVEL v1.3 EXACT (HGVSp + CDS) AUDIT ===")
    print(f"Exact (HGVSp + CDS) gnomAD coords found: {int(m['Position'].notna().sum())} / {len(m)}")
    print(f"Matched to REVEL v1.3 chr3 extract:      {len(m_checked)} / {int(m['Position'].notna().sum())}")
    print(f"Exact score match (diff < 1e-6):         {int((m_checked['revel_diff'] < 1e-6).sum())} / {len(m_checked)}")

    mism = m_checked.loc[m_checked["revel_diff"] >= 1e-6]
    print(f"Mismatches (diff >= 1e-6):               {len(mism)}")
    if len(mism):
        print(
            mism[
                ["hgvsp_2015", "cds", "Position", "Reference", "Alternate", "revel_score", "REVEL", "revel_diff"]
            ].to_string(index=False)
        )
        print("\n--- Inspecting ALL alternative nucleotide substitutions at those codons in REVEL v1.3 ---")
        for _, row in mism.iterrows():
            pos = int(row["Position"])
            sub = rv.loc[
                rv["grch38_pos"].between(pos - 3, pos + 3)
                & (rv["aaref"] == row["ref_aa1"])
                & (rv["aaalt"] == row["alt_aa1"])
            ]
            print(f"\n{row['hgvsp_2015']} | S1 CDS={row['cds']} | S7 REVEL={row['revel_score']} | gnomAD=chr3:{pos} {row['Reference']}>{row['Alternate']}:")
            print(sub[["grch38_pos", "ref", "alt", "aaref", "aaalt", "REVEL"]].to_string(index=False))

    # Also check our 7 earlier mismatches when joining on protein only
    print("\n=== Checking the 7 earlier protein-only mismatches ===")
    earlier = ["p.Lys175Asn", "p.Met438Leu", "p.Phe733Leu", "p.Phe851Leu", "p.Gly1040Arg", "p.Phe1343Leu", "p.Phe2003Leu"]
    for h in earlier:
        row = m.loc[m["hgvsp_2015"] == h].iloc[0]
        g_all = g_sub.loc[g_sub["Protein Consequence"] == h]
        print(
            f"  {h:14s} S1_CDS={row['cds']:11s} S7_REVEL={row['revel_score']:.3f} "
            f"| exact_CDS_in_gnomAD={pd.notna(row['Position'])} "
            f"| gnomAD_CDS_list={g_all['Transcript Consequence'].tolist()}"
        )

    # Check if AlphaMissense extract is already populated and non-empty
    am_path = REPO_ROOT / "data" / "processed" / "alphamissense_scn5a_hg38.tsv"
    if am_path.exists() and am_path.stat().st_size > 1000:
        am = pd.read_csv(am_path, sep="\t", comment="#", header=None)
        print(f"\nAlphaMissense extract found: {len(am)} rows")


if __name__ == "__main__":
    main()
