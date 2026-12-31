"""Helper functions for the SCN5A Predictor Error Atlas Streamlit + py3Dmol app."""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

import pandas as pd
import py3Dmol

# Color-blind-safe Okabe-Ito-inspired palette (avoids red-green pairing).
OUTCOME_COLORS = {
    "TP": "#0072B2",          # Blue (abnormal, called damaging)
    "TN": "#56B4E9",          # Sky blue (normal, called benign)
    "FP": "#E69F00",          # Orange (normal, called damaging)
    "FN": "#CC79A7",          # Purple-magenta (abnormal, called benign)
    "Indet(abn)": "#9E9E9E",  # Mid grey (abnormal, undecided)
    "Indet(norm)": "#D0D0D0", # Light grey (normal, undecided)
    "no_score": "#000000",    # Black (in-frame indel, no predictor score)
}

# Plain-English legend labels for TP/TN/FP/FN/Indeterminate/no_score.
OUTCOME_DESCRIPTIONS = {
    "TP": "True positive: abnormal (Z <= -2) and called damaging.",
    "TN": "True negative: normal (Z > -2) and called benign.",
    "FP": "False positive: normal (Z > -2) but called damaging.",
    "FN": "False negative: abnormal (Z <= -2) but called benign.",
    "Indet(abn)": "Indeterminate (abnormal): Z <= -2, score sits between cutoffs.",
    "Indet(norm)": "Indeterminate (normal): Z > -2, score sits between cutoffs.",
    "no_score": "No score: in-frame indel (neither predictor scores indels).",
}

# DEKA selectivity filter residues in canonical 2016-aa (Q14524) numbering.
# PROVISIONAL — NEEDS HUMAN VERIFICATION against primary Nav1.5 literature.
DEKA_RESIDUES_2016 = [372, 898, 1419, 1711]

# Plain region display names (counts are loaded dynamically from phase_a_join_report.json).
REGION_NAMES = {
    "pore_loop": "pore_loop",
    "tm_non_pore": "tm_non_pore",
    "linker": "linker",
    "c_terminus": "c_terminus*",
    "n_terminus": "n_terminus*",
}


def load_app_data(repo_root: Path) -> tuple[pd.DataFrame, dict[str, Any]]:
    """Load the enriched variant table and the REVEL mismatch audit."""
    proc = repo_root / "data" / "processed"
    df = pd.read_csv(proc / "variants_with_structure.csv")

    with open(proc / "phase_b_audit_report.json", "r", encoding="utf-8") as handle:
        b_audit = json.load(handle)
    revel_patches = {
        row["hgvsp_2015"]: row for row in b_audit.get("extended_revel_mismatches", [])
    }
    return df, revel_patches


def load_summary_bundle(repo_root: Path) -> dict[str, Any]:
    """Load all result tables and audit JSONs used by the Summary and Limitations pages."""
    proc = repo_root / "data" / "processed"
    tabs = repo_root / "results" / "tables"

    def read_json(name: str) -> dict[str, Any]:
        with open(proc / name, "r", encoding="utf-8") as handle:
            return json.load(handle)

    return {
        "join_report": read_json("phase_a_join_report.json"),
        "audit_report": read_json("phase_b_audit_report.json"),
        "struct_report": read_json("phase_d_structure_report.json"),
        "benchmark_metrics": pd.read_csv(tabs / "benchmark_metrics.csv"),
        "confusion_tables": pd.read_csv(tabs / "confusion_tables.csv"),
        "permutation_tests": pd.read_csv(tabs / "permutation_tests.csv"),
        "power_simulation": pd.read_csv(tabs / "power_simulation.csv"),
        "revel_sensitivity": pd.read_csv(tabs / "revel_s7_vs_zenodo_sensitivity.csv"),
        "structure_coverage": pd.read_csv(tabs / "phase_d_structure_coverage.csv"),
        "error_associations": pd.read_csv(tabs / "phase_d_error_associations.csv"),
    }


def build_region_labels(join_report: dict[str, Any]) -> dict[str, str]:
    """Build region selector labels using actual counts from phase_a_join_report.json."""
    small = set(join_report.get("small_n_descriptive_regions", []))
    labels: dict[str, str] = {}
    for row in join_report.get("region_counts", []):
        reg = row["region"]
        n = int(row["n"])
        if reg in small:
            labels[reg] = f"{reg}* (n={n} total, descriptive only)"
        else:
            labels[reg] = f"{reg} (n={n} total)"
    return labels


def filter_variants(
    df: pd.DataFrame,
    predictor_outcome_col: str,
    selected_regions: list[str],
    selected_outcomes: list[str],
    exclude_splice_flagged: bool,
) -> pd.DataFrame:
    """Filter the variant table by region, error/outcome type, and SpliceAI flag."""
    mask = df["region"].isin(selected_regions) & df[predictor_outcome_col].isin(selected_outcomes)
    if exclude_splice_flagged:
        mask = mask & (~df["splice_flagged"])
    return df.loc[mask].sort_values(["pos_2015", "hgvsp_2015"]).reset_index(drop=True)


def build_structure_viewer_html(
    pdb_text: str,
    pos_2016: int,
    variant_label: str,
    outcome_label: str,
    is_present_in_structure: bool,
    show_deka: bool = True,
    color_by_plddt: bool = False,
    width: int = 760,
    height: int = 480,
) -> str:
    """Build an interactive py3Dmol HTML viewer highlighting one SCN5A residue."""
    view = py3Dmol.view(width=width, height=height)
    view.addModel(pdb_text, "pdb")

    # Soft cartoon backbone styling.
    if color_by_plddt:
        # AlphaFold stores pLDDT (0-100) in the B-factor column.
        view.setStyle(
            {"cartoon": {"colorscheme": {"prop": "b", "gradient": "rwb", "min": 50, "max": 90}}}
        )
    else:
        view.setStyle({"cartoon": {"color": "#cfd8dc", "opacity": 0.9}})

    # Highlight the 4 provisional DEKA selectivity filter residues for context.
    if show_deka:
        view.addStyle(
            {"resi": DEKA_RESIDUES_2016},
            {"stick": {"color": "#F0E442", "radius": 0.25}},
        )

    # Highlight and zoom onto the selected variant if its residue is resolved.
    if is_present_in_structure:
        color = OUTCOME_COLORS.get(outcome_label, "#0072B2")
        view.addStyle(
            {"resi": int(pos_2016)},
            {"sphere": {"color": color, "radius": 1.45}},
        )
        view.addLabel(
            f"{variant_label} (2016:{pos_2016}) [{outcome_label}]",
            {"backgroundColor": "white", "fontColor": "black", "fontSize": 12},
            {"resi": int(pos_2016)},
        )
        view.zoomTo({"resi": int(pos_2016)}, 900)
        view.zoom(0.45)
    else:
        view.zoomTo()

    view.setBackgroundColor("#ffffff")
    return view._make_html()
