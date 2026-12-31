"""Interactive SCN5A Predictor Error Atlas (Streamlit + py3Dmol).

Run from the repository root on Windows PowerShell:
    py -m streamlit run app.py
"""

from __future__ import annotations

from pathlib import Path

import pandas as pd
import streamlit as st
import streamlit.components.v1 as components

from src.app_helpers import (
    OUTCOME_COLORS,
    OUTCOME_DESCRIPTIONS,
    build_region_labels,
    build_structure_viewer_html,
    filter_variants,
    load_app_data,
    load_summary_bundle,
)

REPO_ROOT = Path(__file__).resolve().parent
STRUCT_DIR = REPO_ROOT / "data" / "raw" / "structures"
FIGS_DIR = REPO_ROOT / "results" / "figures"

st.set_page_config(
    page_title="SCN5A Predictor Error Atlas",
    layout="wide",
)


@st.cache_data
def cached_load_data():
    return load_app_data(REPO_ROOT)


@st.cache_data
def cached_load_summary():
    return load_summary_bundle(REPO_ROOT)


@st.cache_data
def cached_read_pdb(filename: str) -> str:
    return (STRUCT_DIR / filename).read_text(encoding="utf-8")


def render_banner() -> None:
    """Show the mandatory educational disclaimer on every page."""
    st.warning(
        "**Research and education tool, not for medical decisions.**  \n"
        "Scope: loss of function in a Brugada syndrome patient cohort only. "
        "Metrics here do **not** transfer to unselected clinical or population variants."
    )


def render_footer() -> None:
    """Show exact data versions, credits, and license notes on every page."""
    st.divider()
    st.caption(
        "**Data versions & credits:** "
        "Patch-clamp data: O'Neill et al. (2025) `Supplemental Data_V2.xlsx` (DOI `10.1093/eurheartj/ehaf874`) | "
        "AlphaMissense: Zenodo `10813168` (`2023-09-19`; metadata `CC BY 4.0`, file header `CC BY-NC-SA 4.0` — verify before reuse) | "
        "REVEL v1.3: Zenodo `7072866` (`2021-05-03`; metadata `ODC-ODbL`, website says non-commercial use — verify before reuse) | "
        "Cryo-EM structure: RCSB `8VYJ` (`3.6 Å`, Biswas et al. 2025, DOI `10.1073/pnas.2416181122`) | "
        "Predicted structure: AlphaFold DB `AF-Q14524-F1` v6 (`2025-08-01`)."
    )


def render_outcome_legend() -> None:
    """Plain-English color legend (color-blind-safe palette)."""
    with st.expander("Legend: outcome labels and colors", expanded=False):
        for key, text in OUTCOME_DESCRIPTIONS.items():
            color = OUTCOME_COLORS[key]
            st.markdown(
                f"<span style='display:inline-block;width:12px;height:12px;"
                f"background-color:{color};border:1px solid #333;margin-right:8px;'></span>"
                f"<b>{key}</b> — {text}",
                unsafe_allow_html=True,
            )


def render_summary_page(bundle: dict) -> None:
    """First screen: headline numbers loaded dynamically from results files."""
    st.title("SCN5A Predictor Error Atlas")

    with st.expander("How to read this page", expanded=True):
        st.markdown(
            "- All headline numbers below are read directly from `results/tables/` and `data/processed/`.\n"
            "- **Abnormal function** means peak-current Z-score `<= -2` in the O'Neill et al. (2025) patch-clamp dataset.\n"
            "- **Indeterminate predictions** fall between the pathogenic and benign cutoffs. "
            "**Called** sensitivity and specificity exclude them (shown separately as **Call rate**); "
            "**all-variant** metrics keep them in the denominator.\n"
            "- Use the sidebar to switch to **Variant Explorer** (3D viewer) or **Limitations**."
        )

    jr = bundle["join_report"]
    ba = bundle["audit_report"]
    bm = bundle["benchmark_metrics"]

    n_total = int(jr["tidy_rows"])
    n_missense = int(jr["vartype_counts"]["missense"])
    n_indels = int(jr["vartype_counts"]["inframe_indel"])
    n_abn = int(jr["abnormal_counts"]["z_le_minus2"])
    n_splice = int(jr["splice_flagged_gt_0_2"])

    c1, c2, c3, c4 = st.columns(4)
    c1.metric(
        "Total studied variants",
        f"{n_total}",
        f"{n_missense} missense, {n_indels} indels",
        help="After dropping the unstudied duplicate row p.Asn1379Lys (c.4137C>G) in sheet S1.",
    )
    c2.metric(
        "Abnormal at Z <= -2",
        f"{n_abn}",
        f"{n_abn / n_total * 100:.1f}% of cohort",
        help="Numeric Z-score <= -2 and the Excel equiv. label agree on all 252 rows. The paper text states 146.",
    )
    c3.metric(
        "Scored by AM & REVEL",
        f"{int(ba['alphamissense_scored'])} / {n_total}",
        f"{n_indels} indels unscored",
        help="Both AlphaMissense and REVEL only score single-amino-acid missense changes.",
    )
    c4.metric(
        "SpliceAI > 0.2 flagged",
        f"{n_splice}",
        "Not detectable by cDNA assay",
        help="All analyses are run both with and without these flagged variants.",
    )

    st.subheader("Overall Missense Benchmark (Z <= -2)")
    ov = bm.loc[(bm["splice_set"] == "all_missense") & (bm["z_cutoff"] == "Z<=-2") & (bm["scope"] == "overall")]
    am_ov = ov.loc[ov["model"] == "alphamissense"].iloc[0]
    rv_ov = ov.loc[ov["model"] == "revel_s7"].iloc[0]
    ro_ov = ov.loc[ov["model"] == "region_only_oof"].iloc[0]
    hd_ov = ov.loc[ov["model"] == "hydropathy_delta"].iloc[0]

    m1, m2, m3, m4 = st.columns(4)
    m1.metric(
        "AlphaMissense AUC",
        f"{am_ov['auc']:.3f}",
        f"95% CI {am_ov['auc_ci_low']:.3f}–{am_ov['auc_ci_high']:.3f}",
        help="Measures ranking of abnormal above normal across all cutoffs. 0.5 is random; 1.0 is perfect.",
    )
    m2.metric(
        "REVEL (Excel S7) AUC",
        f"{rv_ov['auc']:.3f}",
        f"95% CI {rv_ov['auc_ci_low']:.3f}–{rv_ov['auc_ci_high']:.3f}",
        help="Uses the REVEL score column from sheet S7 of O'Neill et al. (2025).",
    )
    m3.metric(
        "Region-only baseline AUC",
        f"{ro_ov['auc']:.3f}",
        f"95% CI {ro_ov['auc_ci_low']:.3f}–{ro_ov['auc_ci_high']:.3f}",
        help="Predicts each 50-residue block using only the abnormal rate in other blocks of the same region.",
    )
    m4.metric(
        "Hydropathy change AUC",
        f"{hd_ov['auc']:.3f}",
        f"95% CI {hd_ov['auc_ci_low']:.3f}–{hd_ov['auc_ci_high']:.3f}",
        help="Simple baseline using absolute Kyte-Doolittle hydropathy change.",
    )

    st.subheader("Regional Benchmark Table (All Missense, Z <= -2)")
    reg_tbl = bm.loc[
        (bm["splice_set"] == "all_missense") & (bm["z_cutoff"] == "Z<=-2")
        & (bm["model"].isin(["alphamissense", "revel_s7"]))
    ][
        [
            "model", "scope", "n", "n_abnormal", "auc", "auc_ci_low", "auc_ci_high",
            "call_rate", "sens_called", "spec_called", "sens_all", "spec_all",
        ]
    ].copy()
    st.dataframe(reg_tbl, hide_index=True, use_container_width=True)
    st.caption(
        "Indeterminate predictions are excluded from `sens_called`/`spec_called` (see `call_rate` for the share with a supporting call) "
        "and kept in the denominator for `sens_all`/`spec_all`."
    )

    render_outcome_legend()

    st.subheader("Key Figures")
    f1, f2 = st.columns(2)
    with f1:
        st.image(str(FIGS_DIR / "regional_auc_forest.png"), use_container_width=True)
        st.caption(
            "**Shown:** ROC-AUC with 95% bootstrap confidence intervals by region, with and without SpliceAI > 0.2 variants."
        )
    with f2:
        st.image(str(FIGS_DIR / "calibration_plots.png"), use_container_width=True)
        st.caption(
            "**Shown:** Mean predictor score vs observed abnormal rate in fixed bins (with Wilson 95% CIs)."
        )

    f3, f4 = st.columns(2)
    with f3:
        st.image(str(FIGS_DIR / "power_simulation_ci_width.png"), use_container_width=True)
        st.caption(
            "**Shown:** Mean Wilson 95% CI width across 25%–100% random subsamples."
        )
    with f4:
        st.image(str(FIGS_DIR / "phase_d_tm_fp_structure_scatter.png"), use_container_width=True)
        st.caption(
            "**Shown:** AlphaMissense score vs AlphaFold pLDDT and provisional distance to the DEKA selectivity filter, with `tm_non_pore` false positives outlined."
        )


def render_explorer_page(df: pd.DataFrame, revel_patches: dict, region_labels: dict[str, str]) -> None:
    """Variant Explorer page with filters and interactive py3Dmol 3D structure viewer."""
    st.title("Variant Explorer")
    render_outcome_legend()

    st.sidebar.header("Filter Variants")
    predictor_choice = st.sidebar.radio(
        "Outcome labels shown",
        options=["AlphaMissense", "REVEL (Excel sheet S7)"],
        index=0,
        help="Sheet S7 holds the REVEL scores used in O'Neill et al. (2025). Mismatches against Zenodo v1.3 are flagged per variant.",
    )
    outcome_col = "am_outcome" if predictor_choice == "AlphaMissense" else "revel_outcome"

    all_regions = ["pore_loop", "tm_non_pore", "linker", "c_terminus", "n_terminus"]
    selected_regions = st.sidebar.multiselect(
        "Protein regions (2015 numbering)",
        options=all_regions,
        default=all_regions,
        format_func=lambda r: region_labels.get(r, r),
    )

    all_outcomes = ["TP", "FP", "TN", "FN", "Indet(abn)", "Indet(norm)", "no_score"]
    selected_outcomes = st.sidebar.multiselect(
        f"{predictor_choice} outcome type (Z <= -2)",
        options=all_outcomes,
        default=all_outcomes,
    )

    exclude_splice = st.sidebar.checkbox(
        "Exclude SpliceAI > 0.2 flagged variants",
        value=False,
        help="The lab cDNA assay cannot detect RNA splicing defects. Use this filter to check results without flagged variants.",
    )

    structure_choice = st.sidebar.radio(
        "3D Structure",
        options=["8VYJ (cryo-EM, 3.6 Å)", "AF-Q14524-F1 v6 (AlphaFold)"],
        index=0,
    )
    show_deka = st.sidebar.checkbox(
        "Highlight provisional DEKA filter (372, 898, 1419, 1711)",
        value=True,
        help="Selectivity-filter residue positions are provisional until verified against primary Nav1.5 literature.",
    )

    filtered = filter_variants(df, outcome_col, selected_regions, selected_outcomes, exclude_splice)
    st.sidebar.markdown(f"**Showing {len(filtered)} of {len(df)} variants**")

    if filtered.empty:
        st.info("No variants match the current filters. Select more regions or outcome types.")
        return

    variant_ids = filtered["hgvsp_2015"].tolist()
    chosen_id = st.selectbox("Choose a variant (MANE Select ENST00000423572, 2015 numbering)", variant_ids)
    row = filtered.loc[filtered["hgvsp_2015"] == chosen_id].iloc[0]

    c1, c2, c3, c4 = st.columns(4)
    func_label = "Abnormal (Z <= -2)" if bool(row["abnormal_z2"]) else "Normal (Z > -2)"
    c1.metric(
        "Peak Current Z-score (-90 mV)",
        f"{row['z_pcd_90']:.3f}",
        func_label,
        help="Primary functional measurement from O'Neill et al. (2025) sheet S6. Negative values mean lower peak sodium current.",
    )

    am_val = "N/A (indel)" if pd.isna(row["alphamissense_score"]) else f"{row['alphamissense_score']:.4f}"
    c2.metric(
        "AlphaMissense score",
        am_val,
        f"Outcome: {row['am_outcome']}",
        help="Supporting cutoffs: >= 0.792 damaging, <= 0.169 benign, between = indeterminate.",
    )

    rv_val = "N/A (indel)" if pd.isna(row["revel_score"]) else f"{row['revel_score']:.3f}"
    c3.metric(
        "REVEL score (sheet S7)",
        rv_val,
        f"Outcome: {row['revel_outcome']}",
        help="Supporting cutoffs: >= 0.644 damaging, <= 0.29 benign, between = indeterminate.",
    )

    region_note = "Descriptive only (n < 30)" if row["region"] in ("n_terminus", "c_terminus") else "n >= 30"
    c4.metric(
        "Region (2015 numbering)",
        str(row["region"]),
        region_note,
        help="Protein region boundaries in ENST00000423572 (2015-residue) numbering.",
    )

    if bool(row["splice_flagged"]):
        st.info(
            f"**SpliceAI flag:** Aggregate SpliceAI = `{row['spliceai_agg']:.4f}` (> 0.2, "
            f"`{row['spliceai_label']}`). This cDNA assay cannot detect splicing defects."
        )
    if str(row["vartype"]) == "inframe_indel":
        st.info("**In-frame indel:** Neither AlphaMissense nor REVEL provides scores for indels.")
    if chosen_id in revel_patches:
        pinfo = revel_patches[chosen_id]
        flip_txt = " — **flips supporting call from indeterminate to benign_supporting.**" if pinfo["flips_supporting_call"] else ""
        st.warning(
            f"**REVEL file-check note:** Excel sheet `S7` lists `{pinfo['s7_revel']}`, whereas the matching DNA change "
            f"in Zenodo REVEL v1.3 (`{pinfo['cds']}`) lists `{pinfo['zenodo_revel_v13']}`{flip_txt}"
        )

    left, right = st.columns([1.65, 1.0])
    use_af = structure_choice.startswith("AF-")
    pdb_file = "AF-Q14524-F1.pdb" if use_af else "8VYJ.pdb"
    pos_2016 = int(row["pos_2016_calc"])
    in_struct = bool(row["in_af"]) if use_af else bool(row["in_8vyj"])
    active_outcome = str(row[outcome_col])

    with left:
        if (not use_af) and (not in_struct):
            st.warning(
                f"Residue `2016:{pos_2016}` (`{chosen_id}`) is **missing** in cryo-EM `8VYJ`. "
                "Switch **3D Structure** to `AF-Q14524-F1 v6 (AlphaFold)` in the sidebar to see its predicted location."
            )
        pdb_text = cached_read_pdb(pdb_file)
        html = build_structure_viewer_html(
            pdb_text=pdb_text,
            pos_2016=pos_2016,
            variant_label=chosen_id,
            outcome_label=active_outcome,
            is_present_in_structure=in_struct,
            show_deka=show_deka,
            color_by_plddt=use_af,
        )
        components.html(html, height=500)
        color_hex = OUTCOME_COLORS.get(active_outcome, "#0072B2")
        st.caption(
            f"**Shown:** Sphere color marks `{active_outcome}` (`{color_hex}`). Yellow sticks mark the provisional DEKA selectivity filter. "
            + ("Backbone colored by AlphaFold pLDDT (red = low ~50, blue = high ~90)." if use_af else "Backbone: cryo-EM `8VYJ` Chain A.")
        )

    with right:
        st.subheader("Variant Details")
        details = pd.DataFrame(
            [
                ("HGVSp (2015, MANE Select)", str(row["hgvsp_2015"])),
                ("Canonical Q14524 pos (2016)", str(pos_2016)),
                ("CDS change (sheet S1)", str(row["cds"])),
                ("Variant type", str(row["vartype"])),
                ("Brugada cases (EU / JP)", f"{int(row['cases_europe'])} / {int(row['cases_japan'])}"),
                ("Z <= -2 / -3 / -4", f"{bool(row['abnormal_z2'])} / {bool(row['abnormal_z3'])} / {bool(row['abnormal_z4'])}"),
                ("SpliceAI aggregate", f"{row['spliceai_agg']:.4f} ({row['spliceai_label']})"),
                ("Resolved in 8VYJ?", "Yes" if bool(row["in_8vyj"]) else "No (missing)"),
                ("AlphaFold pLDDT (0–100)", f"{row['af_plddt']:.2f}" if pd.notna(row["af_plddt"]) else "N/A"),
                ("AlphaFold RSA (no lipids)", f"{row['af_rsa']:.3f}" if pd.notna(row["af_rsa"]) else "N/A"),
                ("8VYJ RSA (no lipids)", f"{row['cryo_rsa']:.3f}" if pd.notna(row["cryo_rsa"]) else "Missing in 8VYJ"),
                ("8VYJ min dist to DEKA (Å, provisional)", f"{row['cryo_dist_deka_min_A']:.2f}" if pd.notna(row["cryo_dist_deka_min_A"]) else "Missing in 8VYJ"),
                ("AF min dist to DEKA (Å, provisional)", f"{row['af_dist_deka_min_A']:.2f}" if pd.notna(row["af_dist_deka_min_A"]) else "N/A"),
            ],
            columns=["Field", "Value"],
        )
        st.dataframe(details, hide_index=True, use_container_width=True)

    st.subheader("Filtered Variants Table")
    table_cols = [
        "hgvsp_2015", "pos_2016_calc", "region", "vartype",
        "z_pcd_90", "alphamissense_score", "am_outcome",
        "revel_score", "revel_outcome", "spliceai_agg", "in_8vyj", "af_plddt", "cryo_rsa",
    ]
    st.dataframe(filtered[table_cols], hide_index=True, use_container_width=True)


def render_limitations_page(bundle: dict) -> None:
    """Plain-language Limitations page using live counts from bundle."""
    jr = bundle["join_report"]

    n_total = int(jr["tidy_rows"])
    n_missense = int(jr["vartype_counts"]["missense"])
    n_abn = int(jr["abnormal_counts"]["z_le_minus2"])
    n_splice = int(jr["splice_flagged_gt_0_2"])

    st.title("Limitations")

    st.markdown(
        f"1. All `{n_total}` variants came from unrelated patients with Brugada syndrome "
        f"(`{n_abn}` of `{n_total}` are abnormal at `Z <= -2`). These numbers do **not** transfer to general population variants.\n"
        f"2. `n_terminus` and `c_terminus` each have fewer than `30` variants and are descriptive only. "
        f"`linker` has very few abnormal missense variants, and `pore_loop` has very few normal ones, so their confidence intervals are wide.\n"
        f"3. `{n_splice}` missense variants have `SpliceAI > 0.2`. The lab test uses already-spliced cDNA, so it cannot detect RNA splicing defects.\n"
        f"4. The patch-clamp test uses HEK293 cells (not heart cells) and bases its primary Z-score on peak current at `-90 mV` only. "
        f"It misses gain-of-function effects, dominant-negative effects, and subtle gating changes.\n"
        f"5. REVEL was trained on disease-variant databases; AlphaMissense uses population frequency proxies. "
        f"Exact overlap with these `{n_missense}` missense variants is not verified (**NEEDS HUMAN VERIFICATION**)."
    )


def main() -> None:
    render_banner()
    bundle = cached_load_summary()
    df, revel_patches = cached_load_data()
    region_labels = build_region_labels(bundle["join_report"])

    page = st.sidebar.radio(
        "Page",
        options=["Summary", "Variant Explorer", "Limitations"],
        index=0,
    )
    if page == "Summary":
        render_summary_page(bundle)
    elif page == "Variant Explorer":
        render_explorer_page(df, revel_patches, region_labels)
    else:
        render_limitations_page(bundle)

    render_footer()


if __name__ == "__main__":
    main()
