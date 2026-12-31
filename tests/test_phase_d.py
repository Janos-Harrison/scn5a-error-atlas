"""Phase D pytest suite: verify 8VYJ/AlphaFold metadata, numbering, coverage, and tests."""

from __future__ import annotations

import json
from pathlib import Path

import pandas as pd
import pytest

REPO_ROOT = Path(__file__).resolve().parent.parent
PROC_DIR = REPO_ROOT / "data" / "processed"
TABLES_DIR = REPO_ROOT / "results" / "tables"
FIGS_DIR = REPO_ROOT / "results" / "figures"


def test_phase_d_outputs_exist():
    assert (PROC_DIR / "rcsb_8vyj_metadata.json").exists()
    assert (PROC_DIR / "alphafold_q14524_metadata.json").exists()
    assert (PROC_DIR / "variants_with_structure.csv").exists()
    assert (PROC_DIR / "phase_d_structure_report.json").exists()
    assert (TABLES_DIR / "phase_d_structure_coverage.csv").exists()
    assert (TABLES_DIR / "phase_d_error_associations.csv").exists()
    assert (FIGS_DIR / "phase_d_8vyj_coverage.png").exists()
    assert (FIGS_DIR / "phase_d_features_vs_am_errors.png").exists()
    assert (FIGS_DIR / "phase_d_tm_fp_structure_scatter.png").exists()


def test_8vyj_and_alphafold_confirmed_human_nav15():
    with open(PROC_DIR / "rcsb_8vyj_metadata.json", "r", encoding="utf-8") as handle:
        rcsb = json.load(handle)
    with open(PROC_DIR / "alphafold_q14524_metadata.json", "r", encoding="utf-8") as handle:
        af = json.load(handle)

    assert rcsb["rcsb_id"] == "8VYJ"
    assert rcsb["entity1_uniprot_ids"] == ["Q14524"]
    assert rcsb["entity1_organism"] == ["Homo sapiens"]
    assert rcsb["resolution_A"] == [3.6]

    assert af["uniprotAccession"] == "Q14524"
    assert af["gene"] == "SCN5A"
    assert af["uniprotEnd"] == 2016


def test_deka_verification_and_100_percent_ref_aa_match():
    with open(PROC_DIR / "phase_d_structure_report.json", "r", encoding="utf-8") as handle:
        rep = json.load(handle)

    for key in ["cryo_8vyj", "alphafold_q14524"]:
        deka = rep[key]["deka_verification"]
        assert all(info["match"] is True for info in deka.values())

    nv = rep["numbering_verification"]
    assert nv["af_ref_matches_at_pos_2016"] == 243
    assert nv["af_ref_mismatches_at_pos_2016"] == []
    assert nv["cryo_8vyj_ref_matches_at_pos_2016"] == 210
    assert nv["cryo_8vyj_ref_mismatches_at_pos_2016"] == []
    # Confirm catching the Q1077 shift mattered!
    assert nv["af_ref_matches_if_wrongly_using_pos_2015"] < 150


def test_8vyj_coverage_counts_match_structure():
    cov = pd.read_csv(TABLES_DIR / "phase_d_structure_coverage.csv")
    miss_cov = cov.loc[cov["subset"] == "missense_243"].set_index("region")
    assert int(miss_cov.loc["pore_loop", "n_in_8vyj"]) == 92
    assert int(miss_cov.loc["tm_non_pore", "n_in_8vyj"]) == 85
    assert int(miss_cov.loc["linker", "n_in_8vyj"]) == 15
    assert int(miss_cov.loc["linker", "n_missing_8vyj"]) == 21
    assert int(miss_cov.loc["c_terminus", "n_in_8vyj"]) == 7
    assert int(miss_cov.loc["n_terminus", "n_in_8vyj"]) == 11


def test_real_variant_structure_features_and_rsa_burial_signal():
    df = pd.read_csv(PROC_DIR / "variants_with_structure.csv").set_index("hgvsp_2015")
    # p.Lys1418Glu in 2015 numbering = Lys1419 in 2016 numbering (DEKA selectivity filter 'K'!).
    k1418e = df.loc["p.Lys1418Glu"]
    assert int(k1418e["pos_2016_calc"]) == 1419
    assert k1418e["cryo_aa1"] == "K"
    assert k1418e["cryo_dist_deka_min_A"] == pytest.approx(0.0, abs=1e-6)

    # Confirm the tm_non_pore FP burial signal holds in the saved association table.
    err = pd.read_csv(TABLES_DIR / "phase_d_error_associations.csv")
    row = err.loc[
        (err["splice_set"] == "all_missense")
        & (err["scope"] == "tm_non_pore_normal_only")
        & (err["feature"] == "cryo_rsa")
    ].iloc[0]
    assert row["stat_or_median_a"] < row["median_b"]
    assert row["p_value"] < 0.05
