"""Phase C pytest suite: verify benchmark tables, controls, and simulations."""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

REPO_ROOT = Path(__file__).resolve().parent.parent
TABLES_DIR = REPO_ROOT / "results" / "tables"
FIGS_DIR = REPO_ROOT / "results" / "figures"
PROC_DIR = REPO_ROOT / "data" / "processed"


def test_phase_c_outputs_exist():
    expected_tables = [
        "benchmark_metrics.csv",
        "confusion_tables.csv",
        "calibration_bins.csv",
        "permutation_tests.csv",
        "power_simulation.csv",
        "revel_s7_vs_zenodo_sensitivity.csv",
    ]
    for name in expected_tables:
        assert (TABLES_DIR / name).exists(), f"Missing table {name}"

    expected_figs = [
        "regional_auc_forest.png",
        "calibration_plots.png",
        "power_simulation_ci_width.png",
        "regional_error_breakdown.png",
    ]
    for name in expected_figs:
        assert (FIGS_DIR / name).exists(), f"Missing figure {name}"

    assert (PROC_DIR / "phase_c_summary.json").exists()


def test_splice_control_counts_and_cutoffs():
    m = pd.read_csv(TABLES_DIR / "benchmark_metrics.csv")
    am_all = m.loc[(m["model"] == "alphamissense") & (m["splice_set"] == "all_missense") & (m["scope"] == "overall")]
    am_nos = m.loc[(m["model"] == "alphamissense") & (m["splice_set"] == "no_splice_flagged") & (m["scope"] == "overall")]

    assert set(am_all["z_cutoff"]) == {"Z<=-2", "Z<=-3", "Z<=-4"}
    assert int(am_all.loc[am_all["z_cutoff"] == "Z<=-2", "n"].iloc[0]) == 243
    assert int(am_nos.loc[am_nos["z_cutoff"] == "Z<=-2", "n"].iloc[0]) == 215
    assert int(am_all.loc[am_all["z_cutoff"] == "Z<=-2", "n_abnormal"].iloc[0]) == 139
    assert int(am_nos.loc[am_nos["z_cutoff"] == "Z<=-2", "n_abnormal"].iloc[0]) == 121


def test_small_n_regions_marked_descriptive_only():
    m = pd.read_csv(TABLES_DIR / "benchmark_metrics.csv")
    sub = m.loc[(m["model"] == "alphamissense") & (m["z_cutoff"] == "Z<=-2") & (m["splice_set"] == "all_missense")]
    by_scope = sub.set_index("scope")
    assert bool(by_scope.loc["c_terminus", "descriptive_only"]) is True
    assert bool(by_scope.loc["n_terminus", "descriptive_only"]) is True
    assert bool(by_scope.loc["pore_loop", "descriptive_only"]) is False
    assert bool(by_scope.loc["tm_non_pore", "descriptive_only"]) is False
    assert bool(by_scope.loc["linker", "descriptive_only"]) is False


def test_confusion_tables_sum_to_region_n():
    c = pd.read_csv(TABLES_DIR / "confusion_tables.csv")
    total_check = c["TP"] + c["FN"] + c["indet_abnormal"] + c["FP"] + c["TN"] + c["indet_normal"]
    assert (total_check == c["n"]).all()
    assert (c["TP"] + c["FN"] + c["indet_abnormal"] == c["n_abnormal"]).all()
    assert (c["FP"] + c["TN"] + c["indet_normal"] == c["n_normal"]).all()


def test_baselines_present_and_revel_sensitivity_captures_phe2003leu():
    m = pd.read_csv(TABLES_DIR / "benchmark_metrics.csv")
    models = set(m["model"].unique())
    assert models == {"alphamissense", "revel_s7", "hydropathy_delta", "region_only_oof"}

    sens = pd.read_csv(TABLES_DIR / "revel_s7_vs_zenodo_sensitivity.csv").set_index("scope")
    # Patching p.Phe2003Leu (0.308 -> 0.290) moves 1 normal c_terminus variant from indet to TN.
    assert int(sens.loc["overall", "TN_s7"]) == 2
    assert int(sens.loc["overall", "TN_zenodo_4_patched"]) == 3
    assert int(sens.loc["c_terminus", "TN_s7"]) == 1
    assert int(sens.loc["c_terminus", "TN_zenodo_4_patched"]) == 2


def test_permutation_pvalues_valid_and_disclaimer_present():
    p = pd.read_csv(TABLES_DIR / "permutation_tests.csv")
    valid = p["perm_p_two_sided"].dropna()
    assert (valid > 0.0).all()
    assert (valid <= 1.0).all()
    assert (p["interpretation_note"].str.contains("NOT structural mechanism")).all()

    # Check the key tm_non_pore AlphaMissense specificity collapse result.
    row = p.loc[
        (p["splice_set"] == "all_missense")
        & (p["model"] == "alphamissense")
        & (p["region"] == "tm_non_pore")
        & (p["metric"] == "spec_called")
    ].iloc[0]
    assert row["region_value"] == pytest.approx(5 / 28, abs=1e-6)
    assert row["perm_p_two_sided"] < 0.001


def test_power_simulation_fractions_and_ci_width_trend():
    pw = pd.read_csv(TABLES_DIR / "power_simulation.csv")
    assert set(pw["fraction"].unique()) == {0.25, 0.5, 0.75, 1.0}

    # For tm_non_pore (large balanced region), CI width should strictly shrink from 25% -> 100%.
    sub = pw.loc[
        (pw["splice_set"] == "all_missense")
        & (pw["model"] == "alphamissense")
        & (pw["region"] == "tm_non_pore")
    ].sort_values("fraction")
    widths = sub["spec_all_mean_wilson_width"].to_numpy()
    assert widths[0] > widths[1] > widths[2] > widths[3]
    assert widths[3] < 0.30
