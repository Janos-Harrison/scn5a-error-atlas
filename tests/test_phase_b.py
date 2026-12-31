"""Phase B pytest suite: verify Zenodo predictor extracts and audit results."""

from __future__ import annotations

import json
from pathlib import Path

import pandas as pd
import pytest

REPO_ROOT = Path(__file__).resolve().parent.parent
PROC_DIR = REPO_ROOT / "data" / "processed"


def test_phase_b_outputs_exist():
    assert (PROC_DIR / "zenodo_metadata.json").exists()
    assert (PROC_DIR / "revel_v13_scn5a.csv").exists()
    assert (PROC_DIR / "alphamissense_scn5a_hg38.tsv").exists()
    assert (PROC_DIR / "phase_b_sample10.csv").exists()
    assert (PROC_DIR / "phase_b_audit_report.json").exists()


def test_zenodo_metadata_records_and_licenses():
    with open(PROC_DIR / "zenodo_metadata.json", "r", encoding="utf-8") as handle:
        meta = json.load(handle)

    assert meta["10813168"]["doi"] == "10.5281/zenodo.10813168"
    assert meta["10813168"]["license"]["id"] == "cc-by-4.0"

    assert meta["7072866"]["doi"] == "10.5281/zenodo.7072866"
    assert meta["7072866"]["version"] == "1.3"
    assert meta["7072866"]["license"]["id"] == "odc-odbl"


def test_alphamissense_header_license_contradiction_captured():
    with open(PROC_DIR / "phase_b_audit_report.json", "r", encoding="utf-8") as handle:
        report = json.load(handle)

    header_text = "\n".join(report["alphamissense_header_comments"])
    assert "CC BY-NC-SA 4.0" in header_text
    assert report["alphamissense_transcript_ids"] == ["ENST00000333535.8"]
    assert report["alphamissense_uniprot_ids"] == ["Q14524"]


def test_sample10_and_extended_audit_counts():
    sample10 = pd.read_csv(PROC_DIR / "phase_b_sample10.csv")
    with open(PROC_DIR / "phase_b_audit_report.json", "r", encoding="utf-8") as handle:
        report = json.load(handle)

    assert len(sample10) == 10
    assert (sample10["am_diff"] < 1e-6).sum() == 10
    assert (sample10["revel_diff"] < 1e-6).sum() == 8

    assert report["extended_checked_n"] == 157
    assert report["extended_am_exact_matches"] == 157
    assert report["extended_revel_exact_matches"] == 153
    assert len(report["extended_revel_mismatches"]) == 4


def test_four_revel_mismatches_and_phe2003leu_threshold_flip():
    with open(PROC_DIR / "phase_b_audit_report.json", "r", encoding="utf-8") as handle:
        report = json.load(handle)

    mism = {row["hgvsp_2015"]: row for row in report["extended_revel_mismatches"]}
    assert set(mism.keys()) == {"p.Met438Leu", "p.Phe733Leu", "p.Gly1040Arg", "p.Phe2003Leu"}

    assert mism["p.Phe2003Leu"]["s7_revel"] == pytest.approx(0.308)
    assert mism["p.Phe2003Leu"]["zenodo_revel_v13"] == pytest.approx(0.290)
    assert mism["p.Phe2003Leu"]["flips_supporting_call"] is True


def test_nine_missing_indels_reported():
    with open(PROC_DIR / "phase_b_audit_report.json", "r", encoding="utf-8") as handle:
        report = json.load(handle)

    assert report["alphamissense_scored"] == 243
    assert report["revel_scored"] == 243
    assert len(report["missing_indels"]) == 9
    assert all(row["vartype"] == "inframe_indel" for row in report["missing_indels"])
