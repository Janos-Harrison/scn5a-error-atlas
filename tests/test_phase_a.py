"""Phase A pytest suite using REAL rows from Supplemental Data_V2.xlsx."""

from __future__ import annotations

import sys
from pathlib import Path

import pytest

REPO_ROOT = Path(__file__).resolve().parent.parent
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from src.scn5a_parser import assign_region, build_tidy_table, load_config, parse_hgvsp

RAW_EXCEL = REPO_ROOT / "data" / "raw" / "Supplemental Data_V2.xlsx"
requires_raw_excel = pytest.mark.skipif(
    not RAW_EXCEL.exists(),
    reason="Requires data/raw/Supplemental Data_V2.xlsx (see data/README.md).",
)


@pytest.fixture(scope="module")
def config():
    return load_config(REPO_ROOT / "config.yaml")


@pytest.fixture(scope="module")
def phase_a_data(config):
    return build_tidy_table(config)


@requires_raw_excel
def test_raw_and_deduplicated_counts(phase_a_data):
    tidy, report = phase_a_data
    assert report["s1_rows_raw"] == 253
    assert report["s1_rows_after_dedup"] == 252
    assert len(tidy) == 252
    assert report["vartype_counts"] == {"missense": 243, "inframe_indel": 9}


@requires_raw_excel
def test_duplicate_asn1379lys_handled_explicitly(phase_a_data):
    tidy, report = phase_a_data
    assert len(report["s1_rows_dropped"]) == 1
    assert report["s1_rows_dropped"][0]["hgvsp_2015"] == "p.Asn1379Lys"
    assert report["s1_rows_dropped"][0]["CDS"] == "c.4137C>G"

    kept = tidy.loc[tidy["hgvsp_2015"] == "p.Asn1379Lys"]
    assert len(kept) == 1
    assert kept.iloc[0]["cds"] == "c.4137C>A"


@requires_raw_excel
def test_zero_unmatched_rows_across_all_joins(phase_a_data):
    _, report = phase_a_data
    for sheet_name, info in report["unmatched"].items():
        assert info["in_s1_only"] == [], f"Rows in S1 missing from {sheet_name}"
        assert info[f"in_{sheet_name}_only"] == [], f"Rows in {sheet_name} missing from S1"


@requires_raw_excel
def test_real_variant_s1_2016_typo_caught(phase_a_data):
    """Row 16 of S1 has p.Leu136Pro copied into the 2016 column for c.452A>G (p.His151Arg)."""
    tidy, report = phase_a_data
    anomalies = report["hgvsp_2016_anomalies"]
    assert len(anomalies) == 1
    assert anomalies[0]["hgvsp_2015"] == "p.His151Arg"
    assert anomalies[0]["hgvsp_2016"] == "p.Leu136Pro"
    assert anomalies[0]["cds"] == "c.452A>G"

    row = tidy.loc[tidy["hgvsp_2015"] == "p.His151Arg"].iloc[0]
    assert row["pos_2015"] == 151
    assert row["region"] == "tm_non_pore"


@requires_raw_excel
def test_real_rows_spot_checks(phase_a_data):
    tidy, _ = phase_a_data
    by_id = tidy.set_index("hgvsp_2015")

    # N-terminus normal variant where REVEL (0.657) and AM (0.0937) disagree.
    r18q = by_id.loc["p.Arg18Gln"]
    assert r18q["z_pcd_90"] == pytest.approx(1.64758, abs=1e-5)
    assert r18q["alphamissense_score"] == pytest.approx(0.0937, abs=1e-4)
    assert r18q["revel_score"] == pytest.approx(0.657, abs=1e-3)
    assert r18q["spliceai_agg"] == pytest.approx(0.0, abs=1e-6)
    assert r18q["region"] == "n_terminus"
    assert bool(r18q["abnormal_z2"]) is False
    assert bool(r18q["splice_flagged"]) is False

    # N-terminus abnormal + splice-flagged variant.
    r104w = by_id.loc["p.Arg104Trp"]
    assert r104w["z_pcd_90"] == pytest.approx(-6.17281, abs=1e-5)
    assert r104w["alphamissense_score"] == pytest.approx(0.8831, abs=1e-4)
    assert r104w["revel_score"] == pytest.approx(0.95, abs=1e-3)
    assert r104w["spliceai_agg"] == pytest.approx(0.3604, abs=1e-4)
    assert bool(r104w["abnormal_z2"]) is True
    assert bool(r104w["splice_flagged"]) is True

    # Linker boundary variant right below Z = -2.
    c683g = by_id.loc["p.Cys683Gly"]
    assert c683g["z_pcd_90"] == pytest.approx(-2.03342, abs=1e-5)
    assert c683g["region"] == "linker"
    assert bool(c683g["abnormal_z2"]) is True

    # Last residue of MANE Select isoform (2015).
    v2015e = by_id.loc["p.Val2015Glu"]
    assert v2015e["pos_2015"] == 2015
    assert v2015e["region"] == "c_terminus"
    assert v2015e["z_pcd_90"] == pytest.approx(-3.85631, abs=1e-5)
    assert bool(v2015e["abnormal_z3"]) is True
    assert bool(v2015e["abnormal_z4"]) is False

    # First in-frame indel in S1.
    indel = by_id.loc["p.Leu236_Lys237delinsProTrp"]
    assert indel["vartype"] == "inframe_indel"
    assert indel["pos_2015"] == 236
    assert indel["region"] == "tm_non_pore"
    assert bool(indel["has_alphamissense"]) is False
    assert bool(indel["has_revel"]) is False


@requires_raw_excel
def test_reproduced_functional_and_regional_counts(phase_a_data):
    tidy, report = phase_a_data
    ab = report["abnormal_counts"]
    assert ab["z_le_minus2"] == 147  # Note: paper text states 146; logged discrepancy.
    assert ab["z_le_minus3"] == 125
    assert ab["z_le_minus4"] == 101
    assert ab["z_gt_minus2"] == 105

    # Nested thresholds check.
    assert (tidy.loc[tidy["abnormal_z4"], "abnormal_z3"]).all()
    assert (tidy.loc[tidy["abnormal_z3"], "abnormal_z2"]).all()

    # Exact regional counts matching the paper.
    by_reg = {row["region"]: row for row in report["region_counts"]}
    assert by_reg["pore_loop"]["n"] == 94
    assert by_reg["pore_loop"]["abnormal_z2"] == 80
    assert by_reg["linker"]["n"] == 38
    assert by_reg["linker"]["normal_z2"] == 31
    assert by_reg["c_terminus"]["n"] == 18
    assert by_reg["c_terminus"]["normal_z2"] == 13
    assert by_reg["tm_non_pore"]["n"] == 90
    assert by_reg["n_terminus"]["n"] == 12


@requires_raw_excel
def test_numeric_z_matches_excel_equiv_label(phase_a_data):
    tidy, _ = phase_a_data
    is_ps3 = tidy["paper_functional_equiv"].astype(str).str.startswith("PS3")
    assert (is_ps3 == tidy["abnormal_z2"]).all()


@requires_raw_excel
def test_no_missing_core_fields_and_exact_indel_missingness(phase_a_data):
    tidy, _ = phase_a_data
    assert tidy["z_pcd_90"].notna().all()
    assert tidy["region"].notna().all()
    assert tidy["spliceai_agg"].notna().all()

    missing_am = tidy.loc[~tidy["has_alphamissense"], "vartype"]
    missing_rv = tidy.loc[~tidy["has_revel"], "vartype"]
    assert len(missing_am) == 9
    assert len(missing_rv) == 9
    assert (missing_am == "inframe_indel").all()
    assert (missing_rv == "inframe_indel").all()


def test_region_boundary_priority_and_edges(config):
    regs = config["regions_2015"]
    assert assign_region(1, regs) == "n_terminus"
    assert assign_region(131, regs) == "n_terminus"
    assert assign_region(132, regs) == "tm_non_pore"
    # Pore loop must override tm_non_pore.
    assert assign_region(273, regs) == "pore_loop"
    assert assign_region(389, regs) == "pore_loop"
    assert assign_region(390, regs) == "tm_non_pore"
    assert assign_region(410, regs) == "tm_non_pore"
    assert assign_region(411, regs) == "linker"
    assert assign_region(1771, regs) == "tm_non_pore"
    assert assign_region(1772, regs) == "c_terminus"
    assert assign_region(2015, regs) == "c_terminus"


def test_parse_hgvsp_handles_real_variants():
    assert parse_hgvsp("p.Arg18Gln")["pos_2015"] == 18
    assert parse_hgvsp("p.Arg18Gln")["ref_aa1"] == "R"
    assert parse_hgvsp("p.Arg18Gln")["alt_aa1"] == "Q"
    assert parse_hgvsp("p.Phe393del")["pos_2015"] == 393
    assert parse_hgvsp("p.Phe393del")["is_missense_syntax"] is False
    assert parse_hgvsp("p.Leu236_Lys237delinsProTrp")["pos_2015"] == 236
