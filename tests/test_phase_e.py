"""Phase E smoke & helper tests for the Streamlit + py3Dmol app."""

from __future__ import annotations

from pathlib import Path

from streamlit.testing.v1 import AppTest

from scripts import fetch_phase_d_structures
from src.app_helpers import build_structure_viewer_html, filter_variants, load_app_data

REPO_ROOT = Path(__file__).resolve().parent.parent
RAW_8VYJ_PDB = REPO_ROOT / "data" / "raw" / "structures" / "8VYJ.pdb"


def _ensure_raw_8vyj_pdb() -> Path:
    if not RAW_8VYJ_PDB.exists():
        fetch_phase_d_structures.main()
    return RAW_8VYJ_PDB


def test_app_helpers_load_and_filter():
    df, patches = load_app_data(REPO_ROOT)
    assert len(df) == 252
    assert "p.Phe2003Leu" in patches

    # Filter to tm_non_pore AlphaMissense false positives (all vs non-splice).
    fp_all = filter_variants(df, "am_outcome", ["tm_non_pore"], ["FP"], exclude_splice_flagged=False)
    fp_nos = filter_variants(df, "am_outcome", ["tm_non_pore"], ["FP"], exclude_splice_flagged=True)
    assert len(fp_all) == 23
    assert len(fp_nos) == 22


def test_py3dmol_html_builds_for_resolved_and_missing_variant():
    pdb_path = _ensure_raw_8vyj_pdb()
    pdb_text = pdb_path.read_text(encoding="utf-8")
    html_res = build_structure_viewer_html(
        pdb_text=pdb_text,
        pos_2016=1419,
        variant_label="p.Lys1418Glu",
        outcome_label="TP",
        is_present_in_structure=True,
    )
    assert "3Dmol" in html_res or "3dmol" in html_res.lower()
    assert "p.Lys1418Glu" in html_res

    html_miss = build_structure_viewer_html(
        pdb_text=pdb_text,
        pos_2016=1064,
        variant_label="p.Glu1064del",
        outcome_label="no_score",
        is_present_in_structure=False,
    )
    assert len(html_miss) > 500


def test_streamlit_app_renders_without_exception():
    at = AppTest.from_file(str(REPO_ROOT / "app.py"), default_timeout=20)
    at.run()
    assert not at.exception, f"App raised exception: {at.exception}"
    # Confirm footer data versions exist in captions.
    caption_texts = [c.value for c in at.caption]
    assert any("8VYJ" in t and "10813168" in t and "7072866" in t for t in caption_texts)