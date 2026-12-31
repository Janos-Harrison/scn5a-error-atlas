"""Verify every number in README.md and app.py against repo data.

Reads:
  - results/tables/*.csv
  - data/processed/*.json
  - config.yaml
  - ALLOWED_IDS (built-in list of non-result IDs: DOIs, years, IDs, transcript numbering)

Fails loudly (exit code 1) if any number cannot be traced to one of those sources.

Run from the repository root on Windows PowerShell:
    py scripts/check_numbers.py
"""

from __future__ import annotations

import ast
import json
import math
import re
import sys
from pathlib import Path
from typing import Any

import pandas as pd
import yaml

REPO_ROOT = Path(__file__).resolve().parent.parent

# Regex matching numeric tokens (integers, decimals, comma-separated numbers, optional minus sign).
NUM_RE = re.compile(r"(?<![A-Za-z0-9_])[-−]?\d[\d,]*(?:\.\d+)?(?![A-Za-z0-9_])")
# Patterns stripped before scanning because they are URLs, DOIs, comments, filenames, or IDs.
STRIP_PATTERNS = [
    re.compile(r"<!--.*?-->", re.DOTALL),
    re.compile(r"https?://\S+"),
    re.compile(r"\b10\.\d{4,9}/\S+"),
    re.compile(r"\b\d{4}-\d{2}-\d{2}\b"),
    re.compile(r"\bc\.\d+[A-Za-z0-9_>]+"),
    re.compile(r"\bp\.[A-Z][a-z]{2}\d+[A-Za-z0-9_]+"),
    re.compile(r"\bENST\d+(?:\.\d+)?\b"),
    re.compile(r"\bAF-Q\d+-F\d+\b"),
    re.compile(r"\bQ\d{4,6}\b"),
    re.compile(r"\b8VYJ\b"),
    re.compile(r"\bNav\d+\.\d+\b"),
    re.compile(r"\bSCN5A\b"),
    re.compile(r"\bS[1-9]\b"),
    re.compile(r"\bv\d+(?:\.\d+)?\b"),
    re.compile(r"\b3Dmol(?:\.js)?\b|\bpy3Dmol\b|\b3D\b"),
    re.compile(r"\bCC BY(?:-NC-SA)? 4\.0\b"),
    re.compile(r"\bchr\d+(?::[\d,–-]+)?"),
    re.compile(r"#[0-9A-Fa-f]{3,6}\b"),
    re.compile(r"\b\d+px\b"),
]


def collect_numbers_from_obj(obj: Any, pool: set[float]) -> None:
    """Recursively collect every numeric value from a JSON/YAML object."""
    if isinstance(obj, bool):
        return
    if isinstance(obj, (int, float)):
        if not math.isnan(float(obj)) and not math.isinf(float(obj)):
            pool.add(float(obj))
            pool.add(abs(float(obj)))
    elif isinstance(obj, list):
        for item in obj:
            collect_numbers_from_obj(item, pool)
    elif isinstance(obj, dict):
        for val in obj.values():
            collect_numbers_from_obj(val, pool)


# Non-result identifiers only (NEVER add result counts, scores, p-values, or percentages).
ALLOWED_IDS: set[str] = {
    # Publication / release years and dates
    "2013", "2015", "2016", "2021", "2023", "2025", "2026",
    # Zenodo IDs and cryo-EM resolution
    "10813168", "7072866", "3.6",
    # Provisional DEKA selectivity filter residue positions (Q14524 2016 numbering)
    "372", "898", "1419", "1711",
    # Standard statistical / display constants (not project results)
    "95", "0.5", "1.0", "0.0", "100", "50", "90", "-90",
}


def build_allowed_ids() -> set[str]:
    """Return allowed non-result identifier tokens plus normalized float strings."""
    allowed = set(ALLOWED_IDS)
    for tok in list(ALLOWED_IDS):
        try:
            allowed.add(str(float(tok.replace(",", ""))))
        except ValueError:
            pass
    return allowed


def build_reference_pool() -> set[float]:
    """Collect all traceable numeric values from results/, data/processed/, and config.yaml."""
    pool: set[float] = set()

    # 1. results/tables/*.csv
    for csv_path in sorted((REPO_ROOT / "results" / "tables").glob("*.csv")):
        df = pd.read_csv(csv_path)
        for col in df.select_dtypes(include=["number"]).columns:
            for val in df[col].dropna().to_numpy():
                fv = float(val)
                if not math.isnan(fv) and not math.isinf(fv):
                    pool.add(fv)
                    pool.add(abs(fv))
        # Also allow common simple sums/ratios appearing in confusion tables (e.g. TP+FN, TN+FP).
        if {"TP", "FN", "TN", "FP"}.issubset(df.columns):
            for _, row in df.iterrows():
                pool.add(float(row["TP"] + row["FN"]))
                pool.add(float(row["TN"] + row["FP"]))

    # 2. data/processed/*.json
    for json_path in sorted((REPO_ROOT / "data" / "processed").glob("*.json")):
        with open(json_path, "r", encoding="utf-8") as handle:
            collect_numbers_from_obj(json.load(handle), pool)

    # Derived counts strictly calculated from loaded JSONs (no magic numbers):
    with open(REPO_ROOT / "data" / "processed" / "phase_b_audit_report.json", "r", encoding="utf-8") as handle:
        ba = json.load(handle)
    pool.add(float(ba["alphamissense_scored"] - ba["extended_checked_n"]))  # unaudited count (86)
    pool.add(float(len(ba["extended_revel_mismatches"])))  # mismatch count (4)
    abn_indels = sum(1 for x in ba["missing_indels"] if float(x["z_pcd_90"]) <= -2.0)
    pool.add(float(abn_indels))  # abnormal indels (8)
    pool.add(float(len(ba["missing_indels"])))  # missing indels (9)

    # 3. config.yaml
    with open(REPO_ROOT / "config.yaml", "r", encoding="utf-8") as handle:
        collect_numbers_from_obj(yaml.safe_load(handle), pool)

    return pool


def extract_app_user_strings(app_path: Path) -> list[tuple[int, str]]:
    """Extract string literals inside UI calls in app.py (skips formatting code)."""
    tree = ast.parse(app_path.read_text(encoding="utf-8"), filename=str(app_path))
    ui_funcs = {"title", "write", "markdown", "caption", "info", "warning", "subheader", "header", "metric", "expander", "radio", "checkbox", "multiselect", "selectbox"}
    items: list[tuple[int, str]] = []
    for node in ast.walk(tree):
        if isinstance(node, ast.Call):
            fn = node.func.attr if isinstance(node.func, ast.Attribute) else None
            if fn in ui_funcs:
                for arg in list(node.args) + [kw.value for kw in node.keywords]:
                    if isinstance(arg, ast.Constant) and isinstance(arg.value, str):
                        items.append((getattr(arg, "lineno", 0), arg.value))
                    elif isinstance(arg, ast.JoinedStr):
                        # Only check literal text fragments (values inside {...} come live from DataFrames).
                        for part in arg.values:
                            if isinstance(part, ast.Constant) and isinstance(part.value, str):
                                items.append((getattr(part, "lineno", 0), part.value))
    return items


def matches_pool(num_str: str, val: float, pool: set[float]) -> bool:
    """Return True if val matches any traceable value at the precision printed in the text."""
    # Exact match shortcut.
    if val in pool or abs(val) in pool:
        return True
    # Rounding tolerance based on decimal places displayed in text.
    clean = num_str.replace(",", "").replace("−", "-")
    if "." in clean:
        decimals = len(clean.split(".")[1])
        tol = 0.51 * (10 ** (-decimals))
        # Also allow percentage-rounded values stored as proportions (e.g. 58% <-> 0.583).
        return any(abs(val - p) <= tol or abs(val / 100.0 - p) <= tol for p in pool)
    else:
        # Integers: allow exact match (already checked) or integer rounding only for percentages like '58%'.
        if any(abs(val - p * 100.0) <= 0.51 for p in pool if 0.0 <= p <= 1.0):
            return True
        return False


def scan_lines(label: str, lines: list[tuple[int, str]], pool: set[float], allowed: set[str]) -> list[str]:
    """Scan (line_no, text) tuples and return human-readable errors for untraceable numbers."""
    errors: list[str] = []
    # Keep track of simple Markdown ordered list prefixes like '1. ' at line start.
    list_prefix_re = re.compile(r"^\s*\d+\.\s+")
    for lineno, raw_line in lines:
        cleaned = raw_line
        # Ignore Markdown numbered-list markers at the start of a line.
        cleaned = list_prefix_re.sub("", cleaned)
        for rx in STRIP_PATTERNS:
            cleaned = rx.sub(" ", cleaned)
        # Skip pure small prose indices inside '<!-- ... -->' or headings? Already stripped comments.
        for match in NUM_RE.finditer(cleaned):
            tok = match.group(0)
            norm = tok.replace(",", "").replace("−", "-")
            if tok in allowed or norm in allowed:
                continue
            try:
                val = float(norm)
            except ValueError:
                continue
            if str(val) in allowed:
                continue
            if val in (0.0, 1.0, 2.0, 3.0, 4.0) and not ("." in norm):
                # Wait: still verify even small integers exist in pool! (All of 0..4 are in pool/config.)
                pass
            if not matches_pool(tok, val, pool):
                errors.append(f"{label}:{lineno}: untraced number {tok!r} in -> {raw_line.strip()[:120]}")
    return errors


def main() -> int:
    allowed = build_allowed_ids()
    pool = build_reference_pool()

    all_errors: list[str] = []
    for doc_name in ["README.md"]:
        doc_path = REPO_ROOT / doc_name
        lines = []
        raw_text = doc_path.read_text(encoding="utf-8")
        # Remove multiline HTML comments before line splitting.
        raw_text = re.sub(r"<!--.*?-->", "", raw_text, flags=re.DOTALL)
        for i, line in enumerate(raw_text.splitlines(), 1):
            lines.append((i, line))
        all_errors.extend(scan_lines(doc_name, lines, pool, allowed))

    app_lines = extract_app_user_strings(REPO_ROOT / "app.py")
    all_errors.extend(scan_lines("app.py", app_lines, pool, allowed))

    if all_errors:
        print(f"FAIL: Found {len(all_errors)} untraced number(s):")
        for err in all_errors:
            print(f"  - {err}")
        return 1

    print(
        f"PASS: Every number in README.md and app.py UI text "
        f"matched results/, data/processed/, config.yaml, or built-in ALLOWED_IDS "
        f"(pool={len(pool)} values, allow-list={len(allowed)} tokens)."
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
