"""Phase D structural feature extraction using Biopython.

Extracts verified numbering checks, resolved/missing residue ranges,
Shrake-Rupley solvent-accessible surface area (SASA / RSA), AlphaFold pLDDT,
and 3D distances to the Nav1.5 DEKA selectivity filter.

NOTE:
- DEKA residue positions (372, 898, 1419, 1711 in UniProt Q14524 2016-aa numbering)
  were verified against the atomic coordinates of 8VYJ and AF-Q14524-F1, and are
  marked NEEDS HUMAN VERIFICATION against primary Nav1.5 literature.
- Tien et al. (2013) theoretical maxASA values are marked NEEDS HUMAN VERIFICATION
  against the original PLOS ONE 2013 table.
- SASA is computed on monomer Chain A alone (no lipid membrane, no beta subunits),
  so lipid-facing transmembrane residues appear artificially exposed.
"""

from __future__ import annotations

from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from Bio.PDB import MMCIFParser, is_aa
from Bio.PDB.SASA import ShrakeRupley

# Three-letter to one-letter amino acid codes.
AA3_TO_AA1 = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
    "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I",
    "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P",
    "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
}

# Tien et al. (2013) theoretical maxASA (Å^2) for relative solvent accessibility (RSA).
# NEEDS HUMAN VERIFICATION against Tien et al., PLOS ONE 2013.
TIEN_2013_MAX_ASA = {
    "A": 129.0, "R": 274.0, "N": 195.0, "D": 193.0, "C": 167.0,
    "E": 223.0, "Q": 225.0, "G": 104.0, "H": 224.0, "I": 197.0,
    "L": 201.0, "K": 236.0, "M": 224.0, "F": 240.0, "P": 159.0,
    "S": 155.0, "T": 172.0, "W": 285.0, "Y": 263.0, "V": 174.0,
}

# Human Nav1.5 (SCN5A, Q14524, 2016-aa numbering) DEKA selectivity filter residues.
# NEEDS HUMAN VERIFICATION against primary Nav1.5 literature.
DEKA_POS_2016 = {
    372: "D",
    898: "E",
    1419: "K",
    1711: "A",
}

# Alternatively spliced Gln residue present in canonical Q14524 (2016 aa)
# and absent in MANE Select ENST00000423572 (2015 aa).
Q1077_SPLICE_POS_2016 = 1077


def pos_2015_to_2016(pos_2015: int) -> int:
    """Convert MANE Select 2015-aa coordinate to canonical Q14524 2016-aa coordinate.

    Residues before Q1077 match directly; residues at or after 1077 in 2015
    numbering shift by +1 in 2016 numbering.
    """
    return pos_2015 + 1 if pos_2015 >= Q1077_SPLICE_POS_2016 else pos_2015


def contiguous_ranges(nums: list[int]) -> list[list[int]]:
    """Collapse a sorted list of integers into inclusive [start, end] intervals."""
    if not nums:
        return []
    ordered = sorted(set(nums))
    ranges = []
    start = prev = ordered[0]
    for n in ordered[1:]:
        if n == prev + 1:
            prev = n
        else:
            ranges.append([start, prev])
            start = prev = n
    ranges.append([start, prev])
    return ranges


def load_chain_features(
    cif_path: Path,
    structure_name: str,
    chain_id: str = "A",
    is_alphafold: bool = False,
) -> tuple[pd.DataFrame, dict[str, Any]]:
    """Parse one chain with Biopython and compute per-residue SASA, RSA, pLDDT, and DEKA distances."""
    parser = MMCIFParser(QUIET=True)
    structure = parser.get_structure(structure_name, str(cif_path))
    model = structure[0]
    chain = model[chain_id]

    # Run Shrake-Rupley SASA on the entire structure (chain A standard aa only).
    # Keep only standard amino acids in a fresh copy? Simpler: compute on model,
    # noting ligands/HETATM might exist in 8VYJ. First check HETATM count so we log it transparently!
    het_count = sum(1 for r in chain if not is_aa(r, standard=True))
    sr = ShrakeRupley(probe_radius=1.4, n_points=100)
    sr.compute(chain, level="R")

    # Locate the four DEKA selectivity filter CA atoms and verify their amino acid identities.
    deka_coords: dict[int, np.ndarray] = {}
    deka_check: dict[int, dict[str, Any]] = {}
    res_map: dict[int, Any] = {}
    for res in chain:
        if not is_aa(res, standard=True):
            continue
        resnum = int(res.id[1])
        res_map[resnum] = res
        if resnum in DEKA_POS_2016:
            aa1 = AA3_TO_AA1.get(res.resname.upper(), "?")
            deka_check[resnum] = {
                "expected": DEKA_POS_2016[resnum],
                "observed": aa1,
                "match": aa1 == DEKA_POS_2016[resnum],
            }
            if "CA" in res:
                deka_coords[resnum] = res["CA"].get_coord().astype(float)

    if len(deka_coords) != 4:
        raise ValueError(f"Expected 4 DEKA CA atoms in {structure_name}, found {list(deka_coords.keys())}")
    deka_matrix = np.vstack([deka_coords[p] for p in sorted(deka_coords.keys())])
    deka_centroid = deka_matrix.mean(axis=0)

    # Extract per-residue features.
    rows = []
    for resnum in sorted(res_map.keys()):
        res = res_map[resnum]
        aa3 = res.resname.upper()
        aa1 = AA3_TO_AA1.get(aa3, "?")
        sasa_raw = float(res.sasa) if res.sasa is not None else float("nan")
        max_asa = TIEN_2013_MAX_ASA.get(aa1, float("nan"))
        rsa = sasa_raw / max_asa if max_asa and not np.isnan(sasa_raw) else float("nan")

        if "CA" in res:
            ca_coord = res["CA"].get_coord().astype(float)
            dist_centroid = float(np.linalg.norm(ca_coord - deka_centroid))
            dist_min_deka = float(np.min(np.linalg.norm(deka_matrix - ca_coord, axis=1)))
            bfactor = float(res["CA"].get_bfactor())
        else:
            dist_centroid = float("nan")
            dist_min_deka = float("nan")
            bfactor = float("nan")

        rows.append({
            "pos_2016": resnum,
            "aa3": aa3,
            "aa1": aa1,
            "sasa_A2": sasa_raw,
            "rsa": rsa,
            "dist_deka_centroid_A": dist_centroid,
            "dist_deka_min_A": dist_min_deka,
            "plddt": bfactor if is_alphafold else float("nan"),
            "bfactor": bfactor,
        })

    res_df = pd.DataFrame(rows)
    resolved = set(res_df["pos_2016"].tolist())
    missing = [p for p in range(1, 2017) if p not in resolved]
    summary = {
        "structure_name": structure_name,
        "chain_id": chain_id,
        "non_standard_or_het_residues_in_chain": int(het_count),
        "resolved_count": int(len(resolved)),
        "missing_count_of_2016": int(len(missing)),
        "missing_ranges_2016": contiguous_ranges(missing),
        "deka_verification": deka_check,
        "deka_centroid_xyz": [round(float(x), 3) for x in deka_centroid],
    }
    return res_df, summary
