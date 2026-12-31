"""Download human Nav1.5 cryo-EM structure (8VYJ) and AlphaFold model (Q14524).

Saves API metadata JSON files so every citation, resolution, version, and
release date is traceable without guessing.
"""

from __future__ import annotations

import json
from pathlib import Path

import requests

REPO_ROOT = Path(__file__).resolve().parent.parent
STRUCT_DIR = REPO_ROOT / "data" / "raw" / "structures"
PROC_DIR = REPO_ROOT / "data" / "processed"
STRUCT_DIR.mkdir(parents=True, exist_ok=True)
PROC_DIR.mkdir(parents=True, exist_ok=True)

HEADERS = {"User-Agent": "scn5a-error-atlas/0.1 (educational research project)"}


def fetch_json(url: str) -> dict | list:
    resp = requests.get(url, headers=HEADERS, timeout=30)
    resp.raise_for_status()
    return resp.json()


def download_file(url: str, dest: Path) -> None:
    total = 0
    with requests.get(url, headers=HEADERS, timeout=120, stream=True) as resp:
        resp.raise_for_status()
        with open(dest, "wb") as out:
            for chunk in resp.iter_content(chunk_size=256 * 1024):
                if chunk:
                    out.write(chunk)
                    total += len(chunk)
    print(f"Downloaded {total / 1048576:.2f} MB -> {dest}")


def main() -> None:
    # 1. Confirm 8VYJ on RCSB REST API
    print("Querying RCSB for 8VYJ ...")
    entry = fetch_json("https://data.rcsb.org/rest/v1/core/entry/8VYJ")
    entity1 = fetch_json("https://data.rcsb.org/rest/v1/core/polymer_entity/8VYJ/1")
    rcsb_summary = {
        "rcsb_id": entry.get("rcsb_id"),
        "title": entry.get("struct", {}).get("title"),
        "experimental_method": entry.get("exptl", [{}])[0].get("method"),
        "resolution_A": entry.get("rcsb_entry_info", {}).get("resolution_combined"),
        "release_date": entry.get("rcsb_accession_info", {}).get("initial_release_date"),
        "deposit_date": entry.get("rcsb_accession_info", {}).get("deposit_date"),
        "primary_citation": entry.get("rcsb_primary_citation"),
        "entity1_description": entity1.get("rcsb_polymer_entity", {}).get("pdbx_description"),
        "entity1_uniprot_ids": entity1.get("rcsb_polymer_entity_container_identifiers", {}).get("uniprot_ids"),
        "entity1_chains": entity1.get("rcsb_polymer_entity_container_identifiers", {}).get("auth_asym_ids"),
        "entity1_seq_len": entity1.get("entity_poly", {}).get("rcsb_sample_sequence_length"),
        "entity1_organism": [
            s.get("ncbi_scientific_name") for s in entity1.get("rcsb_entity_source_organism", [])
        ],
    }
    with open(PROC_DIR / "rcsb_8vyj_metadata.json", "w", encoding="utf-8") as handle:
        json.dump(rcsb_summary, handle, indent=2)
    print(f"RCSB 8VYJ confirmed: {rcsb_summary['title']} | {rcsb_summary['resolution_A']} A | UniProt={rcsb_summary['entity1_uniprot_ids']}")

    cif_8vyj = STRUCT_DIR / "8VYJ.cif"
    if not cif_8vyj.exists():
        download_file("https://files.rcsb.org/download/8VYJ.cif", cif_8vyj)
    pdb_8vyj = STRUCT_DIR / "8VYJ.pdb"
    if not pdb_8vyj.exists():
        try:
            download_file("https://files.rcsb.org/download/8VYJ.pdb", pdb_8vyj)
        except Exception as exc:
            print(f"8VYJ.pdb unavailable (using CIF): {exc}")

    # 2. Query AlphaFold DB API for human SCN5A (Q14524)
    print("Querying AlphaFold DB for Q14524 ...")
    af_list = fetch_json("https://alphafold.ebi.ac.uk/api/prediction/Q14524")
    af = af_list[0] if isinstance(af_list, list) else af_list
    af_summary = {
        "entryId": af.get("entryId"),
        "gene": af.get("gene"),
        "uniprotAccession": af.get("uniprotAccession"),
        "uniprotDescription": af.get("uniprotDescription"),
        "organismScientificName": af.get("organismScientificName"),
        "uniprotStart": af.get("uniprotStart"),
        "uniprotEnd": af.get("uniprotEnd"),
        "latestVersion": af.get("latestVersion"),
        "modelCreatedDate": af.get("modelCreatedDate"),
        "globalMetricValue": af.get("globalMetricValue"),
        "pdbUrl": af.get("pdbUrl"),
        "cifUrl": af.get("cifUrl"),
    }
    with open(PROC_DIR / "alphafold_q14524_metadata.json", "w", encoding="utf-8") as handle:
        json.dump(af_summary, handle, indent=2)
    print(f"AlphaFold confirmed: {af_summary['entryId']} v{af_summary['latestVersion']} | len={af_summary['uniprotEnd']}")

    if af_summary["pdbUrl"]:
        af_pdb = STRUCT_DIR / "AF-Q14524-F1.pdb"
        if not af_pdb.exists():
            download_file(af_summary["pdbUrl"], af_pdb)
    if af_summary["cifUrl"]:
        af_cif = STRUCT_DIR / "AF-Q14524-F1.cif"
        if not af_cif.exists():
            download_file(af_summary["cifUrl"], af_cif)


if __name__ == "__main__":
    main()
