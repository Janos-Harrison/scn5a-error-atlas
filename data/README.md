# Data Directory Guide

Raw third-party datasets are not redistributed in this repository. They stay in `data/raw/`, which is listed in `.gitignore`.

## Required Raw Files

1. Patch-clamp Excel supplement (required for data building and raw-data tests)
   - Source paper: O'Neill et al. (2025), European Heart Journal, DOI: `10.1093/eurheartj/ehaf874`
   - Download page: `https://doi.org/10.1093/eurheartj/ehaf874`
   - File name to save: `Supplemental Data_V2.xlsx`
   - Exact location: `data/raw/Supplemental Data_V2.xlsx`
   - License stated in project setup: CC BY 4.0 (needs human verification against the publisher page).

2. 3D protein structures (required for structure analysis, structure tests, and the 3D viewer)
   - Human Nav1.5 cryo-EM structure `8VYJ` from RCSB PDB:
     - `https://files.rcsb.org/download/8VYJ.cif` -> `data/raw/structures/8VYJ.cif`
     - `https://files.rcsb.org/download/8VYJ.pdb` -> `data/raw/structures/8VYJ.pdb`
   - AlphaFold predicted model `AF-Q14524-F1` (v6) from AlphaFold DB:
     - `https://alphafold.ebi.ac.uk/files/AF-Q14524-F1-model_v6.cif` -> `data/raw/structures/AF-Q14524-F1.cif`
     - `https://alphafold.ebi.ac.uk/files/AF-Q14524-F1-model_v6.pdb` -> `data/raw/structures/AF-Q14524-F1.pdb`
   - Download all four files automatically with:
     ```powershell
     py -m scripts.fetch_phase_d_structures
     ```

3. Optional raw REVEL archive (for re-running the predictor score check from scratch)
   - Source: Zenodo record `7072866` (REVEL v1.3), `https://zenodo.org/records/7072866`
   - File: `revel-v1.3_segments_chrom_03.zip`
   - Exact location: `data/raw/revel/revel-v1.3_segments_chrom_03.zip`
   - Download it and extract the *SCN5A* rows (along with Zenodo metadata) using:
     ```powershell
     py scripts/fetch_phase_b_sources.py
     py scripts/fetch_alphamissense_scn5a.py
     ```
   - License notes and discrepancies for AlphaMissense and REVEL are listed in `DATA_SOURCES.md`.

## Processed Files (`data/processed/`)

Scripts save cleaned tables and metadata JSON files into `data/processed/`. These include:

- `variants_tidy.csv`: one row per studied variant after joining the four Excel sheets.
- `variants_with_structure.csv`: the same table with cryo-EM and AlphaFold features added.
- `phase_a_join_report.json`, `phase_b_audit_report.json`, `phase_c_summary.json`, `phase_d_structure_report.json`: audit summaries saved by the scripts.
- `zenodo_metadata.json`, `rcsb_8vyj_metadata.json`, `alphafold_q14524_metadata.json`: API metadata snapshots for provenance.
- `revel_v13_scn5a.csv` and `alphamissense_scn5a_hg38.tsv`: *SCN5A*-only extracts from the original Zenodo predictor files.