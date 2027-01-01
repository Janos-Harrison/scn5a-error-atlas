# Data Directory Guide

`data/raw/Supplemental Data_V2.xlsx` is included directly in this repository under the Creative Commons Attribution 4.0 International license (CC BY 4.0) from O'Neill et al. (DOI: `10.1093/eurheartj/ehaf874`). Other large or external raw downloads remain in `data/raw/` (ignored by `.gitignore` except for `Supplemental Data_V2.xlsx`) and can be fetched via the project scripts.

## Raw Files (`data/raw/`)

1. Patch-clamp Excel supplement (included in repository for immediate data building and raw-data tests)
  - Source paper: O'Neill et al. (2025), *European Heart Journal*, DOI: `10.1093/eurheartj/ehaf874`
  - Source page: `https://doi.org/10.1093/eurheartj/ehaf874`
  - File name: `Supplemental Data_V2.xlsx`
  - Exact location: `data/raw/Supplemental Data_V2.xlsx`
  - License: CC BY 4.0 (`https://creativecommons.org/licenses/by/4.0/`) — verified against publisher open-access notice; requires attribution when reused or redistributed.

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