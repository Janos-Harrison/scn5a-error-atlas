# Data Sources & Licensing

This repository does not redistribute raw third-party datasets. Download the inputs below from their official sources to reproduce the analysis.

## Summary of Sources

| Dataset | Version / ID | Link / DOI | License / Terms |
| --- | --- | --- | --- |
| **O'Neill et al. (2025)** patch-clamp supplement | *Eur. Heart J.* (`Supplemental Data_V2.xlsx`) | [10.1093/eurheartj/ehaf874](https://doi.org/10.1093/eurheartj/ehaf874) | CC BY 4.0 (verify against publisher terms) |
| **AlphaMissense** pre-computed scores | Zenodo `10813168` (`2023-09-19`) | [10.5281/zenodo.10813168](https://zenodo.org/records/10813168) | Metadata lists CC BY 4.0; file header states CC BY-NC-SA 4.0 — treat as non-commercial |
| **REVEL** scores | v1.3 (`2021-05-03`) | [10.5281/zenodo.7072866](https://zenodo.org/records/7072866) | Metadata lists ODC-ODbL; website specifies non-commercial use |
| **Human Nav1.5 cryo-EM structure** | PDB `8VYJ` (`3.6 Å`, `2025-02-12`) | [RCSB PDB 8VYJ](https://www.rcsb.org/structure/8VYJ) | RCSB PDB terms (cite Biswas et al., 2025, [10.1073/pnas.2416181122](https://doi.org/10.1073/pnas.2416181122)) |
| **AlphaFold Nav1.5 model** | `AF-Q14524-F1` v6 (`2025-08-01`) | [AlphaFold DB Q14524](https://alphafold.ebi.ac.uk/entry/Q14524) | AlphaFold DB terms |

## Dataset Notes

- **Primary functional dataset (`data/raw/Supplemental Data_V2.xlsx`):**
  - `S1. SCN5A BrS Cohort`: 253 raw rows reduced to **252 unique variants** after dropping one duplicate entry (`p.Asn1379Lys`, `c.4137C>G`).
  - `S6. IBSGC Variant APC`: Primary outcome is the `Final pCD Z-score (-90)` column (HEK293 hemizygous cDNA automated patch-clamp assay).
  - `S7. Evidence for class`: Source of reported REVEL and AlphaMissense scores and supporting classification thresholds (AlphaMissense `>= 0.792` / `<= 0.169`; REVEL `>= 0.644` / `<= 0.29`).
  - `S3. SpliceAI`: Used for the `Aggregate_SpliceAI` sensitivity check.
  - `gnomAD_v4.1.0_ENST00000423572.7`: Used to obtain GRCh38 coordinates for 154 missense variants during the predictor score audit (3 additional sample variants were mapped via the Ensembl VEP REST API).
- **AlphaMissense (`AlphaMissense_hg38.tsv.gz`):**
  - MD5: `9fd167735f16a1b87da6eb3e4c25fcb5`.
  - Extracted 13,357 *SCN5A* rows (`ENST00000333535.8` / UniProt `Q14524`) into `data/processed/alphamissense_scn5a_hg38.tsv`.
- **REVEL v1.3 (`revel-v1.3_segments_chrom_03.zip`):**
  - MD5: `fcbb46dfde80aa7e6b5d78d388951e81` (verified exact match).
  - Extracted 13,939 rows covering `chr3:38,540,000–38,660,000` (`ENST00000423572`, `ENST00000413689`, `ENST00000333535`) into `data/processed/revel_v13_scn5a.csv`.

## Code License
The analysis code in this repository is licensed under the terms in [`LICENSE`](LICENSE).