# Methods

This document summarizes the analytical workflow used to generate the tables, figures, and app data in this repository. All file paths, thresholds, protein region boundaries, and random seeds (`seed = 42`) are defined in [`config.yaml`](config.yaml).

**Scope:** Loss-of-function analysis relevant to Brugada syndrome only. Intended for research and education.

---

## 1. Cohort Assembly & Region Mapping
*Scripts: `src/scn5a_parser.py`, `scripts/run_phase_a.py`*

- **Input sheets:** Loaded four sheets from `data/raw/Supplemental Data_V2.xlsx`—`S1. SCN5A BrS Cohort` (header row 2), `S6. IBSGC Variant APC` (header row 3), `S7. Evidence for class` (header row 2), and `S3. SpliceAI` (header row 2).
- **Deduplication:** In `S1`, `p.Asn1379Lys` appeared twice (`c.4137C>G` and `c.4137C>A`). Because cell `A1` notes that only `c.4137C>A` was studied, `c.4137C>G` was removed explicitly, yielding **252 unique variants** (243 missense, 9 in-frame indels).
- **Joining:** Whitespace-trimmed HGVSp keys were merged one-to-one across all four sheets using the standard 2015-residue transcript (`ENST00000423572`) with 0 unmatched rows. This avoids a copy-paste typo in the older 2016 column of `S1` (row 16 lists `p.Leu136Pro` for `p.His151Arg`).
- **Protein regions (2015 numbering):** Each residue `1–2015` was assigned to exactly one region, checking `pore_loop` first so it is not shadowed by the broader transmembrane ranges:
  - `pore_loop`: `273–389`, `862–912`, `1356–1444`, `1679–1743`
  - `tm_non_pore`: `132–410`, `718–938`, `1206–1469`, `1528–1771`
  - `n_terminus`: `1–131`
  - `linker`: `411–717`, `939–1205`, `1470–1527`
  - `c_terminus`: `1772–2015`

## 2. Functional Cutoffs & Splicing Flags
- **Primary outcome:** Peak current density (pCD) Z-score from `S6` (`Final pCD Z-score (-90)` / `Primary analysis`), computed by O'Neill et al. (2025) relative to benign control variants so that negative values indicate reduced peak sodium current (loss of function). Variants with **`Z <= -2`** were classified as abnormal (`147/252` total; `139/243` missense). Sensitivity flags were also recorded for `Z <= -3` (`125/252`) and `Z <= -4` (`101/252`).
- **Splicing risk:** Variants with **`Aggregate_SpliceAI > 0.2`** (`28/252`, all missense; column spelled `Aggregate_SpilceAI` in the raw workbook) were flagged because a cDNA patch-clamp assay cannot detect splicing defects. All benchmark analyses were run both with and without these variants.

## 3. Predictor Score Audit
*Scripts: `scripts/fetch_phase_b_sources.py`, `scripts/fetch_alphamissense_scn5a.py`, `scripts/run_phase_b.py`*

- Downloaded REVEL v1.3 chromosome 3 segments (MD5 verified) and streamed `AlphaMissense_hg38.tsv.gz` using `gzip.GzipFile` to extract *SCN5A* rows.
- Matched exact `(HGVSp + CDS)` GRCh38 coordinates from the workbook's `gnomAD v4.1` sheet (`154/243` missense variants) plus 3 Ensembl VEP REST lookups (reverse-complemented from strand `-1`) to audit predictor scores directly against Zenodo source files.
- Primary benchmarks retain the workbook's `S7` REVEL scores for direct comparability with O'Neill et al. (2025), alongside a sensitivity table documenting the 4 codon-level mismatches.

## 4. Benchmarking, Baselines & Uncertainty
*Scripts: `src/benchmark.py`, `scripts/run_phase_c.py`*

- **Primary (threshold-free) metrics:** Exact Mann–Whitney ROC-AUC and Spearman rank correlation against continuous Z-scores.
- **Secondary (threshold-based) metrics:** Confusion tables using supporting cutoffs (`AlphaMissense >= 0.792 / <= 0.169`; `REVEL >= 0.644 / <= 0.29`), reporting TP, FN, indeterminate abnormal, FP, TN, indeterminate normal, call rate, called-only sensitivity/specificity, and all-variant sensitivity/specificity.
- **Simple baselines (no ClinVar labels):**
  - `region_only_oof`: Out-of-fold abnormal rate per region grouped by 50-residue contiguous blocks (`pos_2015 // 50`) to prevent neighboring-residue leakage.
  - `hydropathy_delta`: Absolute change in Kyte–Doolittle (1982) hydropathy (`|H(alt) - H(ref)|`).
- **Uncertainty & hypothesis testing (`seed = 42`):**
  - **Bootstrap 95% CIs:** 2,000 variant resamples with replacement; regions with `n < 30` (`n_terminus`, `c_terminus`) are treated as descriptive only.
  - **Calibration:** Bins `[0.0, 0.2, 0.4, 0.6, 0.8, 1.0]` with Wilson 95% CIs and Brier score.
  - **Permutation test:** 5,000 global shuffles of `(Z, abnormal)` labels comparing each region against the rest of the gene, using the Phipson–Smyth `+1` correction so `p` is never reported as `0.0`.
  - **Power simulation:** 500 draws at 25%, 50%, and 75% (without replacement) and 100% bootstrap (with replacement) measuring mean Wilson 95% CI width.

## 5. Structural Feature Analysis
*Scripts: `src/structure_features.py`, `scripts/fetch_phase_d_structures.py`, `scripts/run_phase_d.py`*

- Parsed human Nav1.5 cryo-EM structure **PDB `8VYJ`** (Chain A, 3.6 Å, 1,395/2,016 residues resolved) and **AlphaFold `AF-Q14524-F1` v6** (2,016/2,016 residues) with Biopython 1.89.
- Converted `pos_2015` to `pos_2016_calc` (`+1` at/after `Q1077`) and verified reference amino acid identity (`243/243` AlphaFold; `210/210` resolved `8VYJ`).
- Computed Shrake–Rupley SASA (`probe_radius = 1.4`, `n_points = 100`) normalized by Tien et al. (2013) theoretical maxASA to obtain relative solvent accessibility (RSA), read AlphaFold pLDDT from the `CA` B-factor column, and calculated minimum/centroid distances to the DEKA selectivity filter (`Asp372`, `Glu898`, `Lys1419`, `Ala1711` in 2016 numbering).
- Structural features were compared across AlphaMissense outcome groups using two-sided Mann–Whitney tests and Spearman correlation (exploratory).

## References
- O'Neill et al. (2025). *European Heart Journal*. DOI: `10.1093/eurheartj/ehaf874`
- Cheng et al. (2023). *Science* (AlphaMissense). DOI: `10.1126/science.adg7492`
- Ioannidis et al. (2016). *AJHG* (REVEL). DOI: `10.1016/j.ajhg.2016.08.016`
- Biswas et al. (2025). *PNAS* (PDB `8VYJ`). DOI: `10.1073/pnas.2416181122`
- Kyte & Doolittle (1982). *J. Mol. Biol.* `157:105–132`
- Tien et al. (2013). *PLOS ONE* (theoretical maxASA values)