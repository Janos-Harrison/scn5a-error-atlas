# SCN5A Predictor Error Atlas

## Introduction

This repository benchmarks AlphaMissense and REVEL against patch-clamp peak sodium current density (`pCD`) Z-scores (`Z <= -2`) across `252` *SCN5A* variants from a Brugada syndrome cohort, paired with human Nav1.5 cryo-EM (`8VYJ`) and AlphaFold (`AF-Q14524-F1` v6) structural features. Scope: Loss-of-function analysis relevant to Brugada syndrome only. Research and education tool.

## About Z Score

`Z <= -2` is a standardized electrophysiological metric from O'Neill et al. (2025) (`Final pCD Z-score (-90)` / `Primary analysis` in Sheet `S6`), measuring HEK293 patch-clamp peak current density (`pCD`, holding potential `-90 mV`) relative to `25` benign control variants (Sheet `S5`). Negative Z-scores indicate reduced inward sodium current (loss of function); `Z <= -2` marks abnormal loss of function (`147/252` in Excel vs. `146` in the paper text), and `28/252` variants carry `Aggregate_SpliceAI > 0.2` (unmeasured by cDNA patch-clamp).

## Quickstart

> Commands below use `python`. On Windows you may need `py`, and on macOS/Linux you may need `python3` (inside your virtual environment if you use one).

```bash
python -m pip install -r requirements.txt
python -m scripts.fetch_phase_d_structures
python -m streamlit run app.py
```

## Key Findings

- Overall (`n = 243` missense, `Z <= -2`): AlphaMissense ROC-AUC `0.836` (`95% CI` `0.781–0.883`), Spearman `-0.629`, called sensitivity `0.966` (`112/116`), specificity `0.544` (`37/68`); REVEL (`S7` primary) ROC-AUC `0.793` (`95% CI` `0.734–0.849`), Spearman `-0.558`, sensitivity `1.000` (`130/130`), specificity `0.029` (`2/68`). Baselines: region out-of-fold (`50`-aa blocks) AUC `0.711`, hydropathy delta AUC `0.668`.
- Zenodo audit (`157` exact-coordinate missense variants): AlphaMissense matched `157/157`; REVEL v1.3 matched `153/157` (`4` codon-level mismatches; patching shifts overall AUC from `0.793` to `0.795` and adds `1` true negative).
- Regional & 3D structure: In `tm_non_pore`, AlphaMissense called specificity drops to `0.179` (`5/28`) vs. `0.800` elsewhere (`5,000`-shuffle permutation `p = 0.0002`), with false positives more buried in `8VYJ` (median RSA `0.199` vs. `0.402`, `p = 0.0076`). Regional AUC differences are not significant (`all_missense` min `p = 0.101`; excluding SpliceAI `> 0.2`, min `p = 0.099`).

## Reproduce

`Supplemental Data_V2.xlsx` (O'Neill et al., 2025; CC BY 4.0) is included at `data/raw/Supplemental Data_V2.xlsx` (see `data/README.md`).

Fetch inputs and run phases in order:

```powershell
python scripts/fetch_phase_d_structures.py
python scripts/fetch_phase_b_sources.py
python scripts/fetch_alphamissense_scn5a.py
python scripts/run_phase_a.py
python scripts/run_phase_b.py
python scripts/run_phase_c.py
python scripts/run_phase_d.py
```

## Repository Structure

```text
.
├── .github/            -- CI test workflow
├── data/
│   ├── raw/            -- Supplemental Data_V2.xlsx included (CC BY 4.0); other raw downloads gitignored
│   ├── processed/      -- Cleaned tables and audit reports
│   └── README.md       -- Data notes
├── results/
│   └── README.md       -- Tables and plots guide
├── scripts/            -- Fetch, pipeline, and check scripts
├── src/                -- Core analysis and app modules
├── tests/              -- pytest suite
├── app.py              -- Streamlit + py3Dmol app
├── config.yaml         -- Thresholds, regions, and seed (42)
├── DATA_SOURCES.md     -- Provenance and licenses
├── LICENSE             -- Code license
├── METHODS.md          -- Full methodology
├── README.md           -- Project overview
└── requirements.txt    -- Dependencies
```

## Caveats & Citations

- Scoped to Brugada syndrome loss-of-function in a patient cohort; HEK293 cDNA patch-clamp misses splicing, gain-of-function, and dominant-negative effects, and `8VYJ` omits membrane/subunits. See [METHODS.md](METHODS.md) and [DATA_SOURCES.md](DATA_SOURCES.md).
- Patch-clamp: O'Neill et al. (2025), Eur. Heart J., DOI `10.1093/eurheartj/ehaf874`.
- Predictors: AlphaMissense (Zenodo `10813168`, Cheng et al., 2023) and REVEL v1.3 (Zenodo `7072866`, Ioannidis et al., 2016).
- Structures: PDB `8VYJ` (Biswas et al., 2025) and AlphaFold `AF-Q14524-F1` v6.

## Raw Source Data

- **File:** `data/raw/Supplemental Data_V2.xlsx`
- **Source:** O'Neill et al., *European Heart Journal* (DOI: `10.1093/eurheartj/ehaf874`)
- **License:** CC BY 4.0 (https://creativecommons.org/licenses/by/4.0/)