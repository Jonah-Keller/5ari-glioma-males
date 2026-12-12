# 01_clinical_trinetx: TriNetX Pharmacoepidemiology & Target-Trial Emulation

Scripts and aggregate summary tables for the TriNetX clinical analyses (Figure 1; Extended Data Figs. 1-5; Supplementary Fig. 1; Supplementary Tables 1-10, 19-21, and 23).

## Directory Layout

- `01_platform/`:
  - `parse_platform_exports.py`: parses TriNetX platform Export All folders into `data_aggregates/platform_exports/{baseline,km_curves}.json` (Supplementary Fig. 1 and Fig. 1c).
  - `evalues.py`: computes VanderWeele-Ding E-value sensitivity bounds from `platform_psm.csv` and `platform_cox.csv` (`05_displays/tables/ST23_evalues.csv`, ST23).
- `02_patient_level_tte/`: Patient-level target-trial emulation pipeline (`01_ingest.py` through `09_target_trial_balance.R`, invoked via `run_tte.sh`):
  - `01_ingest.py`, `02_concepts.py`, `03_marts.py`: ingest TriNetX extract archives into ZSTD Parquet, build the concept dictionary (`concepts.csv`), and materialize patient, concept, encounter, and BMI analysis marts.
  - `04_cohorts.R` and `05_outcome.R`: construct the principal active-comparator and new-user target-trial cohorts (dutasteride vs finasteride; ST3 D-E, ST8 A-E) and ascertain temozolomide (primary) and temozolomide-or-C71 (sensitivity) outcomes over the day 183-5,475 landmark window.
  - `06_psm_cox.R`: fits the 1:1 propensity-score matched Cox models (`psm_1to1.csv`; ST3 E and ST8 B).
  - `07_sensitivities.R`: empirical calibration against negative-control outcomes (`empirical_calibration.csv`), calendar-era sensitivity (`calendar_epochs.csv`), delayed landmark sensitivity (`delayed_landmark.csv`), repeated pre-index BPH diagnosis sensitivity (`bph_two_dates.csv`), and 1:4 matched target-trial negative-control cancers (`negative_control_cancers.csv`; ST3 D-E and ST8 E).
  - `08_target_trial_per_protocol.R` and `09_target_trial_balance.R`: target-trial ITT and per-protocol IPCW contrasts at 1:1, 1:2, and 1:4 matching ratios (`per_protocol.csv`, `per_protocol_switching.csv`; ST8 B and D) and baseline covariate balance (`covariate_balance.csv`; ST8 C).
  - `tnx_paths.R`, `analysis_helpers.R`, `tte_helpers.R`, `per_protocol_helpers.R`: shared DuckDB helpers, matching/Cox estimation, small-cell suppression, and IPCW utilities.
- `03_figures/`: Manuscript figure scripts writing to `01_clinical_trinetx/outputs/` (or `$OUT_DIR`):
  - Figure 1: `fig1b_validation_forest.py` (Panel b), `fig1c_km.R` (Panel c), `assemble_figure1.py` (composite).
  - Extended Data Figs. 1-5 and Supplementary Fig. 1: `ed01_consort.R`, `ed02_psa_cox.R`, `ed03_psm_forest.R`, `ed04_specificity.R`, `ed05_testosterone_and_sf1_love.R`.
- `data_aggregates/`:
  - Platform summary tables (`platform_psm.csv`, `platform_cox.csv`, `platform_flow.csv`, `platform_run.csv`) and JSON exports (`platform_exports/{baseline,km_curves}.json`).
  - Patient-level target-trial emulation outputs (`target_trial/*.csv`: `psm_1to1.csv`, `empirical_calibration.csv`, `calendar_epochs.csv`, `delayed_landmark.csv`, `bph_two_dates.csv`, `per_protocol.csv`, `per_protocol_switching.csv`, `covariate_balance.csv`, `negative_control_cancers.csv`).
