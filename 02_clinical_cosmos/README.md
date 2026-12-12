# `02_clinical_cosmos`: Independent External Validation in Epic Cosmos

Analytical R modules, disclosure-screened aggregate outputs, and table builder for the Epic Cosmos external validation cohort, reproducing **Figure 1b** (Cosmos per-protocol estimate), **Supplementary Table 22** (`ST22`: main endpoints, per-protocol sensitivity, negative controls, cohort flow, and covariate balance), and the time-varying year-1 Cox sensitivity analysis.

## Study Design & Methods

- **Population & Contrast**: Male patients aged 40-80 years with benign prostatic hyperplasia (BPH; ICD-10-CM `N40.0`-`N40.1`) initiating dutasteride versus finasteride, excluding prior male genital cancer (`C60`-`C63`), acquired absence of genital organs (`Z90.7`), gender identity disorders (`F64`), and prior androgen-deprivation agents (AR antagonists and VA class `AN500`).
- **Propensity-Score Matching (1:20 Target)**: Logistic regression propensity score on 36 non-constant baseline covariates (age, race, BMI categories/missingness, 11 comorbidities, tamsulosin, prazosin, prior finasteride, and timing-unknown indicators), matched via nearest-neighbor ATT matching on the logit propensity score (`MatchIt`, `0.1` SD caliper, without replacement, random matching order, seed `20260919`).
- **Follow-Up & Outcome Models**: Day-183 landmark after index prescription with a 3-year (`1,095.75`-day) follow-up cap from index, censoring at outcome, death, last qualifying clinical activity (excluding scheduled medication orders), or administrative study end (`2026-08-03`).
  - **Intention-to-treat analogue**: Matching-weighted Cox proportional hazards model with matched-set cluster-robust variance (`cluster = subclass`, Efron ties) for temozolomide-treated glioma (`TMZ`), recorded malignant brain neoplasm (`C71`), and three negative controls (bladder cancer `C67`, colorectal cancer `C18`-`C20`, melanoma `C43`).
  - **Time-varying early-window sensitivity**: Post-landmark follow-up split at 1 year from index (`cut = 183.25` risk days post-landmark: days 183-365 vs >1 to 3 years).
  - **Per-protocol sensitivity**: Follow-up censored at switching to the comparator 5-ARI, using per-arm Cox switching-hazard models on baseline covariates to construct stabilized inverse probability of censoring weights (IPCW; 30-day updates, 1st/99th percentile truncation) multiplied by matching weights in a counting-process cluster-robust Cox model (alongside an unweighted sensitivity).
- **Small-Cell Disclosure Rule**: Patient-level data remain inside the Epic Cosmos Expertly Determined De-Identified (EDDI) environment. Exported counts of 1-10 are masked as `1-10`, and cells differing from the primary cohort by 1-10 events are marked `withheld` to prevent complementary disclosure.

## Directory Layout

- `01_concepts/`: Cosmos EDDI source-domain specification (`README.md`) and ICD-10-CM / RxNorm concept dictionary (`cohort_concept_spec.csv`).
- `02_analysis/`: R analytical modules and end-to-end runner executed inside the Epic Cosmos workspace:
  - `run_cosmos_analysis.R`: end-to-end pipeline reading standardized Cosmos Caboodle CSV extracts from `COSMOS_DATA_DIR` (`cohort_candidates.csv`, `exclusions.csv`, `baseline_events.csv`, `problem_list.csv`, `bmi_records.csv`, `endpoint_events.csv`, `followup.csv`, `switch_events.csv`), validating concepts against `01_concepts/cohort_concept_spec.csv`, running modules `01`-`09`, applying the 1-10 small-cell disclosure gate, and writing the 5 aggregate CSVs to `COSMOS_OUT_DIR` (default `file.path(COSMOS_DATA_DIR, "outputs")`).
  - `01_bph_age_window.R`: age 40-80 prior-BPH eligibility verification (`cosmos_apply_prior_bph`).
  - `02_preindex_exclusion_evidence.R`: pre-index exclusion classification (`cosmos_preindex_exclusion_evidence`).
  - `03_baseline_coding.R`: complete 36-covariate specification (`cosmos_core_covariates`), documented-condition and timing-unknown coding (`cosmos_code_documented_condition`), pre-index BMI and `bmi_unknown` coding (`cosmos_code_bmi`), and baseline matrix assembly (`cosmos_baseline_matrix`).
  - `04_problem_baseline_update.R`: pre-index problem-list baseline supplement updates with timing-unknown reconciliation (`cosmos_problem_baseline_update`).
  - `05_propensity_matching.R`: logistic propensity-score estimation (`cosmos_estimate_propensity`) and 1:20 nearest-neighbor matching with `cobalt` balance calculation (`cosmos_match_1to20`).
  - `06_endpoint_events.R`: first qualifying endpoint date resolution (`cosmos_first_endpoint`).
  - `07_followup.R`: outcome and censoring day computation (`cosmos_normalize_followup`) and day-183 landmark / 3-year horizon assembly (`cosmos_apply_horizon`).
  - `08_horizon_cox_model.R`: day-183 landmark, 3-year horizon input validation (`cosmos_validate_horizon_model_input`), cluster-robust ITT Cox model (`cosmos_fit_itt_cox`), and year-1 time-varying split (`cosmos_timevarying_cox`).
  - `09_per_protocol_ipcw.R`: per-protocol data assembly (`cosmos_pp_assemble_data`), per-arm 30-day stabilized IPCW (`cosmos_pp_select_terms`, `cosmos_pp_ipcw_weights`), unweighted counting-process rows (`cosmos_pp_unweighted_rows`), and cluster-robust Cox estimation (`cosmos_fit_per_protocol_cox`).
- `data_aggregates/`: Disclosure-screened Cosmos aggregate CSVs (`cosmos_estimates.csv`, `cosmos_per_protocol_tmz.csv`, `cosmos_cohort_flow.csv`, `cosmos_matched_counts.csv`, `cosmos_baseline_balance.csv`).
- `03_table/build_st22_cosmos.py`: Table builder generating `05_displays/tables/ST22_cosmos/ST22_{A_estimates,B_flow,C_balance}.csv`.

## Running the Cosmos Pipeline & Rebuilding `ST22`

Inside the Epic Cosmos workspace (requiring `data.table`, `survival`, `MatchIt`, and `cobalt`):

```bash
export COSMOS_DATA_DIR="<cosmos_caboodle_extract_dir>"
export COSMOS_OUT_DIR="<cosmos_aggregate_output_dir>"
Rscript 02_clinical_cosmos/02_analysis/run_cosmos_analysis.R
```

Rebuilding `ST22` from the exported disclosure-screened aggregates:

```bash
python3 02_clinical_cosmos/03_table/build_st22_cosmos.py
```
