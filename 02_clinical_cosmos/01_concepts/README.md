# Epic Cosmos Cohort Concept Specification (`01_concepts`)

Patient-level EHR records remain inside the Epic Cosmos Expertly Determined De-Identified (EDDI) research environment. Cohort extraction, propensity-score matching, and Cox modeling were executed inside the Cosmos workspace, and disclosure-screened aggregate summaries (counts 1-10 masked; complementary-disclosure cells withheld) were exported to `../data_aggregates/`.

## Source Domains Queried in Epic Cosmos

1. **Demographics (`PatientDim`)**: `DurableKey` (patient identifier), `Sex = 'Male'`, `IsCurrent = 1`, `BirthDate` (month/year precision for adults), `FirstRace`, and recorded `DeathDate`.
2. **Medication Orders (`MedicationOrderFact` + `MedicationDim` / `MedicationCodeDim`)**: Non-historical (`Mode <> 'Historical'`) active orders (`Count > 0`) for dutasteride, finasteride, tamsulosin, prazosin, androgen-deprivation agents (AR antagonists and VA class AN500; exclusion), and temozolomide (primary endpoint).
3. **Diagnosis Events (`DiagnosisEventFact` + `DiagnosisTerminologyDim`)**: Active diagnosis records (`Count > 0`, `StartDateKey > 0`, including problem-list supplements) mapped via `Type = 'ICD-10-CM'` for BPH anchor (`N40.0`, `N40.1`), exclusions (`C60`-`C63`, `Z90.7`, `F64`), baseline comorbidities (`I10`, `E11`, `N18`, `F32`, `F17`, `F10`, `J30`, `J45`, `L20`, `Z92.3`, `Z85`), secondary outcome (`C71`), and negative control outcomes (`C67`, `C18`-`C20`, `C43`).
4. **BMI Vitals**: Recorded pre-index `BodyMassIndex` measurements in the physiological range 10-80 kg/m² (`Count > 0`, non-deleted, non-inferred), selecting the latest valid pre-index measurement (discordant same-day values coded as timing/measurement unknown).
5. **Observation / Activity End**: Last recorded qualifying clinical activity date (excluding scheduled medication orders), recorded death date, and administrative study end date (`2026-08-03`), capped at 3 years (`1,095.75` days) from index.

## Concept Code List

See [cohort_concept_spec.csv](cohort_concept_spec.csv) for the ICD-10-CM and RxNorm code definitions used across eligibility, baseline covariates, endpoints, and negative controls.
