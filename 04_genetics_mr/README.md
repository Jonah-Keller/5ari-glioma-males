# 04_genetics_mr: Drug-Target Mendelian Randomization (Supplementary Table 24)

Public-data cis-eQTL Mendelian randomization for cortical `SRD5A1` (MetaBrain cortex-EUR; de Klein et al. 2023) against MVP `Phe_191_11` (malignant neoplasm of brain, 1,451 cases) and FinnGen R13 (`C3_GBM`, 467 cases; `C3_BRAIN_WIDE`, 1,987 cases), kept separate without cross-endpoint pooling:

- `01_harmonize.R`: Harmonize MetaBrain cortical `SRD5A1` cis-eQTL summary statistics with MVP and FinnGen R13 outcomes (`harmonized_{MVP_brain,FinnGen_GBM,FinnGen_brain}.tsv`).
- `02_wald.R`: Primary single-instrument Wald ratio estimates for lead variant `rs824810` (`F = 421`) across the three outcomes separately (`wald_primary.csv`; ST24 Section A).
- `03_coloc.R`: Single-variant ABF colocalization (`coloc.abf`) across the three outcomes (`coloc_abf.csv`; ST24 Section B).
- `04_ld_ivw.R`: Five-variant LD-aware generalized IVW sensitivity analysis (`rs824810`, `rs11740537`, `rs508415`, `rs16877779`, `rs116711598`; 1000G EUR LD panel, `n = 525`) with unshrunk and 50%-shrunk LD matrices (`ld_ivw.csv`; ST24 Section A).
- `05_build_st24_mr.R`: Assemble `05_displays/tables/ST24_mendelian_randomization.csv` from `wald_primary.csv`, `coloc_abf.csv`, `ld_ivw.csv`, and `data_aggregates/mr/srd5a2_instrument_eligibility.csv` (Sections A, B, and C, including returned non-eligible `SRD5A2` cis-eQTL signals in GTEx liver and prostate).

`data_aggregates/mr/srd5a2_instrument_eligibility.csv` is the pre-tabulated external cis-eQTL instrument eligibility audit for `SRD5A2` (returned non-eligible signals in GTEx v8 liver and prostate; brain cortex, blood, BrainSeq DLPFC, CommonMind DLPFC, and ROSMAP DLPFC returned no testable `SRD5A2` cis-eQTL).

Run aggregate-reproducible steps (`02_wald.R`, `03_coloc.R`, `05_build_st24_mr.R`) or the full pipeline (when public reference summary statistics and 1000G EUR LD panels are staged under `data/reference/`) via `bash 04_genetics_mr/run_mr.sh`.
