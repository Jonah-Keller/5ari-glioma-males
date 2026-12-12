#!/usr/bin/env bash
# Run the multi-cohort survival meta-analysis across all 20 pooled strata
# reported in Supplementary Table 17 (Section A), then collect ST17 tables.
set -uo pipefail
cd "${GBM_RELEASE_ROOT:-$(git rev-parse --show-toplevel)}"

SPECS_DEFAULT=(
  "GBM:ALL:AR"
  "GBM_IDH_WT:ALL:AR"
  "HGG:ALL:AR"
  "HGG_IDH_WT:ALL:AR"
  "HGG_IDH_WT:FEMALE:AR"
  "GBM:MALE:AR"
  "GBM_IDH_WT:MALE:AR"
  "HGG:MALE:AR"
  "HGG_IDH_WT:MALE:AR"
  "GBM:ALL:SRD5A1"
  "GBM_IDH_WT:ALL:SRD5A1"
  "HGG:ALL:SRD5A1"
  "HGG_IDH_WT:ALL:SRD5A1"
  "LGG:ALL:SRD5A1"
  "HGG_IDH_WT:FEMALE:SRD5A1"
  "GBM:MALE:SRD5A1"
  "GBM_IDH_WT:MALE:SRD5A1"
  "HGG:MALE:SRD5A1"
  "HGG_IDH_WT:MALE:SRD5A1"
  "LGG:MALE:SRD5A1"
)

LOG=03_tissue_plausibility/outputs/survival_meta/st17_run.log
mkdir -p 03_tissue_plausibility/outputs/survival_meta
echo "run started $(date -u +%Y-%m-%dT%H:%M:%SZ) n_specs=${#SPECS_DEFAULT[@]}" >> "$LOG"
FAILED=""

for SPEC in "${SPECS_DEFAULT[@]}"; do
  IFS=':' read -r STRATUM SEX G <<< "$SPEC"
  rm -f "03_tissue_plausibility/outputs/survival_meta/survival_meta_${STRATUM}_$(echo "$SEX" | tr 'A-Z' 'a-z')_${G}_raw.csv"
  STRATUM="$STRATUM" PREDICTOR="$G" SEX_FILTER="$SEX" \
    Rscript 03_tissue_plausibility/04_survival_and_icb/01_survival_meta/01_meta_cox.R 2>&1 \
    | tee -a "$LOG"
  RC="${PIPESTATUS[0]}"
  if [ "$RC" -ne 0 ]; then
    FAILED="${FAILED} ${STRATUM}/${SEX}/${G}"
    echo "FAILED: ${STRATUM}/${SEX}/${G}" | tee -a "$LOG"
  fi
done

if [ -n "$FAILED" ]; then
  echo "Failed strata:${FAILED}" | tee -a "$LOG"
fi

Rscript 03_tissue_plausibility/04_survival_and_icb/01_survival_meta/02_collect_st17.R \
  | tee -a "$LOG"

COLLECT_RC="${PIPESTATUS[0]}"
if [ "$COLLECT_RC" -ne 0 ] || [ -n "$FAILED" ]; then exit 1; fi
