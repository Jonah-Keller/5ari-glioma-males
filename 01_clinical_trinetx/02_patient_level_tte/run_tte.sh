#!/usr/bin/env bash
# End-to-end TriNetX patient-level target-trial emulation pipeline (ST3 D-E and ST8 B-E).
# Requires TNX_VOLUME pointing to the TriNetX extract directory (and TNX_ZIP_FILE for ingest).
# Optional: TNX_TTE_OUT=<dir> (default: $TNX_VOLUME/results/target_trial)
set -euo pipefail
: "${TNX_VOLUME:?Set TNX_VOLUME to the TriNetX extract directory}"
export TNX_VOLUME
export TNX_TTE_OUT="${TNX_TTE_OUT:-$TNX_VOLUME/results/target_trial}"
mkdir -p "$TNX_TTE_OUT"
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

python3 "$HERE/01_ingest.py"
python3 "$HERE/02_concepts.py"
python3 "$HERE/03_marts.py"
Rscript "$HERE/04_cohorts.R"
Rscript "$HERE/05_outcome.R"
Rscript "$HERE/06_psm_cox.R"
Rscript "$HERE/07_sensitivities.R"
Rscript "$HERE/08_target_trial_per_protocol.R"
Rscript "$HERE/09_target_trial_balance.R"
