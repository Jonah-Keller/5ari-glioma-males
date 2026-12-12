#!/usr/bin/env bash
# Canonical SRD5A1 drug-target Mendelian randomization pipeline (Supplementary Table 24).
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT="$(cd "$HERE/.." && pwd)"
cd "$ROOT"
REF="${MR_REF_DIR:-$ROOT/data/reference}"
RSCRIPT="${RSCRIPT:-Rscript}"

if [[ -d "$REF/metabrain" && -d "$REF/ld_1kgp_grch38" ]]; then
  export MR_IN_DIR="$ROOT/04_genetics_mr/outputs"
  for step in 01_harmonize 02_wald 03_coloc 04_ld_ivw 05_build_st24_mr; do
    echo "== MR step: $step"
    "$RSCRIPT" "$HERE/$step.R"
  done
else
  echo "== Public raw reference directory ($REF) not staged; running aggregate-reproducible MR steps =="
  for step in 02_wald 03_coloc; do
    echo "== MR step: $step"
    "$RSCRIPT" "$HERE/$step.R"
  done
  echo "== MR step: 05_build_st24_mr"
  MR_IN_DIR="$ROOT/04_genetics_mr/outputs" "$RSCRIPT" "$HERE/05_build_st24_mr.R"
fi
