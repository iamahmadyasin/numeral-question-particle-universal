#!/usr/bin/env bash
# Title: Reproduce the analysis
# Description: Runs the complete analysis from the repository root: data
#   download, screen, focal analyses, result tables and figures. Run with bash
#   run_all.sh, which takes several hours on 4 cores; set FULL_STAGE_C=1 to
#   also fit the spatial-phylogenetic model to every shortlisted pair.
# Inputs: Environment variables DATA (default data), WORK (default work), CODE
#   (default R), NCORES (default 4), FULL_STAGE_C (default 0).
# Outputs: data/, work/, results/, figures/
# Dependencies: bash, R with the packages listed in README.md
# Author: Ahmad Yasin
# License: MIT

set -euo pipefail
export DATA="${DATA:-data}" WORK="${WORK:-work}" CODE="${CODE:-R}"
NCORES="${NCORES:-4}"
mkdir -p "$WORK" results
bash R/00_get_data.sh
Rscript R/01_build.R "$DATA/crossling-curated/curated_data/GBI/logicalGBI" "$WORK"
Rscript R/02_screen_A.R
for p in $(seq 0 $((NCORES-1))); do
  Rscript R/03_screen_B.R "$p" "$NCORES" &
done
wait
Rscript R/04_merge_AB.R
Rscript R/06_holdout.R
Rscript R/07_known.R
Rscript R/08_novelty.R
if [[ "${FULL_STAGE_C:-0}" == "1" ]]; then
  for p in $(seq 0 $((NCORES-1))); do
    Rscript R/05_stage_C.R "$WORK/shortlist_novelty.tsv" "$p" "$NCORES" discovery "$WORK/stageC" &
  done
  wait
  Rscript R/09_assemble.R
  Rscript R/10_ov_control.R
fi
for p in $(seq 0 $((NCORES-1))); do
  Rscript R/11_c017_robustness.R "$p" "$NCORES" &
done
wait
Rscript R/12_wals.R
for p in $(seq 0 $((NCORES-1))); do
  Rscript R/15_extra_checks.R "$p" "$NCORES" &
done
wait
for p in $(seq 0 $((NCORES-1))); do
  Rscript R/16_noun_first_orders.R "$p" "$NCORES" &
done
wait
Rscript R/13_collect_and_plot.R
