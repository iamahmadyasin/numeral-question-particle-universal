#!/bin/bash
# Title: Run the fast models for one universal
# Description: Runs fit_fast.R with the descriptive, family and spatial-
#   phylogenetic models for one universal of Verkerk et al. (2025).
# Inputs: Command-line argument: universal code.
#   /home/user/dl/verkerk/repo/results.
# Outputs: /home/user/work/fast/<code>_<model>.csv and .log
# Dependencies: bash, R, fit_fast.R
# Author: Ahmad Yasin
# License: MIT

u="$1"
R=/home/user/dl/verkerk/repo/results
for mo in naive family spphylo; do
  timeout 3000 Rscript /home/user/scripts/fit_fast.R "$R/$u" "$R/Glottolog_Languages.csv" "/home/user/work/fast/${u}_${mo}.csv" "$mo" > "/home/user/work/fast/${u}_${mo}.log" 2>&1
done
