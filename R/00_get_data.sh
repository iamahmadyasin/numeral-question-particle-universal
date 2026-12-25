#!/usr/bin/env bash
# Title: Download input data
# Description: Downloads the curated Grambank data and two files from Verkerk et
#   al. (2025) at fixed commits, then prints the checksum of the tree file.
# Inputs: Environment variable DATA (default data). annagraff/crossling-curated
#   at commit 255632b (Graff et al. 2025, CC BY 4.0).
#   SimonGreenhill/TestingLinguisticUniversals at commit 43da16f (Verkerk et al.
#   2025).
# Outputs: DATA/crossling-curated, DATA/global_tree.nex (global summary tree,
#   2,226 tips), DATA/verkerk_results.txt (universals tested by Verkerk et al.).
# Dependencies: bash, git or curl and tar, md5sum
# Author: Ahmad Yasin
# License: MIT

set -euo pipefail
DATA="${DATA:-data}"
mkdir -p "$DATA"
GBI_COMMIT=255632bc62ce05674f1af195b88efea5aef7afce
VK_COMMIT=43da16f0a3d6eb905656f6e0bc87ecf5a363e2f2
if [[ ! -d "$DATA/crossling-curated" ]]; then
  if command -v git > /dev/null; then
    git clone --quiet https://github.com/annagraff/crossling-curated.git "$DATA/crossling-curated"
    git -C "$DATA/crossling-curated" checkout --quiet "$GBI_COMMIT"
  else
    curl -L --fail -o "$DATA/crossling-curated.tar.gz" "https://github.com/annagraff/crossling-curated/archive/${GBI_COMMIT}.tar.gz"
    mkdir -p "$DATA/crossling-curated" && tar -xzf "$DATA/crossling-curated.tar.gz" -C "$DATA/crossling-curated" --strip-components=1
    rm "$DATA/crossling-curated.tar.gz"
  fi
fi
RAW="https://raw.githubusercontent.com/SimonGreenhill/TestingLinguisticUniversals/${VK_COMMIT}"
[ -f "$DATA/global_tree.nex" ] || curl -L --fail -o "$DATA/global_tree.nex" "$RAW/results/0116KA/pruned_tree.tree"
[ -f "$DATA/verkerk_results.txt" ] || curl -L --fail -o "$DATA/verkerk_results.txt" "$RAW/SI%20Data%201/results.txt"
echo "expected md5 of global_tree.nex: d518871504bf731fab0dc7cc8ac9b9c0"
md5sum "$DATA/global_tree.nex"
