#!/usr/bin/env bash
# Rebuild everything from raw/. Run scripts/download.sh first on a fresh checkout.
set -euo pipefail
cd "$(dirname "$0")/.."
for s in 00_genes 01_disorder 02_complexes 03_interactions 04_function 05_ohnologs 06_yeast 07_sack 08_join 09_score 10_primates; do
  echo "== $s"; Rscript "scripts/$s.R"
done
