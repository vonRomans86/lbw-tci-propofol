#!/usr/bin/env bash
# Full pipeline: verify raw data -> build dataset -> verify dataset -> simulations -> R analysis.
# Usage (from the repository root):  ./run_all.sh [raw_data_folder]   (default: data/raw)
set -euo pipefail
cd "$(dirname "$0")"
RAW="${1:-data/raw}"

echo "== 1/5 Verifying raw Open TCI files (SHA-256)"
( cd "$RAW" && shasum -a 256 -c "$OLDPWD/data/SHA256SUMS_raw.txt" )

echo "== 2/5 Building the analysis dataset"
uv run --frozen python -I python/unisci_dataset.py "$RAW" data/derived

echo "== 3/5 Verifying the analysis dataset (SHA-256)"
( cd data/derived && shasum -a 256 -c ../SHA256SUMS_derived.txt )

echo "== 4/5 Additional PK-PD simulations"
uv run --frozen python -I python/simulazioni_aggiuntive.py data/derived output/sim

echo "== 5/5 Statistical analysis in R"
( cd R && Rscript run_all.R )
