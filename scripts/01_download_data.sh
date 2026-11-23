#!/usr/bin/env bash
set -euo pipefail

mkdir -p data
BASE_URL="https://ftp.ncbi.nlm.nih.gov/geo/series/GSE138nnn/GSE138852/suppl"

for FILE in GSE138852_counts.csv.gz GSE138852_covariates.csv.gz; do
  OUT="data/${FILE}"
  if [[ -f "${OUT}" ]]; then
    echo "Already exists, skipping: ${OUT}"
  else
    echo "Downloading ${FILE}..."
    curl -fL "${BASE_URL}/${FILE}" -o "${OUT}"
  fi
done

ls -lh data/GSE138852_*.csv.gz
