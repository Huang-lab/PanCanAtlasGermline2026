#!/usr/bin/env bash
# Turnkey companion builder for dbGaP phs000178-authorized TCGA researchers.
# Regenerates data/controlled_derived/PCA_pathVar_2026_v2.tsv.gz (mode 600, strictly local, never tracked)
# as a modern drop-in replacement for the 2018 GDC file PCA_pathVar_integrated_filtered_adjusted.tsv.
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
PY="${PY:-$ROOT/.venv/bin/python -I}"
cd "$ROOT"

echo "[1/3] Checking controlled-access inputs..."
test -f data/controlled_derived/stage5/carriers_classified.tsv.gz || {
  echo "ERROR: Run pipeline stages 1-5 first (see scripts/README.md)." >&2
  exit 1
}

echo "[2/3] Exporting PCA_pathVar_2026_v2.tsv.gz (mode 600)..."
$PY scripts/export_controlled_case_catalog.py

echo "[3/3] Verifying repository privacy guard..."
$PY scripts/check_no_case_identifiers.py
echo "DONE: data/controlled_derived/PCA_pathVar_2026_v2.tsv.gz is ready for local dbGaP-authorized analysis."
