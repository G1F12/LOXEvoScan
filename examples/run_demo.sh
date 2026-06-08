#!/bin/bash
set -euo pipefail

echo "=== LOXEvoScan Demo Pipeline ==="

EMAIL="${1:-your@email.com}"
RESULTS_DIR="${RESULTS_DIR:-demo_results}"

echo "Configuration: demo_dataset.yaml"
echo "Output: ${RESULTS_DIR}"
echo "NCBI contact: ${EMAIL}"

loxevoscan \
  --config demo_dataset.yaml \
  --output-dir "${RESULTS_DIR}" \
  run-all \
  --email "${EMAIL}"

echo "=== Demo complete ==="
echo "Report: ${RESULTS_DIR}/LOXEvoScan_report.html"
