#!/usr/bin/env bash
set -Eeuo pipefail
ROOT="${1:?Usage: $0 <analysis-root>}"
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
export URDUN_ROOT="$(readlink -f "${ROOT}")"

python3 "${SCRIPT_DIR}/01_collect_truvari_metrics.py"
python3 "${SCRIPT_DIR}/02_collect_svbenchmark_metrics.py"
python3 "${SCRIPT_DIR}/03_collect_evalsvcallers_metrics.py"
python3 "${SCRIPT_DIR}/04_build_revision_sensitivity_master.py"

echo "Metric collection complete: ${URDUN_ROOT}/metric_tables"
