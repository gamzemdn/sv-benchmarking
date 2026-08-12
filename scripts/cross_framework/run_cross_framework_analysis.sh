#!/usr/bin/env bash
set -Eeuo pipefail
ROOT="${1:?Usage: $0 <analysis-root>}"

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

python3 "${SCRIPT_DIR}/00_build_unified_universe.py" \
    --root "${ROOT}" \
    --validate-archived-manuscript

python3 "${SCRIPT_DIR}/01_characterize_cross_framework_variants.py" \
    --root "${ROOT}" \
    --expected-total 51307

python3 "${SCRIPT_DIR}/02_plot_cross_framework_characterization.py" \
    --root "${ROOT}"

python3 "${SCRIPT_DIR}/03_make_cross_framework_tables.py" \
    --root "${ROOT}" \
    --validate-archived-manuscript

echo "Cross-framework analysis complete."
