#!/usr/bin/env bash
# Run all revision post-processing after systematic sensitivity outputs exist.
#
# Usage:
#   bash scripts/run_revision_postprocessing.sh <analysis-root> <evaluate_SV_callers.pl>
set -Eeuo pipefail

ROOT="${1:?Usage: $0 <analysis-root> <evaluate_SV_callers.pl>}"
EVAL_SCRIPT="${2:?Usage: $0 <analysis-root> <evaluate_SV_callers.pl>}"
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

echo "[1/7] Sensitivity metric collection"
bash "${SCRIPT_DIR}/sensitivity_metrics/run_metric_collection.sh" "${ROOT}"

echo "[2/7] Parameter-sensitivity figure"
python3 "${SCRIPT_DIR}/figures/01_make_parameter_sensitivity_figure.py" --root "${ROOT}"

echo "[3/7] Paired variant-level bootstrap"
python3 "${SCRIPT_DIR}/variant_bootstrap/01_run_paired_variant_bootstrap.py" \
    --root "${ROOT}" \
    --eval-script "${EVAL_SCRIPT}" \
    --B 5000 \
    --seed 20260807

echo "[4/7] Baseline TP/FP/FN characterization"
python3 "${SCRIPT_DIR}/error_characterization/01_characterize_default_tp_fp_fn.py" \
    --root "${ROOT}"

python3 "${SCRIPT_DIR}/error_characterization/02_plot_fp_fn_characterization.py" \
    --root "${ROOT}"

echo "[5/7] Cross-framework variant characterization + Tables 1/S5 + Figures S9/S10"
bash "${SCRIPT_DIR}/cross_framework/run_cross_framework_analysis.sh" "${ROOT}"

echo "[6/7] Supplementary Table S4 (if both sample QC files exist)"
if [[ -f "${ROOT}/preprocessing_qc/HG002_caller_preprocessing_counts.tsv" \
   && -f "${ROOT}/preprocessing_qc/NA12878_caller_preprocessing_counts.tsv" ]]; then
    python3 "${SCRIPT_DIR}/analysis/02_make_supplementary_table_s4.py" --root "${ROOT}"
else
    echo "  S4 skipped: run scripts/analysis/01_collect_preprocessing_counts.sh once per sample first."
fi

echo "[7/7] Final revision-output validation"
python3 "${SCRIPT_DIR}/validate_revision_outputs.py" --root "${ROOT}" --allow-missing

echo "Revision post-processing complete."
