#!/usr/bin/env bash
# =============================================================================
# 07_run_evalsvcallers.sh
#
# Re-runs EvalSVcallers under the study baseline configuration for every
# genomic block-resampling iteration of the selected sample.
#
# Baseline:
#   min_ovl  = 0.5
#   min_ins  = 200
#   xlen     = 2000000
#   ref_xlen = 2000000
#
# External sample-specific truth sets are supplied through -r2.
# The embedded NA12878 truth set is NOT used.
# =============================================================================

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
MAIN_SCRIPTS_DIR="$(cd "${SCRIPT_DIR}/.." && pwd)"

source "${MAIN_SCRIPTS_DIR}/00_config.sh"

BASE="${OUT_DIR}/block_resampling"

TRUTH_SUBSET_BASE="${BASE}/subsets/${SAMPLE}"

CALLER_SUBSET_BASE="${BASE}/evalsvcallers_subsets/${SAMPLE}"

OUT_BASE="${BASE}/outputs/evalsvcallers_default/${SAMPLE}"

EVALUATE="${EVALSVCALLERS_DIR}/scripts/evaluate_SV_callers.pl"

EXPECTED_EVALUATE_SHA256="e63661f68ec91283c7d2e8c9dc15c4e26c1a9ef0fcfbbfaf49844ed5f2c12fb6"

CALLERS=(
    manta
    delly
    lumpy
    gridss
    wham
)

if [[ ! -f "${EVALUATE}" ]]; then
    echo "ERROR: EvalSVcallers evaluation script not found:"
    echo "  ${EVALUATE}"
    exit 1
fi

if ! command -v sha256sum >/dev/null 2>&1; then
    echo "ERROR: sha256sum not found."
    exit 1
fi

ACTUAL_SHA256="$(
    sha256sum "${EVALUATE}" | awk '{print $1}'
)"

if [[ "${ACTUAL_SHA256}" != "${EXPECTED_EVALUATE_SHA256}" ]]; then
    echo "ERROR: EvalSVcallers evaluation-script SHA-256 mismatch."
    echo
    echo "Expected:"
    echo "  ${EXPECTED_EVALUATE_SHA256}"
    echo
    echo "Observed:"
    echo "  ${ACTUAL_SHA256}"
    exit 1
fi

if [[ ! -d "${TRUTH_SUBSET_BASE}" ]]; then
    echo "ERROR: Truth subset directory not found:"
    echo "  ${TRUTH_SUBSET_BASE}"
    exit 1
fi

if [[ ! -d "${CALLER_SUBSET_BASE}" ]]; then
    echo "ERROR: EvalSVcallers caller subsets not found:"
    echo "  ${CALLER_SUBSET_BASE}"
    echo
    echo "Run 04_prepare_evalsvcallers_subsets.sh first."
    exit 1
fi

mkdir -p "${OUT_BASE}"

shopt -s nullglob
ITERATION_DIRS=("${TRUTH_SUBSET_BASE}"/bootstrap_*)
shopt -u nullglob

if [[ "${#ITERATION_DIRS[@]}" -eq 0 ]]; then
    echo "ERROR: No resampling iterations found."
    exit 1
fi

echo "========================================"
echo "EVALSVCALLERS GENOMIC BLOCK RESAMPLING"
echo "========================================"
echo "Sample:      ${SAMPLE}"
echo "Iterations:  ${#ITERATION_DIRS[@]}"
echo
echo "Truth mode: external sample-specific truth (-r2)"
echo
echo "Baseline parameters:"
echo "  min_ovl  = 0.5"
echo "  min_ins  = 200"
echo "  xlen     = 2000000"
echo "  ref_xlen = 2000000"
echo "========================================"

for ITERATION_DIR in "${ITERATION_DIRS[@]}"; do

    ITERATION_ID="$(basename "${ITERATION_DIR}")"

    TRUTH="${ITERATION_DIR}/truth.vcf"

    if [[ ! -f "${TRUTH}" ]]; then
        echo "ERROR: Plain truth subset not found:"
        echo "  ${TRUTH}"
        exit 1
    fi

    for CALLER in "${CALLERS[@]}"; do

        CALLER_VCF="${CALLER_SUBSET_BASE}/${ITERATION_ID}/caller/${CALLER}.vcf"

        OUTDIR="${OUT_BASE}/${ITERATION_ID}/${CALLER}"

        if [[ ! -f "${CALLER_VCF}" ]]; then
            echo "ERROR: Converted caller subset not found:"
            echo "  ${CALLER_VCF}"
            exit 1
        fi

        if [[ -f "${OUTDIR}/caller_overlap.vcf" ]]; then
            echo "Skipping completed: ${SAMPLE} ${ITERATION_ID} ${CALLER}"
            continue
        fi

        if [[ -d "${OUTDIR}" ]]; then
            echo "Removing incomplete output: ${OUTDIR}"
            rm -rf "${OUTDIR}"
        fi

        mkdir -p "${OUTDIR}"

        echo
        echo "Running:"
        echo "Sample:     ${SAMPLE}"
        echo "Iteration:  ${ITERATION_ID}"
        echo "Caller:     ${CALLER}"

        (
            cd "${OUTDIR}"

            perl "${EVALUATE}" \
                -r2 "${TRUTH}" "${CALLER_VCF}" \
                -mo 0.5 \
                -xl 2000000 \
                -rxl 2000000 \
                -mins 200 \
                -of 3 \
                > caller_overlap.vcf \
                2> run.log
        )

        if [[ ! -s "${OUTDIR}/caller_overlap.vcf" ]]; then
            echo "ERROR: EvalSVcallers produced an empty output:"
            echo "  ${OUTDIR}/caller_overlap.vcf"
            exit 1
        fi

        echo "Finished: ${SAMPLE} ${ITERATION_ID} ${CALLER}"

    done
done

echo
echo "========================================"
echo "EVALSVCALLERS RESAMPLING COMPLETE"
echo "Output: ${OUT_BASE}"
echo "========================================"