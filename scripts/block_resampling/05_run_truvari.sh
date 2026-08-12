#!/usr/bin/env bash
# =============================================================================
# 05_run_truvari.sh
#
# Re-runs Truvari under the study baseline configuration for every genomic
# block-resampling iteration of the sample selected in ../00_config.sh.
#
# Baseline:
#   refdist = 500
#   pctsize = 0.7
#   pctseq  = 0.7
#   pctovl  = 0.0
#
# The resampled truth and caller VCFs were previously created using the same
# selected genomic blocks in 03_make_subset_vcfs.sh.
#
# Run inside the Truvari environment.
# =============================================================================

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
MAIN_SCRIPTS_DIR="$(cd "${SCRIPT_DIR}/.." && pwd)"

source "${MAIN_SCRIPTS_DIR}/00_config.sh"

BASE="${OUT_DIR}/block_resampling"

SUBSET_BASE="${BASE}/subsets/${SAMPLE}"

OUT_BASE="${BASE}/outputs/truvari_default/${SAMPLE}"

CALLERS=(
    manta
    delly
    lumpy
    gridss
    wham
)

if ! command -v truvari >/dev/null 2>&1; then
    echo "ERROR: truvari not found in PATH."
    echo "Activate the Truvari environment first."
    exit 1
fi

if [[ ! -d "${SUBSET_BASE}" ]]; then
    echo "ERROR: Subset directory not found:"
    echo "  ${SUBSET_BASE}"
    exit 1
fi

if [[ ! -f "${REF_FA}" ]]; then
    echo "ERROR: Reference FASTA not found:"
    echo "  ${REF_FA}"
    exit 1
fi

mkdir -p "${OUT_BASE}"

shopt -s nullglob
ITERATION_DIRS=("${SUBSET_BASE}"/bootstrap_*)
shopt -u nullglob

if [[ "${#ITERATION_DIRS[@]}" -eq 0 ]]; then
    echo "ERROR: No resampling iterations found in:"
    echo "  ${SUBSET_BASE}"
    exit 1
fi

echo "========================================"
echo "TRUVARI GENOMIC BLOCK RESAMPLING"
echo "========================================"
echo "Sample:      ${SAMPLE}"
echo "Iterations:  ${#ITERATION_DIRS[@]}"
echo "Reference:   ${REF_FA}"
echo
echo "Baseline parameters:"
echo "  refdist = 500"
echo "  pctsize = 0.7"
echo "  pctseq  = 0.7"
echo "  pctovl  = 0.0"
echo "========================================"

for ITERATION_DIR in "${ITERATION_DIRS[@]}"; do

    ITERATION_ID="$(basename "${ITERATION_DIR}")"

    TRUTH="${ITERATION_DIR}/truth.vcf.gz"

    if [[ ! -f "${TRUTH}" ]]; then
        echo "ERROR: Truth subset not found:"
        echo "  ${TRUTH}"
        exit 1
    fi

    for CALLER in "${CALLERS[@]}"; do

        CALLER_VCF="${ITERATION_DIR}/caller/${CALLER}.vcf.gz"

        OUTDIR="${OUT_BASE}/${ITERATION_ID}/${CALLER}"

        if [[ ! -f "${CALLER_VCF}" ]]; then
            echo "ERROR: Caller subset not found:"
            echo "  ${CALLER_VCF}"
            exit 1
        fi

        # Truvari output directory must not already exist.
        if [[ -f "${OUTDIR}/summary.txt" || -f "${OUTDIR}/summary.json" ]]; then
            echo "Skipping completed: ${SAMPLE} ${ITERATION_ID} ${CALLER}"
            continue
        fi

        if [[ -d "${OUTDIR}" ]]; then
            echo "Removing incomplete output: ${OUTDIR}"
            rm -rf "${OUTDIR}"
        fi

        mkdir -p "$(dirname "${OUTDIR}")"

        echo
        echo "Running:"
        echo "Sample:     ${SAMPLE}"
        echo "Iteration:  ${ITERATION_ID}"
        echo "Caller:     ${CALLER}"

        truvari bench \
            --base "${TRUTH}" \
            --comp "${CALLER_VCF}" \
            --output "${OUTDIR}" \
            --reference "${REF_FA}" \
            --refdist 500 \
            --pctsize 0.7 \
            --pctseq 0.7 \
            --pctovl 0.0

        echo "Finished: ${SAMPLE} ${ITERATION_ID} ${CALLER}"

    done
done

echo
echo "========================================"
echo "TRUVARI RESAMPLING COMPLETE"
echo "Output: ${OUT_BASE}"
echo "========================================"