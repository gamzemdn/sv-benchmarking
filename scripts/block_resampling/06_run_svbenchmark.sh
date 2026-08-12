#!/usr/bin/env bash
# =============================================================================
# 06_run_svbenchmark.sh
#
# Re-runs SVbenchmark under the study baseline configuration for every
# genomic block-resampling iteration of the selected sample.
#
# Baseline:
#   maxdist      = 100000
#   normshift    = 1.0
#   normsizediff = 1.0
#   normdist     = 1.0
#   minsize      = 0
#
# Run inside the SVbenchmark / svanalyzer environment.
# =============================================================================

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
MAIN_SCRIPTS_DIR="$(cd "${SCRIPT_DIR}/.." && pwd)"

source "${MAIN_SCRIPTS_DIR}/00_config.sh"

BASE="${OUT_DIR}/block_resampling"

SUBSET_BASE="${BASE}/subsets/${SAMPLE}"

OUT_BASE="${BASE}/outputs/svbenchmark_default/${SAMPLE}"

CALLERS=(
    manta
    delly
    lumpy
    gridss
    wham
)

if ! command -v svanalyzer >/dev/null 2>&1; then
    echo "ERROR: svanalyzer not found in PATH."
    echo "Activate the SVbenchmark environment first."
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
    echo "ERROR: No resampling iterations found."
    exit 1
fi

echo "========================================"
echo "SVBENCHMARK GENOMIC BLOCK RESAMPLING"
echo "========================================"
echo "Sample:      ${SAMPLE}"
echo "Iterations:  ${#ITERATION_DIRS[@]}"
echo "Reference:   ${REF_FA}"
echo
echo "Baseline parameters:"
echo "  maxdist      = 100000"
echo "  normshift    = 1.0"
echo "  normsizediff = 1.0"
echo "  normdist     = 1.0"
echo "  minsize      = 0"
echo "========================================"

for ITERATION_DIR in "${ITERATION_DIRS[@]}"; do

    ITERATION_ID="$(basename "${ITERATION_DIR}")"

    TRUTH="${ITERATION_DIR}/truth.vcf.gz"

    if [[ ! -f "${TRUTH}" ]]; then
        echo "ERROR: Truth subset not found: ${TRUTH}"
        exit 1
    fi

    for CALLER in "${CALLERS[@]}"; do

        CALLER_VCF="${ITERATION_DIR}/caller/${CALLER}.vcf.gz"

        OUTDIR="${OUT_BASE}/${ITERATION_ID}/${CALLER}"

        if [[ ! -f "${CALLER_VCF}" ]]; then
            echo "ERROR: Caller subset not found: ${CALLER_VCF}"
            exit 1
        fi

        if [[ -f "${OUTDIR}/benchmark.report" ]]; then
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

            svanalyzer benchmark \
                --ref "${REF_FA}" \
                --test "${CALLER_VCF}" \
                --truth "${TRUTH}" \
                --maxdist 100000 \
                --normshift 1.0 \
                --normsizediff 1.0 \
                --normdist 1.0 \
                --minsize 0 \
                --prefix benchmark \
                > run.log 2>&1
        )

        echo "Finished: ${SAMPLE} ${ITERATION_ID} ${CALLER}"

    done
done

echo
echo "========================================"
echo "SVBENCHMARK RESAMPLING COMPLETE"
echo "Output: ${OUT_BASE}"
echo "========================================"