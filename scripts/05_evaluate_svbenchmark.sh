#!/usr/bin/env bash
# =============================================================================
# 05_evaluate_svbenchmark.sh — SVbenchmark Evaluation
#
# Evaluates each preprocessed caller VCF against the corresponding
# preprocessed truth set using SVbenchmark (svanalyzer benchmark).
#
# Input caller and truth VCFs have already been restricted during
# preprocessing to:
#
#   - autosomes chr1–chr22
#   - PASS records
#   - DEL and INS
#   - |SVLEN| >= 50 bp
#   - GIAB high-confidence benchmark BED regions for HG002 only
#
# SVbenchmark baseline configuration used in the study:
#
#   maxdist      = 100000
#   normshift    = 1.0
#   normsizediff = 1.0
#   normdist     = 1.0
#   minsize      = 0
#
# Conda environment:
#   svbenchmark
#
# Usage:
#   conda activate svbenchmark
#   bash 05_evaluate_svbenchmark.sh manta
#   bash 05_evaluate_svbenchmark.sh all
#
# =============================================================================

set -euo pipefail

source "$(dirname "$0")/00_config.sh"


# -----------------------------------------------------------------------------
# Supported callers
# -----------------------------------------------------------------------------

CALLERS=(
    manta
    delly
    lumpy
    gridss
    wham
)


# -----------------------------------------------------------------------------
# Check required executable
# -----------------------------------------------------------------------------

if ! command -v svanalyzer &> /dev/null; then

    echo "ERROR: svanalyzer not found in PATH."
    echo ""
    echo "Activate the SVbenchmark environment first:"
    echo ""
    echo "  conda activate svbenchmark"
    echo ""

    exit 1
fi


# -----------------------------------------------------------------------------
# Check preprocessed truth set
# -----------------------------------------------------------------------------

if [[ ! -f "${TRUTH_FINAL}" ]]; then

    echo "ERROR: Preprocessed truth VCF not found:"
    echo "  ${TRUTH_FINAL}"
    echo ""
    echo "Run truth-set preprocessing first:"
    echo "  bash 01_preprocess_truth.sh"

    exit 1
fi


# =============================================================================
# SVbenchmark evaluation
# =============================================================================

run_svbenchmark() {

    local CALLER="$1"
    local CALLER_VCF
    local OUT


    # -------------------------------------------------------------------------
    # Select preprocessed caller VCF
    # -------------------------------------------------------------------------

    case "${CALLER}" in

        manta)
            CALLER_VCF="${MANTA_OUT}/manta.final.vcf.gz"
            ;;

        delly)
            CALLER_VCF="${DELLY_OUT}/delly.final.vcf.gz"
            ;;

        lumpy)
            CALLER_VCF="${LUMPY_OUT}/lumpy.final.vcf.gz"
            ;;

        gridss)
            CALLER_VCF="${GRIDSS_OUT}/gridss.final.vcf.gz"
            ;;

        wham)
            CALLER_VCF="${WHAM_OUT}/wham.final.vcf.gz"
            ;;

        *)
            echo "ERROR: Unknown caller '${CALLER}'."
            echo "Supported callers: manta, delly, lumpy, gridss, wham"
            exit 1
            ;;
    esac


    # -------------------------------------------------------------------------
    # Input check
    # -------------------------------------------------------------------------

    if [[ ! -f "${CALLER_VCF}" ]]; then

        echo "ERROR: Preprocessed caller VCF not found:"
        echo "  ${CALLER_VCF}"
        echo ""
        echo "Run caller preprocessing first:"
        echo "  bash 02_preprocess_callers.sh ${CALLER}"

        exit 1
    fi


    # -------------------------------------------------------------------------
    # Output directory
    # -------------------------------------------------------------------------

    OUT="${SVBENCHMARK_OUT}/${CALLER}"

    mkdir -p "${OUT}"


    echo ""
    echo "================================================"
    echo "SVbenchmark evaluation"
    echo "================================================"
    echo "Sample:      ${SAMPLE}"
    echo "Caller:      ${CALLER}"
    echo "Truth VCF:   ${TRUTH_FINAL}"
    echo "Caller VCF:  ${CALLER_VCF}"
    echo ""
    echo "Baseline parameters:"
    echo "  maxdist      = 100000"
    echo "  normshift    = 1.0"
    echo "  normsizediff = 1.0"
    echo "  normdist     = 1.0"
    echo "  minsize      = 0"
    echo ""


    # -------------------------------------------------------------------------
    # SVbenchmark baseline evaluation
    # -------------------------------------------------------------------------

    svanalyzer benchmark \
        --ref          "${REF_FA}" \
        --test         "${CALLER_VCF}" \
        --truth        "${TRUTH_FINAL}" \
        --maxdist      100000 \
        --normshift    1.0 \
        --normsizediff 1.0 \
        --normdist     1.0 \
        --minsize      0 \
        --prefix       "${OUT}/${CALLER}"


    echo ""
    echo "SVbenchmark evaluation complete."
    echo "Output prefix:"
    echo "  ${OUT}/${CALLER}"
    echo ""
}


# =============================================================================
# Dispatcher
# =============================================================================

TARGET="${1:?Usage: $0 <manta|delly|lumpy|gridss|wham|all>}"


if [[ "${TARGET}" == "all" ]]; then

    for C in "${CALLERS[@]}"; do
        run_svbenchmark "${C}"
    done

else

    run_svbenchmark "${TARGET}"

fi


echo ""
echo "================================================"
echo "SVbenchmark evaluations complete."
echo "Results: ${SVBENCHMARK_OUT}"
echo "================================================"
echo ""