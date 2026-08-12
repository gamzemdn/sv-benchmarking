#!/usr/bin/env bash
# =============================================================================
# 03_evaluate_truvari.sh — Truvari Benchmark Evaluation
#
# Evaluates each preprocessed caller VCF against the corresponding
# preprocessed truth set using Truvari.
#
# Evaluation domain:
#
#   HG002:
#       GIAB high-confidence benchmark BED is supplied through --includebed.
#
#   NA12878:
#       No benchmark BED is supplied because no corresponding BED was used
#       in this study.
#
# Input VCFs have already been restricted during preprocessing to:
#   - autosomes chr1–chr22
#   - PASS records
#   - DEL and INS
#   - |SVLEN| >= 50 bp
#
# Truvari configuration used for the baseline analysis:
#
#   refdist = 500
#   pctsize = 0.7
#   pctseq  = 0.7
#   pctovl  = 0.0
#
# Conda environment:
#   truvari
#
# Usage:
#   conda activate truvari
#   bash 03_evaluate_truvari.sh manta
#   bash 03_evaluate_truvari.sh all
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


# =============================================================================
# Truvari evaluation
# =============================================================================

run_truvari() {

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
    # Input checks
    # -------------------------------------------------------------------------

    if [[ ! -f "${TRUTH_FINAL}" ]]; then

        echo "ERROR: Preprocessed truth VCF not found:"
        echo "  ${TRUTH_FINAL}"
        echo ""
        echo "Run truth-set preprocessing first:"
        echo "  bash 01_preprocess_truth.sh"

        exit 1
    fi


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
    #
    # Truvari requires the benchmark output directory not to pre-exist.
    # -------------------------------------------------------------------------

    OUT="${TRUVARI_OUT}/${CALLER}"

    mkdir -p "${TRUVARI_OUT}"
    rm -rf "${OUT}"


    echo ""
    echo "================================================"
    echo "Truvari benchmark"
    echo "================================================"
    echo "Sample: ${SAMPLE}"
    echo "Caller: ${CALLER}"
    echo "Truth:  ${TRUTH_FINAL}"
    echo "Caller VCF: ${CALLER_VCF}"
    echo ""


    # -------------------------------------------------------------------------
    # Benchmark-region argument
    # -------------------------------------------------------------------------

    local BED_ARGS=()

    if [[ -n "${TRUTH_BED}" ]]; then

        BED_ARGS=(
            --includebed "${TRUTH_BED}"
        )

        echo "Benchmark BED: ${TRUTH_BED}"

    else

        echo "Benchmark BED: not applied"

    fi


    # -------------------------------------------------------------------------
    # Truvari baseline evaluation
    # -------------------------------------------------------------------------

    echo ""
    echo "Running Truvari with:"
    echo "  refdist = 500"
    echo "  pctsize = 0.7"
    echo "  pctseq  = 0.7"
    echo "  pctovl  = 0.0"
    echo ""


    truvari bench \
        --base      "${TRUTH_FINAL}" \
        --comp      "${CALLER_VCF}" \
        --output    "${OUT}" \
        --reference "${REF_FA}" \
        --refdist   500 \
        --pctsize   0.7 \
        --pctseq    0.7 \
        --pctovl    0.0 \
        "${BED_ARGS[@]}"


    echo ""
    echo "Truvari evaluation complete."
    echo "Summary:"
    echo "  ${OUT}/summary.json"
    echo ""
}


# =============================================================================
# Dispatcher
# =============================================================================

TARGET="${1:?Usage: $0 <manta|delly|lumpy|gridss|wham|all>}"


if [[ "${TARGET}" == "all" ]]; then

    for C in "${CALLERS[@]}"; do
        run_truvari "${C}"
    done

else

    run_truvari "${TARGET}"

fi


echo ""
echo "================================================"
echo "Truvari evaluations complete."
echo "Results: ${TRUVARI_OUT}"
echo "================================================"
echo ""