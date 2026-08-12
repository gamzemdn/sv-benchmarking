#!/usr/bin/env bash
# =============================================================================
# 04_evaluate_evalsvcallers.sh — EvalSVcallers Evaluation
#
# Evaluates each preprocessed caller VCF against the corresponding
# preprocessed external truth set using EvalSVcallers.
#
# IMPORTANT:
#   The embedded NA12878 truth set available in EvalSVcallers (-r N)
#   was NOT used in this study.
#
#   Both HG002 and NA12878 were evaluated using externally supplied,
#   sample-specific truth sets through the -r2 option.
#
# Input caller VCFs have already been restricted during preprocessing to:
#   - autosomes chr1–chr22
#   - PASS records
#   - DEL and INS
#   - |SVLEN| >= 50 bp
#   - GIAB benchmark BED regions for HG002 only
#
# EvalSVcallers workflow:
#
#   1. Convert compressed preprocessing outputs to plain VCF using bcftools
#   2. Run convert_SV_callers_vcf.pl
#   3. Run evaluate_SV_callers.pl using external truth set (-r2)
#
# EvalSVcallers is distributed as Perl scripts and is executed directly from
# the downloaded repository rather than installed as a conventional package.
#
# Exact EvalSVcallers scripts used in the study:
#
# convert_SV_callers_vcf.pl
# SHA256:
# 27ae83446c09414ab529ea3871f1612de0c97679174e55f1e77ae65d7435fe4b
#
# evaluate_SV_callers.pl
# SHA256:
# e63661f68ec91283c7d2e8c9dc15c4e26c1a9ef0fcfbbfaf49844ed5f2c12fb6
#
# Runtime requirements:
#   - Perl
#   - bcftools
#   - sha256sum
#
# Usage:
#   bash 04_evaluate_evalsvcallers.sh manta
#   bash 04_evaluate_evalsvcallers.sh all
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
# EvalSVcallers scripts
# -----------------------------------------------------------------------------

CONVERT="${EVALSVCALLERS_DIR}/scripts/convert_SV_callers_vcf.pl"
EVALUATE="${EVALSVCALLERS_DIR}/scripts/evaluate_SV_callers.pl"


# -----------------------------------------------------------------------------
# Check required EvalSVcallers scripts
# -----------------------------------------------------------------------------

if [[ ! -f "${CONVERT}" ]]; then
    echo "ERROR: EvalSVcallers conversion script not found:"
    echo "  ${CONVERT}"
    exit 1
fi

if [[ ! -f "${EVALUATE}" ]]; then
    echo "ERROR: EvalSVcallers evaluation script not found:"
    echo "  ${EVALUATE}"
    exit 1
fi


# -----------------------------------------------------------------------------
# Check required executables
# -----------------------------------------------------------------------------

if ! command -v perl &> /dev/null; then
    echo "ERROR: Perl not found in PATH."
    exit 1
fi

if ! command -v "${BCFTOOLS_BIN}" &> /dev/null; then
    echo "ERROR: bcftools not found:"
    echo "  ${BCFTOOLS_BIN}"
    echo ""
    echo "Ensure bcftools is available in PATH or set BCFTOOLS_BIN in 00_config.sh."
    exit 1
fi

if ! command -v sha256sum &> /dev/null; then
    echo "ERROR: sha256sum not found in PATH."
    exit 1
fi


# -----------------------------------------------------------------------------
# Verify exact EvalSVcallers script files
# -----------------------------------------------------------------------------

EXPECTED_CONVERT_SHA256="27ae83446c09414ab529ea3871f1612de0c97679174e55f1e77ae65d7435fe4b"
EXPECTED_EVALUATE_SHA256="e63661f68ec91283c7d2e8c9dc15c4e26c1a9ef0fcfbbfaf49844ed5f2c12fb6"

ACTUAL_CONVERT_SHA256="$(sha256sum "${CONVERT}" | awk '{print $1}')"
ACTUAL_EVALUATE_SHA256="$(sha256sum "${EVALUATE}" | awk '{print $1}')"


if [[ "${ACTUAL_CONVERT_SHA256}" != "${EXPECTED_CONVERT_SHA256}" ]]; then

    echo "ERROR: SHA-256 mismatch for convert_SV_callers_vcf.pl"
    echo ""
    echo "Expected:"
    echo "  ${EXPECTED_CONVERT_SHA256}"
    echo ""
    echo "Observed:"
    echo "  ${ACTUAL_CONVERT_SHA256}"
    echo ""
    echo "The EvalSVcallers script differs from the file used in this study."

    exit 1
fi


if [[ "${ACTUAL_EVALUATE_SHA256}" != "${EXPECTED_EVALUATE_SHA256}" ]]; then

    echo "ERROR: SHA-256 mismatch for evaluate_SV_callers.pl"
    echo ""
    echo "Expected:"
    echo "  ${EXPECTED_EVALUATE_SHA256}"
    echo ""
    echo "Observed:"
    echo "  ${ACTUAL_EVALUATE_SHA256}"
    echo ""
    echo "The EvalSVcallers script differs from the file used in this study."

    exit 1
fi


echo "EvalSVcallers script verification passed."
echo "  convert_SV_callers_vcf.pl : ${ACTUAL_CONVERT_SHA256}"
echo "  evaluate_SV_callers.pl    : ${ACTUAL_EVALUATE_SHA256}"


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


# -----------------------------------------------------------------------------
# EvalSVcallers uses an externally supplied truth VCF through -r2.
#
# Convert the bgzip-compressed preprocessing output to plain VCF for the
# Perl evaluation script.
#
# No additional biological filtering is performed here.
# -----------------------------------------------------------------------------

mkdir -p "${EVALSV_OUT}"

EVALSV_TRUTH="${EVALSV_OUT}/${SAMPLE}.truth.evalsvcallers.vcf"

echo ""
echo "Preparing external truth VCF for EvalSVcallers..."

"${BCFTOOLS_BIN}" view \
    -Ov \
    -o "${EVALSV_TRUTH}" \
    "${TRUTH_FINAL}"


# -----------------------------------------------------------------------------
# Caller labels required by convert_SV_callers_vcf.pl -t
# -----------------------------------------------------------------------------

caller_label() {

    case "$1" in

        manta)
            echo "Manta"
            ;;

        delly)
            echo "DELLY"
            ;;

        lumpy)
            echo "Lumpy"
            ;;

        gridss)
            echo "GRIDSS"
            ;;

        wham)
            echo "Wham"
            ;;

        *)
            echo "ERROR: Unsupported caller '$1'." >&2
            return 1
            ;;

    esac
}


# =============================================================================
# EvalSVcallers evaluation
# =============================================================================

run_evalsv() {

    local CALLER="$1"
    local LABEL
    local CALLER_VCF
    local OUT
    local PLAIN_VCF
    local CONVERTED_VCF
    local OVERLAP_VCF

    LABEL="$(caller_label "${CALLER}")"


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
    # Output paths
    # -------------------------------------------------------------------------

    OUT="${EVALSV_OUT}/${CALLER}"

    mkdir -p "${OUT}"

    PLAIN_VCF="${OUT}/${CALLER}.evalsvcallers.input.vcf"
    CONVERTED_VCF="${OUT}/${CALLER}.converted.vcf"
    OVERLAP_VCF="${OUT}/${CALLER}.overlap.vcf"


    echo ""
    echo "================================================"
    echo "EvalSVcallers evaluation"
    echo "================================================"
    echo "Sample:       ${SAMPLE}"
    echo "Caller:       ${CALLER}"
    echo "Caller type:  ${LABEL}"
    echo "Truth mode:   external custom truth (-r2)"
    echo "Truth VCF:    ${EVALSV_TRUTH}"
    echo "Caller VCF:   ${CALLER_VCF}"
    echo ""


    # =========================================================================
    # Step 1 — Convert preprocessing output to plain VCF
    #
    # No additional biological filtering is performed here.
    #
    # PASS/DEL/INS/autosome/size filtering was already completed by
    # 02_preprocess_callers.sh.
    # =========================================================================

    echo "[1/3] Preparing plain VCF input..."

    "${BCFTOOLS_BIN}" view \
        -Ov \
        -o "${PLAIN_VCF}" \
        "${CALLER_VCF}"


    # =========================================================================
    # Step 2 — EvalSVcallers caller-specific format conversion
    # =========================================================================

    echo "[2/3] Running convert_SV_callers_vcf.pl (-t ${LABEL})..."

    perl "${CONVERT}" \
        -t "${LABEL}" \
        "${PLAIN_VCF}" \
        > "${CONVERTED_VCF}"


    # =========================================================================
    # Step 3 — Evaluation against external truth set
    #
    # -r2:
    #   use externally supplied truth VCF
    #
    # -of 3:
    #   EvalSVcallers output format used in the study
    #
    # The embedded NA12878 truth option (-r N) is intentionally not used.
    # =========================================================================

    echo "[3/3] Running evaluate_SV_callers.pl with external truth set (-r2)..."

    perl "${EVALUATE}" \
        -r2 "${EVALSV_TRUTH}" \
        "${CONVERTED_VCF}" \
        -of 3 \
        > "${OVERLAP_VCF}"


    echo ""
    echo "EvalSVcallers evaluation complete."
    echo "Output:"
    echo "  ${OVERLAP_VCF}"
    echo ""
}


# =============================================================================
# Dispatcher
# =============================================================================

TARGET="${1:?Usage: $0 <manta|delly|lumpy|gridss|wham|all>}"


if [[ "${TARGET}" == "all" ]]; then

    for C in "${CALLERS[@]}"; do
        run_evalsv "${C}"
    done

else

    run_evalsv "${TARGET}"

fi


echo ""
echo "================================================"
echo "EvalSVcallers evaluations complete."
echo "Results: ${EVALSV_OUT}"
echo "================================================"
echo ""