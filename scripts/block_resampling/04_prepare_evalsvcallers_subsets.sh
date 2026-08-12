#!/usr/bin/env bash
# =============================================================================
# 04_prepare_evalsvcallers_subsets.sh
#
# Prepares EvalSVcallers-formatted caller subsets for all genomic
# block-resampling iterations of the sample selected in ../00_config.sh.
#
# Original analysis logic preserved:
#
#   1. Convert each FINAL preprocessed caller VCF to EvalSVcallers format once.
#   2. For each resampling iteration, restrict the converted caller records
#      to the selected genomic blocks using CHROM and POS.
#
# The corresponding truth subset is already produced by:
#
#   03_make_subset_vcfs.sh
#
# and is located at:
#
#   block_resampling/subsets/${SAMPLE}/bootstrap_XXXX/truth.vcf
#
# =============================================================================

set -euo pipefail


# -----------------------------------------------------------------------------
# Configuration
# -----------------------------------------------------------------------------

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
MAIN_SCRIPTS_DIR="$(cd "${SCRIPT_DIR}/.." && pwd)"

source "${MAIN_SCRIPTS_DIR}/00_config.sh"


BASE="${OUT_DIR}/block_resampling"

BLOCK_DIR="${BASE}/resampled_blocks/${SAMPLE}"

PREP_DIR="${BASE}/evalsvcallers_prepared/${SAMPLE}"

FULL_CONVERTED_DIR="${PREP_DIR}/caller"

SUBSET_OUT="${BASE}/evalsvcallers_subsets/${SAMPLE}"

SUMMARY="${BASE}/${SAMPLE}.evalsvcallers_subset_record_counts.csv"


CALLERS=(
    manta
    delly
    lumpy
    gridss
    wham
)


# -----------------------------------------------------------------------------
# EvalSVcallers conversion script
# -----------------------------------------------------------------------------

CONVERT="${EVALSVCALLERS_DIR}/scripts/convert_SV_callers_vcf.pl"

EXPECTED_CONVERT_SHA256="27ae83446c09414ab529ea3871f1612de0c97679174e55f1e77ae65d7435fe4b"


# -----------------------------------------------------------------------------
# Return final preprocessed VCF for a caller
# -----------------------------------------------------------------------------

caller_vcf() {

    case "$1" in

        manta)
            printf '%s\n' "${MANTA_OUT}/manta.final.vcf.gz"
            ;;

        delly)
            printf '%s\n' "${DELLY_OUT}/delly.final.vcf.gz"
            ;;

        lumpy)
            printf '%s\n' "${LUMPY_OUT}/lumpy.final.vcf.gz"
            ;;

        gridss)
            printf '%s\n' "${GRIDSS_OUT}/gridss.final.vcf.gz"
            ;;

        wham)
            printf '%s\n' "${WHAM_OUT}/wham.final.vcf.gz"
            ;;

        *)
            echo "ERROR: Unsupported caller: $1" >&2
            exit 1
            ;;
    esac
}


# -----------------------------------------------------------------------------
# Caller labels required by EvalSVcallers conversion script
# -----------------------------------------------------------------------------

caller_label() {

    case "$1" in

        manta)
            printf '%s\n' "Manta"
            ;;

        delly)
            printf '%s\n' "DELLY"
            ;;

        lumpy)
            printf '%s\n' "Lumpy"
            ;;

        gridss)
            printf '%s\n' "GRIDSS"
            ;;

        wham)
            printf '%s\n' "Wham"
            ;;

        *)
            echo "ERROR: Unsupported caller: $1" >&2
            exit 1
            ;;
    esac
}


# -----------------------------------------------------------------------------
# Filter EvalSVcallers-converted records by BED
#
# Converted EvalSVcallers format:
#   column 1 = chromosome
#   column 2 = position
#
# BED coordinates are 0-based half-open.
# VCF-like POS values are converted to 0-based using POS - 1.
#
# This reproduces the filtering strategy used in the original analysis.
# -----------------------------------------------------------------------------

filter_converted_by_bed() {

    local BED="$1"
    local INPUT="$2"
    local OUTPUT="$3"

    awk '
        BEGIN {
            OFS="\t"
        }

        # First input file: BED intervals
        NR == FNR {

            chr=$1

            n[chr]++

            start[chr,n[chr]]=$2
            end[chr,n[chr]]=$3

            next
        }

        # Preserve possible header/comment lines
        /^#/ {
            print
            next
        }

        # Ignore malformed or empty rows
        NF < 2 {
            next
        }

        {
            chr=$1
            pos0=$2-1

            for (i=1; i<=n[chr]; i++) {

                if (
                    pos0 >= start[chr,i] &&
                    pos0 < end[chr,i]
                ) {
                    print
                    next
                }
            }
        }

    ' "${BED}" "${INPUT}" > "${OUTPUT}"
}


# -----------------------------------------------------------------------------
# Count non-header records
# -----------------------------------------------------------------------------

count_records() {

    local FILE="$1"

    awk '
        BEGIN {
            c=0
        }

        /^#/ {
            next
        }

        NF > 0 {
            c++
        }

        END {
            print c
        }
    ' "${FILE}"
}


# =============================================================================
# Input checks
# =============================================================================

echo "========================================"
echo "PREPARE EVALSVCALLERS RESAMPLING INPUTS"
echo "========================================"
echo "Sample:       ${SAMPLE}"
echo "Block dir:    ${BLOCK_DIR}"
echo "Output dir:   ${SUBSET_OUT}"
echo


if [[ ! -f "${CONVERT}" ]]; then

    echo "ERROR: EvalSVcallers conversion script not found:"
    echo "  ${CONVERT}"

    exit 1
fi


if ! command -v sha256sum >/dev/null 2>&1; then

    echo "ERROR: sha256sum not found in PATH."

    exit 1
fi


ACTUAL_SHA256="$(
    sha256sum "${CONVERT}" \
        | awk '{print $1}'
)"


if [[ "${ACTUAL_SHA256}" != "${EXPECTED_CONVERT_SHA256}" ]]; then

    echo "ERROR: EvalSVcallers conversion-script SHA-256 mismatch."
    echo
    echo "Expected:"
    echo "  ${EXPECTED_CONVERT_SHA256}"
    echo
    echo "Observed:"
    echo "  ${ACTUAL_SHA256}"

    exit 1
fi


if [[ ! -d "${BLOCK_DIR}" ]]; then

    echo "ERROR: Resampled block directory not found:"
    echo "  ${BLOCK_DIR}"

    exit 1
fi


mkdir -p "${FULL_CONVERTED_DIR}"
mkdir -p "${SUBSET_OUT}"


# =============================================================================
# Step 1 — Prepare whole-sample converted caller files
# =============================================================================

echo
echo "Preparing full EvalSVcallers-converted caller inputs..."
echo


for CALLER in "${CALLERS[@]}"; do

    CALLER_IN="$(caller_vcf "${CALLER}")"
    LABEL="$(caller_label "${CALLER}")"

    PLAIN_VCF="${PREP_DIR}/${CALLER}.input.vcf"

    CONVERTED_VCF="${FULL_CONVERTED_DIR}/${CALLER}.converted.vcf"


    if [[ ! -f "${CALLER_IN}" ]]; then

        echo "ERROR: Final preprocessed caller VCF not found:"
        echo "  ${CALLER_IN}"

        exit 1
    fi


    echo "Caller: ${CALLER}"
    echo "Label:  ${LABEL}"


    "${BCFTOOLS_BIN}" view \
        -Ov \
        -o "${PLAIN_VCF}" \
        "${CALLER_IN}"


    perl "${CONVERT}" \
        -t "${LABEL}" \
        "${PLAIN_VCF}" \
        > "${CONVERTED_VCF}"


    if [[ ! -s "${CONVERTED_VCF}" ]]; then

        echo "ERROR: Converted EvalSVcallers file is empty:"
        echo "  ${CONVERTED_VCF}"

        exit 1
    fi


    N_FULL="$(count_records "${CONVERTED_VCF}")"

    echo "Converted records: ${N_FULL}"
    echo

done


# =============================================================================
# Step 2 — Create converted caller subsets for every iteration
# =============================================================================

echo "Sample,Iteration,Caller,RecordCount,VCF" > "${SUMMARY}"


shopt -s nullglob

BED_FILES=(
    "${BLOCK_DIR}"/bootstrap_*.bed
)

shopt -u nullglob


if [[ "${#BED_FILES[@]}" -eq 0 ]]; then

    echo "ERROR: No resampling BED files found in:"
    echo "  ${BLOCK_DIR}"

    exit 1
fi


echo "Number of iterations found: ${#BED_FILES[@]}"
echo


for BED in "${BED_FILES[@]}"; do

    ITERATION_ID="$(basename "${BED}" .bed)"

    ITERATION_OUT="${SUBSET_OUT}/${ITERATION_ID}/caller"

    mkdir -p "${ITERATION_OUT}"


    echo "----------------------------------------"
    echo "Sample:     ${SAMPLE}"
    echo "Iteration:  ${ITERATION_ID}"
    echo "----------------------------------------"


    for CALLER in "${CALLERS[@]}"; do

        INPUT_VCF="${FULL_CONVERTED_DIR}/${CALLER}.converted.vcf"

        OUTPUT_VCF="${ITERATION_OUT}/${CALLER}.vcf"


        filter_converted_by_bed \
            "${BED}" \
            "${INPUT_VCF}" \
            "${OUTPUT_VCF}"


        N_RECORDS="$(count_records "${OUTPUT_VCF}")"


        echo "${CALLER}: ${N_RECORDS} records"


        echo \
            "${SAMPLE},${ITERATION_ID},${CALLER},${N_RECORDS},${OUTPUT_VCF}" \
            >> "${SUMMARY}"

    done


    echo

done


# =============================================================================
# Final summary
# =============================================================================

N_ITERATIONS="${#BED_FILES[@]}"

EXPECTED_ROWS="$(
    (
        N_ITERATIONS * ${#CALLERS[@]}
    ) + 1
)"

ACTUAL_ROWS="$(
    wc -l < "${SUMMARY}"
)"


echo "========================================"
echo "EVALSVCALLERS SUBSET PREPARATION COMPLETE"
echo "========================================"
echo "Sample:                ${SAMPLE}"
echo "Iterations:            ${N_ITERATIONS}"
echo "Callers:               ${#CALLERS[@]}"
echo "Expected summary rows: ${EXPECTED_ROWS}"
echo "Actual summary rows:   ${ACTUAL_ROWS}"
echo "Summary:               ${SUMMARY}"
echo "========================================"