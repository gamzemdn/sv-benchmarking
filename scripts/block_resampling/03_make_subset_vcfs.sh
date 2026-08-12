#!/usr/bin/env bash
# =============================================================================
# 03_make_subset_vcfs.sh
#
# Creates truth-set and caller-VCF subsets for all genomic block-resampling
# iterations of the sample selected in ../00_config.sh.
#
# For each iteration, the SAME selected genomic blocks are applied to:
#
#   - the preprocessed truth set
#   - Manta
#   - Delly
#   - Lumpy
#   - GRIDSS
#   - Wham
#
# This preserves a common genomic evaluation domain between the truth and
# caller VCFs within each resampling iteration.
#
# Inputs:
#   ${OUT_DIR}/block_resampling/resampled_blocks/${SAMPLE}/bootstrap_*.bed
#   ${TRUTH_FINAL}
#   final caller VCFs from 02_preprocess_callers.sh
#
# Outputs:
#   ${OUT_DIR}/block_resampling/subsets/${SAMPLE}/bootstrap_XXXX/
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
SUBSET_BASE="${BASE}/subsets/${SAMPLE}"

SUMMARY="${BASE}/${SAMPLE}.subset_record_counts.csv"


CALLERS=(
    manta
    delly
    lumpy
    gridss
    wham
)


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
# Input checks
# -----------------------------------------------------------------------------

echo "========================================"
echo "GENOMIC BLOCK SUBSET CREATION"
echo "========================================"
echo "Sample:       ${SAMPLE}"
echo "Truth VCF:    ${TRUTH_FINAL}"
echo "Block dir:    ${BLOCK_DIR}"
echo "Output dir:   ${SUBSET_BASE}"
echo


if [[ ! -f "${TRUTH_FINAL}" ]]; then

    echo "ERROR: Final preprocessed truth VCF not found:"
    echo "  ${TRUTH_FINAL}"
    echo
    echo "Run:"
    echo "  bash scripts/01_preprocess_truth.sh"

    exit 1
fi


if [[ ! -d "${BLOCK_DIR}" ]]; then

    echo "ERROR: Resampled-block directory not found:"
    echo "  ${BLOCK_DIR}"
    echo
    echo "Run 01_make_autosome_blocks.sh for both samples and then"
    echo "02_sample_blocks.py first."

    exit 1
fi


for caller in "${CALLERS[@]}"; do

    VCF="$(caller_vcf "${caller}")"

    if [[ ! -f "${VCF}" ]]; then

        echo "ERROR: Final caller VCF not found:"
        echo "  ${VCF}"

        exit 1
    fi

done


mkdir -p "${SUBSET_BASE}"


# -----------------------------------------------------------------------------
# Summary table
# -----------------------------------------------------------------------------

echo "Sample,Iteration,FileType,Caller,RecordCount,VCF" > "${SUMMARY}"


# -----------------------------------------------------------------------------
# Discover resampling BED files
# -----------------------------------------------------------------------------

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


# =============================================================================
# Create subsets
# =============================================================================

for BED in "${BED_FILES[@]}"; do

    ITERATION_ID="$(basename "${BED}" .bed)"

    ITERATION_OUT="${SUBSET_BASE}/${ITERATION_ID}"
    CALLER_OUT="${ITERATION_OUT}/caller"

    mkdir -p "${CALLER_OUT}"


    echo "----------------------------------------"
    echo "Sample:     ${SAMPLE}"
    echo "Iteration:  ${ITERATION_ID}"
    echo "BED:        ${BED}"
    echo "----------------------------------------"


    # =========================================================================
    # Truth subset
    # =========================================================================

    TRUTH_GZ="${ITERATION_OUT}/truth.vcf.gz"
    TRUTH_PLAIN="${ITERATION_OUT}/truth.vcf"


    "${BCFTOOLS_BIN}" view \
        -R "${BED}" \
        "${TRUTH_FINAL}" \
        -Oz \
        -o "${TRUTH_GZ}"


    tabix -f -p vcf \
        "${TRUTH_GZ}"


    # Plain VCF is retained because EvalSVcallers uses a plain-text truth VCF.
    "${BCFTOOLS_BIN}" view \
        "${TRUTH_GZ}" \
        -Ov \
        -o "${TRUTH_PLAIN}"


    TRUTH_COUNT="$(
        "${BCFTOOLS_BIN}" view \
            -H \
            "${TRUTH_GZ}" \
            | wc -l
    )"


    echo "Truth records: ${TRUTH_COUNT}"


    echo \
        "${SAMPLE},${ITERATION_ID},truth,truth,${TRUTH_COUNT},${TRUTH_GZ}" \
        >> "${SUMMARY}"


    # =========================================================================
    # Caller subsets
    # =========================================================================

    for CALLER in "${CALLERS[@]}"; do

        CALLER_IN="$(caller_vcf "${CALLER}")"

        CALLER_GZ="${CALLER_OUT}/${CALLER}.vcf.gz"
        CALLER_PLAIN="${CALLER_OUT}/${CALLER}.vcf"


        echo "Creating caller subset: ${CALLER}"


        "${BCFTOOLS_BIN}" view \
            -R "${BED}" \
            "${CALLER_IN}" \
            -Oz \
            -o "${CALLER_GZ}"


        tabix -f -p vcf \
            "${CALLER_GZ}"


        "${BCFTOOLS_BIN}" view \
            "${CALLER_GZ}" \
            -Ov \
            -o "${CALLER_PLAIN}"


        CALLER_COUNT="$(
            "${BCFTOOLS_BIN}" view \
                -H \
                "${CALLER_GZ}" \
                | wc -l
        )"


        echo "${CALLER} records: ${CALLER_COUNT}"


        echo \
            "${SAMPLE},${ITERATION_ID},caller,${CALLER},${CALLER_COUNT},${CALLER_GZ}" \
            >> "${SUMMARY}"

    done


    echo

done


# =============================================================================
# Final checks
# =============================================================================

N_ITERATIONS="$(
    find "${SUBSET_BASE}" \
        -maxdepth 1 \
        -type d \
        -name 'bootstrap_*' \
        | wc -l
)"


echo "========================================"
echo "SUBSET CREATION COMPLETE"
echo "========================================"
echo "Sample:              ${SAMPLE}"
echo "Iterations created:  ${N_ITERATIONS}"
echo "Summary table:       ${SUMMARY}"
echo "Output directory:    ${SUBSET_BASE}"
echo "========================================"