#!/usr/bin/env bash
# =============================================================================
# 02_preprocess_callers.sh — Caller VCF Preprocessing
#
# Prepares raw structural-variant caller outputs for benchmarking.
#
# Processing strategy used in the study:
#
#   0. Standardize caller representation using OctopuSV
#      - octopusv correct
#      - octopusv svcf2vcf
#   1. Restrict to autosomes chr1–chr22
#   2. Retain PASS records
#   3. Retain DEL and INS variants only
#   4. Retain variants with |SVLEN| >= 50 bp
#   5. Sort the VCF
#   6. Restrict to the GIAB high-confidence BED for HG002
#      (not applied to NA12878)
#   7. bgzip/tabix index the final VCF
#
# Usage:
#   bash 02_preprocess_callers.sh manta
#   bash 02_preprocess_callers.sh delly
#   bash 02_preprocess_callers.sh lumpy
#   bash 02_preprocess_callers.sh gridss
#   bash 02_preprocess_callers.sh wham
#
# =============================================================================

set -euo pipefail

source "$(dirname "$0")/00_config.sh"


# -----------------------------------------------------------------------------
# Caller selection
# -----------------------------------------------------------------------------

CALLER="${1:?Usage: $0 <manta|delly|lumpy|gridss|wham>}"

case "${CALLER}" in

    manta)
        RAW_VCF="${MANTA_RAW}"
        OUT="${MANTA_OUT}"
        ;;

    delly)
        RAW_VCF="${DELLY_RAW}"
        OUT="${DELLY_OUT}"
        ;;

    lumpy)
        RAW_VCF="${LUMPY_RAW}"
        OUT="${LUMPY_OUT}"
        ;;

    gridss)
        RAW_VCF="${GRIDSS_RAW}"
        OUT="${GRIDSS_OUT}"
        ;;

    wham)
        RAW_VCF="${WHAM_RAW}"
        OUT="${WHAM_OUT}"
        ;;

    *)
        echo "ERROR: Unknown caller '${CALLER}'."
        echo "Supported callers: manta, delly, lumpy, gridss, wham"
        exit 1
        ;;
esac


# -----------------------------------------------------------------------------
# Check input
# -----------------------------------------------------------------------------

if [[ ! -f "${RAW_VCF}" ]]; then
    echo "ERROR: Raw caller VCF not found:"
    echo "  ${RAW_VCF}"
    exit 1
fi


# -----------------------------------------------------------------------------
# Output setup
# -----------------------------------------------------------------------------

mkdir -p "${OUT}"

PREFIX="${OUT}/${CALLER}"

AUTOSOMES="chr1,chr2,chr3,chr4,chr5,chr6,chr7,chr8,chr9,chr10,chr11,chr12,chr13,chr14,chr15,chr16,chr17,chr18,chr19,chr20,chr21,chr22"


echo ""
echo "================================================"
echo "Caller preprocessing"
echo "Sample: ${SAMPLE}"
echo "Caller: ${CALLER}"
echo "================================================"
echo ""


# =============================================================================
# Step 0 — OctopuSV representation standardization
# =============================================================================

echo "[0/7] Standardizing caller VCF using OctopuSV..."

octopusv correct \
    "${RAW_VCF}" \
    "${PREFIX}.svcf"

octopusv svcf2vcf \
    -i "${PREFIX}.svcf" \
    -o "${PREFIX}.standardized.vcf"

bgzip -c \
    "${PREFIX}.standardized.vcf" \
    > "${PREFIX}.standardized.vcf.gz"

tabix -f -p vcf \
    "${PREFIX}.standardized.vcf.gz"


# =============================================================================
# Step 1 — Autosomes chr1–chr22
# =============================================================================

echo "[1/7] Restricting to autosomes chr1–chr22..."

"${BCFTOOLS_BIN}" view \
    -r "${AUTOSOMES}" \
    -Oz \
    -o "${PREFIX}.autosomes.vcf.gz" \
    "${PREFIX}.standardized.vcf.gz"

tabix -f -p vcf \
    "${PREFIX}.autosomes.vcf.gz"


# =============================================================================
# Step 2 — PASS filtering
# =============================================================================

echo "[2/7] Retaining PASS records..."

"${BCFTOOLS_BIN}" view \
    -f PASS \
    -Oz \
    -o "${PREFIX}.pass.vcf.gz" \
    "${PREFIX}.autosomes.vcf.gz"

tabix -f -p vcf \
    "${PREFIX}.pass.vcf.gz"


# =============================================================================
# Step 3 — DEL and INS only
# =============================================================================

echo "[3/7] Retaining DEL and INS variants..."

"${BCFTOOLS_BIN}" view \
    -i 'INFO/SVTYPE="DEL" || INFO/SVTYPE="INS"' \
    -Oz \
    -o "${PREFIX}.del_ins.vcf.gz" \
    "${PREFIX}.pass.vcf.gz"

tabix -f -p vcf \
    "${PREFIX}.del_ins.vcf.gz"


# =============================================================================
# Step 4 — Minimum SV length
# =============================================================================

echo "[4/7] Retaining variants with |SVLEN| >= ${SVLEN_MIN} bp..."

"${BCFTOOLS_BIN}" view \
    -i "(INFO/SVLEN>=${SVLEN_MIN} || INFO/SVLEN<=-${SVLEN_MIN})" \
    -Oz \
    -o "${PREFIX}.min${SVLEN_MIN}.vcf.gz" \
    "${PREFIX}.del_ins.vcf.gz"

tabix -f -p vcf \
    "${PREFIX}.min${SVLEN_MIN}.vcf.gz"


# =============================================================================
# Step 5 — Sort
# =============================================================================

echo "[5/7] Sorting VCF..."

"${BCFTOOLS_BIN}" sort \
    "${PREFIX}.min${SVLEN_MIN}.vcf.gz" \
    -Oz \
    -o "${PREFIX}.sorted.vcf.gz"

tabix -f -p vcf \
    "${PREFIX}.sorted.vcf.gz"


# =============================================================================
# Step 6 — Benchmark-region restriction
#
# HG002:
#   GIAB high-confidence BED applied.
#
# NA12878:
#   No corresponding BED was used in this study.
# =============================================================================

if [[ -n "${TRUTH_BED}" ]]; then

    echo "[6/7] Restricting ${SAMPLE} caller VCF to benchmark BED regions..."

    "${BCFTOOLS_BIN}" view \
        -R "${TRUTH_BED}" \
        -Oz \
        -o "${PREFIX}.final.vcf.gz" \
        "${PREFIX}.sorted.vcf.gz"

else

    echo "[6/7] No benchmark BED used for ${SAMPLE}; skipping region restriction."

    cp \
        "${PREFIX}.sorted.vcf.gz" \
        "${PREFIX}.final.vcf.gz"

fi


# =============================================================================
# Step 7 — Final index
# =============================================================================

echo "[7/7] Indexing final caller VCF..."

tabix -f -p vcf \
    "${PREFIX}.final.vcf.gz"


# =============================================================================
# QC summary
# =============================================================================

FINAL_COUNT="$(
    "${BCFTOOLS_BIN}" view \
        -H \
        "${PREFIX}.final.vcf.gz" \
        | wc -l
)"

DEL_COUNT="$(
    "${BCFTOOLS_BIN}" view \
        -H \
        -i 'INFO/SVTYPE="DEL"' \
        "${PREFIX}.final.vcf.gz" \
        | wc -l
)"

INS_COUNT="$(
    "${BCFTOOLS_BIN}" view \
        -H \
        -i 'INFO/SVTYPE="INS"' \
        "${PREFIX}.final.vcf.gz" \
        | wc -l
)"


echo ""
echo "================================================"
echo "Caller preprocessing complete."
echo "================================================"
echo "Sample:        ${SAMPLE}"
echo "Caller:        ${CALLER}"
echo "Final VCF:     ${PREFIX}.final.vcf.gz"
echo "Total SVs:     ${FINAL_COUNT}"
echo "DEL:           ${DEL_COUNT}"
echo "INS:           ${INS_COUNT}"

if [[ -n "${TRUTH_BED}" ]]; then
    echo "BED restriction: applied"
else
    echo "BED restriction: not applied"
fi

echo "================================================"
echo ""