#!/usr/bin/env bash
# =============================================================================
# 01_preprocess_truth.sh — Truth-Set Preprocessing
#
# Prepares the structural-variant truth set used by all three benchmarking
# frameworks.
#
# Filtering strategy used in the study:
#
#   1. Restrict to autosomes chr1–chr22
#   2. Retain PASS records
#   3. Retain DEL and INS variants only
#   4. Retain variants with |SVLEN| >= 50 bp
#   5. Restrict to the GIAB high-confidence benchmark BED for HG002
#      (not applied to NA12878 because no corresponding BED was used)
#   6. bgzip/tabix index the final VCF
#
# Input:
#   TRUTH_VCF   — original sample-specific truth VCF
#
# Output:
#   TRUTH_FINAL — final preprocessing-ready truth VCF
#
# =============================================================================

set -euo pipefail

source "$(dirname "$0")/00_config.sh"

mkdir -p "${TRUTH_OUT}"


# -----------------------------------------------------------------------------
# Autosomal chromosomes
# -----------------------------------------------------------------------------

AUTOSOMES="chr1,chr2,chr3,chr4,chr5,chr6,chr7,chr8,chr9,chr10,chr11,chr12,chr13,chr14,chr15,chr16,chr17,chr18,chr19,chr20,chr21,chr22"


# =============================================================================
# Step 1 — Restrict to autosomes chr1–chr22
# =============================================================================

echo "================================================"
echo "Truth-set preprocessing — ${SAMPLE}"
echo "================================================"

echo "[1/5] Restricting to autosomes chr1–chr22..."

"${BCFTOOLS_BIN}" view \
    -r "${AUTOSOMES}" \
    -Oz \
    -o "${TRUTH_OUT}/truth.autosomes.vcf.gz" \
    "${TRUTH_VCF}"

tabix -f -p vcf "${TRUTH_OUT}/truth.autosomes.vcf.gz"


# =============================================================================
# Step 2 — PASS + DEL/INS filtering
# =============================================================================

echo "[2/5] Retaining PASS DEL/INS records..."

"${BCFTOOLS_BIN}" view \
    -f PASS \
    -i 'INFO/SVTYPE="DEL" || INFO/SVTYPE="INS"' \
    -Oz \
    -o "${TRUTH_OUT}/truth.pass.del_ins.vcf.gz" \
    "${TRUTH_OUT}/truth.autosomes.vcf.gz"

tabix -f -p vcf "${TRUTH_OUT}/truth.pass.del_ins.vcf.gz"


# =============================================================================
# Step 3 — Minimum SV length
# =============================================================================

echo "[3/5] Retaining variants with |SVLEN| >= ${SVLEN_MIN} bp..."

"${BCFTOOLS_BIN}" view \
    -i "(INFO/SVLEN>=${SVLEN_MIN} || INFO/SVLEN<=-${SVLEN_MIN})" \
    -Oz \
    -o "${TRUTH_OUT}/truth.min${SVLEN_MIN}.vcf.gz" \
    "${TRUTH_OUT}/truth.pass.del_ins.vcf.gz"

tabix -f -p vcf "${TRUTH_OUT}/truth.min${SVLEN_MIN}.vcf.gz"


# =============================================================================
# Step 4 — Sample-specific benchmark-region restriction
# =============================================================================

if [[ -n "${TRUTH_BED}" ]]; then

    echo "[4/5] Restricting ${SAMPLE} truth set to benchmark BED regions..."

    "${BCFTOOLS_BIN}" view \
        -R "${TRUTH_BED}" \
        -Oz \
        -o "${TRUTH_FINAL}" \
        "${TRUTH_OUT}/truth.min${SVLEN_MIN}.vcf.gz"

else

    echo "[4/5] No benchmark BED used for ${SAMPLE}; skipping region restriction."

    cp \
        "${TRUTH_OUT}/truth.min${SVLEN_MIN}.vcf.gz" \
        "${TRUTH_FINAL}"

fi


# =============================================================================
# Step 5 — Final index
# =============================================================================

echo "[5/5] Indexing final truth VCF..."

tabix -f -p vcf "${TRUTH_FINAL}"


# =============================================================================
# Summary
# =============================================================================

FINAL_COUNT="$(
    "${BCFTOOLS_BIN}" view \
        -H \
        "${TRUTH_FINAL}" \
        | wc -l
)"

DEL_COUNT="$(
    "${BCFTOOLS_BIN}" view \
        -H \
        -i 'INFO/SVTYPE="DEL"' \
        "${TRUTH_FINAL}" \
        | wc -l
)"

INS_COUNT="$(
    "${BCFTOOLS_BIN}" view \
        -H \
        -i 'INFO/SVTYPE="INS"' \
        "${TRUTH_FINAL}" \
        | wc -l
)"

echo ""
echo "================================================"
echo "Truth-set preprocessing complete."
echo "================================================"
echo "Sample:        ${SAMPLE}"
echo "Final VCF:     ${TRUTH_FINAL}"
echo "Total SVs:     ${FINAL_COUNT}"
echo "DEL:           ${DEL_COUNT}"
echo "INS:           ${INS_COUNT}"

if [[ -n "${TRUTH_BED}" ]]; then
    echo "BED restriction: applied"
else
    echo "BED restriction: not applied"
fi

echo "================================================"