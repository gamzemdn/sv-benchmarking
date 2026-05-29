#!/usr/bin/env bash
# =============================================================================
# 01_preprocess_truth.sh — Essential Truth Set Preparation
#
# Steps:
#   1. Restrict truth set to benchmark BED regions (HG002 only; skipped if no BED)
#   2. Retain variants with |SVLEN| >= 50 bp
#   3. bgzip + tabix index
# =============================================================================
set -euo pipefail

source "$(dirname "$0")/00_config.sh"

mkdir -p "${TRUTH_OUT}"

# ── Step 1: Restrict to benchmark BED regions (HG002 only) ──────────────────
if [[ -n "${TRUTH_BED}" ]]; then
    echo "[1/2] Filtering truth set to benchmark BED regions..."
    bcftools view \
        -R "${TRUTH_BED}" \
        -Oz -o "${TRUTH_OUT}/truth.bedfiltered.vcf.gz" \
        "${TRUTH_VCF}"
    tabix -f -p vcf "${TRUTH_OUT}/truth.bedfiltered.vcf.gz"
    BED_INPUT="${TRUTH_OUT}/truth.bedfiltered.vcf.gz"
else
    echo "[1/2] No BED file available (NA12878): skipping BED region restriction."
    BED_INPUT="${TRUTH_VCF}"
fi

# ── Step 2: SVLEN filter ────────────────────────────────────────────────────
echo "[2/2] Filtering by SV length (|SVLEN| >= ${SVLEN_MIN})..."
bcftools view \
    -i "(INFO/SVLEN>=${SVLEN_MIN} || INFO/SVLEN<=-${SVLEN_MIN})" \
    -Oz -o "${TRUTH_OUT}/truth.final.vcf.gz" \
    "${BED_INPUT}"
tabix -f -p vcf "${TRUTH_OUT}/truth.final.vcf.gz"

echo "Done. Final truth VCF: ${TRUTH_OUT}/truth.final.vcf.gz"
