#!/usr/bin/env bash
# =============================================================================
# 01_make_autosome_blocks.sh
#
# Creates non-overlapping 5 Mb autosomal genomic blocks for the sample
# currently selected in ../00_config.sh.
#
# Run this script once for NA12878 and once for HG002 after selecting the
# corresponding SAMPLE and REF_FA in 00_config.sh.
# =============================================================================

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
MAIN_SCRIPTS_DIR="$(cd "${SCRIPT_DIR}/.." && pwd)"

source "${MAIN_SCRIPTS_DIR}/00_config.sh"

BLOCK_SIZE=5000000
BASE="${OUT_DIR}/block_resampling"
BLOCK_DIR="${BASE}/blocks"

mkdir -p "${BLOCK_DIR}"

OUT_BED="${BLOCK_DIR}/${SAMPLE}.autosomes.5Mb.bed"

echo "========================================"
echo "GENOMIC BLOCK CREATION"
echo "========================================"
echo "Sample:       ${SAMPLE}"
echo "Reference:    ${REF_FA}"
echo "Block size:   ${BLOCK_SIZE} bp"
echo "Output BED:   ${OUT_BED}"
echo

if [[ ! -f "${REF_FA}" ]]; then
    echo "ERROR: Reference FASTA not found:"
    echo "  ${REF_FA}"
    exit 1
fi

if [[ ! -f "${REF_FA}.fai" ]]; then
    echo "Reference FASTA index not found."
    echo "Creating with samtools faidx..."
    samtools faidx "${REF_FA}"
fi

awk -v block="${BLOCK_SIZE}" '
BEGIN {
    OFS="\t"
}

$1 ~ /^chr([1-9]|1[0-9]|2[0-2])$/ {

    chr=$1
    len=$2

    for (start=0; start<len; start+=block) {

        end=start+block

        if (end>len)
            end=len

        print chr,start,end
    }
}
' "${REF_FA}.fai" > "${OUT_BED}"

N_BLOCKS="$(wc -l < "${OUT_BED}")"

echo
echo "Block creation complete."
echo "Sample:          ${SAMPLE}"
echo "Number of blocks: ${N_BLOCKS}"
echo "Output:          ${OUT_BED}"
echo
echo "First five blocks:"
head -5 "${OUT_BED}"
echo
echo "Last five blocks:"
tail -5 "${OUT_BED}"
echo "========================================"