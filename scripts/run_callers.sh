#!/usr/bin/env bash
# =============================================================================
# run_callers.sh — Structural Variant Caller Execution
#
# Generates raw SV callsets from the sample-specific BAM and reference genome.
#
# Callers used in the study:
#   Manta              v1.6.0
#   DELLY              v1.2.6
#   LUMPY              v0.2.13
#   SVTyper            v0.7.1
#   GRIDSS             v2.13.2
#   WHAM-GRAPHENING    v1.7.0-311-g4e8c-dirty
#
# Usage:
#   bash run_callers.sh manta
#   bash run_callers.sh delly
#   bash run_callers.sh lumpy
#   bash run_callers.sh gridss
#   bash run_callers.sh wham
#   bash run_callers.sh all
#
# All sample-specific paths are defined in 00_config.sh.
# =============================================================================

set -euo pipefail

source "$(dirname "$0")/00_config.sh"

TARGET="${1:?Usage: $0 <manta|delly|lumpy|gridss|wham|all>}"

RAW_CALL_DIR="${OUT_DIR}/raw_callers"
mkdir -p "${RAW_CALL_DIR}"


# =============================================================================
# MANTA v1.6.0
# =============================================================================

run_manta() {

    echo "================================================"
    echo "Manta v1.6.0 — ${SAMPLE}"
    echo "================================================"

    local OUT="${RAW_CALL_DIR}/manta"
    local RUN_DIR="${OUT}/run"

    mkdir -p "${OUT}"
    rm -rf "${RUN_DIR}"

    "${MANTA_CONFIG}" \
        --bam "${BAM}" \
        --referenceFasta "${REF_FA}" \
        --runDir "${RUN_DIR}"

    "${RUN_DIR}/runWorkflow.py" \
        -m local \
        -j "${THREADS}"

    cp \
        "${RUN_DIR}/results/variants/diploidSV.vcf.gz" \
        "${OUT}/manta.raw.vcf.gz"

    echo "Manta output:"
    echo "${OUT}/manta.raw.vcf.gz"
}


# =============================================================================
# DELLY v1.2.6
# =============================================================================

run_delly() {

    echo "================================================"
    echo "DELLY v1.2.6 — ${SAMPLE}"
    echo "================================================"

    local OUT="${RAW_CALL_DIR}/delly"
    mkdir -p "${OUT}"

    "${DELLY_BIN}" call \
        -g "${REF_FA}" \
        "${BAM}" \
        > "${OUT}/delly.raw.vcf"

    echo "DELLY output:"
    echo "${OUT}/delly.raw.vcf"
}


# =============================================================================
# LUMPY v0.2.13 + SVTyper v0.7.1
# =============================================================================

run_lumpy() {

    echo "================================================"
    echo "LUMPY v0.2.13 + SVTyper v0.7.1 — ${SAMPLE}"
    echo "================================================"

    local OUT="${RAW_CALL_DIR}/lumpy"
    mkdir -p "${OUT}"

    echo "[1/5] Extracting discordant read pairs..."

    "${SAMTOOLS_BIN}" view \
        -b \
        -F 1294 \
        "${BAM}" \
        > "${OUT}/discordants.unsorted.bam"


    echo "[2/5] Extracting split reads..."

    "${SAMTOOLS_BIN}" view -h "${BAM}" \
        | "${LUMPY_SPLIT_SCRIPT}" -i stdin \
        | "${SAMTOOLS_BIN}" view -Sb - \
        > "${OUT}/splitters.unsorted.bam"


    echo "[3/5] Sorting evidence BAMs..."

    "${SAMTOOLS_BIN}" sort \
        "${OUT}/discordants.unsorted.bam" \
        -o "${OUT}/discordants.bam"

    "${SAMTOOLS_BIN}" sort \
        "${OUT}/splitters.unsorted.bam" \
        -o "${OUT}/splitters.bam"


    echo "[4/5] Running lumpyexpress..."

    "${LUMPYEXPRESS_BIN}" \
        -B "${BAM}" \
        -S "${OUT}/splitters.bam" \
        -D "${OUT}/discordants.bam" \
        -o "${OUT}/lumpy.raw.vcf"


    echo "[5/5] Genotyping with SVTyper..."

    "${SVTYPER_BIN}" \
        -i "${OUT}/lumpy.raw.vcf" \
        -B "${BAM}" \
        -S "${OUT}/splitters.bam" \
        > "${OUT}/lumpy.genotyped.vcf"


    echo "LUMPY output:"
    echo "${OUT}/lumpy.genotyped.vcf"
}


# =============================================================================
# GRIDSS v2.13.2
# =============================================================================

run_gridss() {

    echo "================================================"
    echo "GRIDSS v2.13.2 — ${SAMPLE}"
    echo "================================================"

    local OUT="${RAW_CALL_DIR}/gridss"
    mkdir -p "${OUT}"

    java -cp "${GRIDSS_JAR}" \
        gridss.CallVariants \
        OUTPUT="${OUT}/gridss.raw.vcf" \
        INPUT="${BAM}" \
        ASSEMBLY="${OUT}/gridss.assembly" \
        REFERENCE_SEQUENCE="${REF_FA}"

    echo "GRIDSS output:"
    echo "${OUT}/gridss.raw.vcf"
}


# =============================================================================
# WHAM-GRAPHENING
# v1.7.0-311-g4e8c-dirty
# =============================================================================

run_wham() {

    echo "================================================"
    echo "WHAM-GRAPHENING v1.7.0-311-g4e8c-dirty — ${SAMPLE}"
    echo "================================================"

    local OUT="${RAW_CALL_DIR}/wham"
    mkdir -p "${OUT}"

    "${WHAM_BIN}" \
        -f "${BAM}" \
        -a "${REF_FA}" \
        > "${OUT}/wham.raw.vcf" \
        2> "${OUT}/wham.err"

    echo "WHAM output:"
    echo "${OUT}/wham.raw.vcf"
}


# =============================================================================
# Dispatcher
# =============================================================================

case "${TARGET}" in

    manta)
        run_manta
        ;;

    delly)
        run_delly
        ;;

    lumpy)
        run_lumpy
        ;;

    gridss)
        run_gridss
        ;;

    wham)
        run_wham
        ;;

    all)
        run_manta
        run_delly
        run_lumpy
        run_gridss
        run_wham
        ;;

    *)
        echo "Unknown caller: ${TARGET}"
        echo "Usage: $0 <manta|delly|lumpy|gridss|wham|all>"
        exit 1
        ;;
esac

echo
echo "================================================"
echo "Caller execution complete."
echo "Raw callsets: ${RAW_CALL_DIR}"
echo "================================================"