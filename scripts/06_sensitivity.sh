#!/usr/bin/env bash
# =============================================================================
# 06_sensitivity.sh — Parameter Sensitivity Analysis
#
# Re-runs each framework under the alternative parameter configurations
# reported in the manuscript (Run 1 = default, Runs 2-5 = variations).
# Run each framework block in its OWN conda environment.
#
# Usage:
#   conda activate truvari      && bash 06_sensitivity.sh truvari      <caller|all>
#   conda activate evalsvcallers&& bash 06_sensitivity.sh evalsv       <caller|all>
#   conda activate svbenchmark  && bash 06_sensitivity.sh svbenchmark  <caller|all>
#
# Output: ${EVAL_OUT}/sensitivity/<framework>/<caller>/run<N>/
# =============================================================================
set -euo pipefail

source "$(dirname "$0")/00_config.sh"

FRAMEWORK="${1:?Usage: $0 <truvari|evalsv|svbenchmark> <caller|all>}"
TARGET="${2:?Usage: $0 <framework> <caller|all>}"
CALLERS=(manta delly lumpy gridss wham)
SENS_OUT="${EVAL_OUT}/sensitivity"

caller_vcf() {
    case "$1" in
        manta)  echo "${MANTA_OUT}/manta.final.vcf.gz"   ;;
        delly)  echo "${DELLY_OUT}/delly.final.vcf.gz"   ;;
        lumpy)  echo "${LUMPY_OUT}/lumpy.final.vcf.gz"   ;;
        gridss) echo "${GRIDSS_OUT}/gridss.final.vcf.gz" ;;
        wham)   echo "${WHAM_OUT}/wham.final.vcf.gz"     ;;
        *) echo "Unknown caller: $1" >&2; exit 1 ;;
    esac
}

# -----------------------------------------------------------------------------
# Truvari configurations
#   Run 1  refdist=500  pctsize=0.7 pctsim=0.7 pctovl=0.0   (default)
#   Run 2  refdist=100  pctsize=0.7 pctsim=0.7 pctovl=0.0
#   Run 3  refdist=1000 pctsize=0.7 pctsim=0.7 pctovl=0.0
#   Run 4  refdist=500  pctsize=0.5 pctsim=0.7 pctovl=0.0
#   Run 5  refdist=500  pctsize=0.7 pctsim=0.5 pctovl=0.3
# -----------------------------------------------------------------------------
run_truvari_sens() {
    local CALLER="$1"; local VCF; VCF="$(caller_vcf "${CALLER}")"
    local BED_ARG=""; [[ -n "${TRUTH_BED}" ]] && BED_ARG="--includebed ${TRUTH_BED}"

    local RD=(500 100 1000 500 500)
    local PS=(0.7 0.7 0.7  0.5 0.7)
    local PSM=(0.7 0.7 0.7 0.7 0.5)
    local PO=(0.0 0.0 0.0  0.0 0.3)

    for i in 0 1 2 3 4; do
        local N=$((i+1))
        local OUT="${SENS_OUT}/truvari/${CALLER}/run${N}"
        rm -rf "${OUT}"
        echo "--- Truvari ${CALLER} run${N} (refdist=${RD[$i]} pctsize=${PS[$i]} pctseq=${PSM[$i]} pctovl=${PO[$i]}) ---"
        truvari bench \
            --base "${TRUTH_VCF}" --comp "${VCF}" \
            --output "${OUT}" --reference "${REF_FA}" \
            --refdist "${RD[$i]}" --pctsize "${PS[$i]}" \
            --pctseq "${PSM[$i]}" --pctovl "${PO[$i]}" \
            ${BED_ARG}
    done
}

# -----------------------------------------------------------------------------
# EvalSVcallers configurations
#   Run 1  min_ovl=0.5 xlen=2000000 ref_xlen=2000000 min_ins=200  (default)
#   Run 2  min_ovl=0.3 ...
#   Run 3  min_ovl=0.7 ...
#   Run 4  min_ovl=0.5 xlen=50000   ...
#   Run 5  min_ovl=0.5 ... min_ins=500
# -----------------------------------------------------------------------------
run_evalsv_sens() {
    local CALLER="$1"
    local CONVERT="${EVALSVCALLERS_DIR}/scripts/convert_SV_callers_vcf.pl"
    local EVALUATE="${EVALSVCALLERS_DIR}/scripts/evaluate_SV_callers.pl"
    local LABEL
    case "${CALLER}" in
        manta) LABEL="Manta";; delly) LABEL="DELLY";; lumpy) LABEL="Lumpy";;
        gridss) LABEL="GRIDSS";; wham) LABEL="Wham";;
    esac
    local VCF; VCF="$(caller_vcf "${CALLER}")"

    local MO=(0.5 0.3 0.7 0.5 0.5)
    local XL=(2000000 2000000 2000000 50000 2000000)
    local MI=(200 200 200 200 500)

    for i in 0 1 2 3 4; do
        local N=$((i+1))
        local OUT="${SENS_OUT}/evalsvcallers/${CALLER}/run${N}"
        mkdir -p "${OUT}"
        echo "--- EvalSVcallers ${CALLER} run${N} (min_ovl=${MO[$i]} xlen=${XL[$i]} min_ins=${MI[$i]}) ---"
        bcftools view -f PASS "${VCF}" -Oz -o "${OUT}/${CALLER}.pass.vcf.gz"
        tabix -f -p vcf "${OUT}/${CALLER}.pass.vcf.gz"
        "${CONVERT}" -t "${LABEL}" "${OUT}/${CALLER}.pass.vcf.gz" > "${OUT}/${CALLER}_converted.vcf"
        "${EVALUATE}" -r2 "${TRUTH_VCF}" "${OUT}/${CALLER}_converted.vcf" \
            -mo "${MO[$i]}" -xl "${XL[$i]}" -mins "${MI[$i]}" -of 3 \
            > "${OUT}/${CALLER}_overlap.vcf"
    done
    echo "  [!] Verify EvalSVcallers flag names (-mo/-xl/-mins) against your installed version's help."
}

# -----------------------------------------------------------------------------
# SVbenchmark configurations
#   Run 1  maxdist=100000 normshift=0.2 normsizediff=0.2 normdist=0.2 (default)
#   Run 2  maxdist=1000   ...
#   Run 3  normshift=0.1  ...
#   Run 4  normsizediff=0.1 ...
#   Run 5  normdist=0.1   ...
# -----------------------------------------------------------------------------
run_svbenchmark_sens() {
    local CALLER="$1"; local VCF; VCF="$(caller_vcf "${CALLER}")"

    local MD=(100000 1000 100000 100000 100000)
    local NS=(0.2 0.2 0.1 0.2 0.2)
    local NSD=(0.2 0.2 0.2 0.1 0.2)
    local ND=(0.2 0.2 0.2 0.2 0.1)

    for i in 0 1 2 3 4; do
        local N=$((i+1))
        local OUT="${SENS_OUT}/svbenchmark/${CALLER}/run${N}"
        mkdir -p "${OUT}"
        echo "--- SVbenchmark ${CALLER} run${N} (maxdist=${MD[$i]} normshift=${NS[$i]} normsizediff=${NSD[$i]} normdist=${ND[$i]}) ---"
        svanalyzer benchmark \
            --ref "${REF_FA}" --test "${VCF}" --truth "${TRUTH_VCF}" \
            --maxdist "${MD[$i]}" --normshift "${NS[$i]}" \
            --normsizediff "${NSD[$i]}" --normdist "${ND[$i]}" \
            --prefix "${OUT}/${CALLER}"
    done
}

dispatch() {
    case "${FRAMEWORK}" in
        truvari)     run_truvari_sens "$1" ;;
        evalsv)      run_evalsv_sens "$1" ;;
        svbenchmark) run_svbenchmark_sens "$1" ;;
        *) echo "Unknown framework: ${FRAMEWORK}"; exit 1 ;;
    esac
}

if [[ "${TARGET}" == "all" ]]; then
    for C in "${CALLERS[@]}"; do dispatch "${C}"; done
else
    dispatch "${TARGET}"
fi

echo "=== Sensitivity analysis complete (${FRAMEWORK}). Results: ${SENS_OUT}/${FRAMEWORK} ==="
