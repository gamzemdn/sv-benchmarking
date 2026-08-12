#!/usr/bin/env bash
# =============================================================================
# 06_sensitivity.sh — Systematic Parameter Sensitivity Analysis
#
# Runs one-factor-at-a-time (OFAT) parameter sensitivity analyses for:
#
#   - Truvari
#   - EvalSVcallers
#   - SVbenchmark / svanalyzer
#
# IMPORTANT:
#   Each framework should be run from its corresponding software environment.
#   This script does NOT activate Conda environments automatically.
#
# Inputs are the FINAL preprocessed truth and caller VCFs produced by:
#
#   01_preprocess_truth.sh
#   02_preprocess_callers.sh
#
# No additional biological filtering is performed during sensitivity analysis.
#
# Configuration files expected in ../configs:
#
#   truvari_configs.tsv
#   evalsvcallers_configs.tsv
#   svbenchmark_configs.tsv
#
# Usage:
#
#   bash 06_sensitivity.sh truvari all
#   bash 06_sensitivity.sh evalsvcallers all
#   bash 06_sensitivity.sh svbenchmark all
#
# Run one caller only:
#
#   bash 06_sensitivity.sh truvari manta
#
# Optional third argument:
#
#   ALL       -> baseline + all OFAT configurations (default)
#   BASELINE  -> baseline only
#   OFAT      -> OFAT alternatives only
#   <ID>      -> one exact configuration ID
#
# Re-run completed analyses:
#
#   FORCE=1 bash 06_sensitivity.sh truvari all
#
# =============================================================================

set -Eeuo pipefail


# -----------------------------------------------------------------------------
# Paths and central configuration
# -----------------------------------------------------------------------------

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "${SCRIPT_DIR}/.." && pwd)"

source "${SCRIPT_DIR}/00_config.sh"

CONFIG_DIR="${CONFIG_DIR:-${REPO_ROOT}/configs}"


# -----------------------------------------------------------------------------
# Command-line arguments
# -----------------------------------------------------------------------------

FRAMEWORK="${1:?Usage: $0 <truvari|evalsvcallers|svbenchmark> <caller|all> [ALL|BASELINE|OFAT|CONFIG_ID]}"

TARGET_CALLER="${2:-all}"
CONFIG_FILTER="${3:-ALL}"

FORCE="${FORCE:-0}"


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
# Helper functions
# =============================================================================

log() {

    printf '[%s] %s\n' \
        "$(date '+%F %T')" \
        "$*"
}


die() {

    printf 'ERROR: %s\n' "$*" >&2
    exit 1
}


require_file() {

    [[ -f "$1" ]] || die "File not found: $1"
}


require_cmd() {

    command -v "$1" >/dev/null 2>&1 \
        || die "Command not found in PATH: $1"
}


# -----------------------------------------------------------------------------
# Configuration selection
# -----------------------------------------------------------------------------

matches_filter() {

    local CONFIG_ID="$1"
    local DESIGN="$2"
    local FILTER="$3"

    case "${FILTER}" in

        ALL)
            return 0
            ;;

        BASELINE)
            [[ "${CONFIG_ID}" == "BASELINE" ]]
            ;;

        OFAT)
            [[ "${DESIGN}" == "OFAT" ]]
            ;;

        *)
            [[ "${CONFIG_ID}" == "${FILTER}" ]]
            ;;

    esac
}


# -----------------------------------------------------------------------------
# Preserve previous run if FORCE=1 or incomplete output exists
# -----------------------------------------------------------------------------

archive_existing_run() {

    local RUN_DIR="$1"

    if [[ -e "${RUN_DIR}" ]]; then

        local STAMP
        local ARCHIVED

        STAMP="$(date '+%Y%m%d_%H%M%S')"
        ARCHIVED="${RUN_DIR}.previous_${STAMP}"

        mv "${RUN_DIR}" "${ARCHIVED}"

        log "Previous run preserved as: ${ARCHIVED}"
    fi
}


# -----------------------------------------------------------------------------
# Skip completed run unless FORCE=1
# -----------------------------------------------------------------------------

should_skip_completed() {

    local RUN_DIR="$1"

    if [[ -f "${RUN_DIR}/.done" && "${FORCE}" != "1" ]]; then

        log "Skipping completed run: ${RUN_DIR}"

        return 0
    fi

    return 1
}


# -----------------------------------------------------------------------------
# Store reproducibility metadata
# -----------------------------------------------------------------------------

write_metadata() {

    local OUTDIR="$1"
    local HEADER="$2"
    local VALUES="$3"
    local COMMAND_TEXT="$4"
    local TOOL_VERSION="$5"

    {
        printf '%s\n' "${HEADER}"
        printf '%s\n' "${VALUES}"
    } > "${OUTDIR}/parameters.tsv"

    printf '%s\n' \
        "${COMMAND_TEXT}" \
        > "${OUTDIR}/command.txt"

    printf '%s\n' \
        "${TOOL_VERSION}" \
        > "${OUTDIR}/software_version.txt"

    date --iso-8601=seconds \
        > "${OUTDIR}/completed_at.txt"

    touch "${OUTDIR}/.done"
}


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
            die "Unsupported caller: $1"
            ;;

    esac
}


# -----------------------------------------------------------------------------
# EvalSVcallers caller labels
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
            die "Unsupported caller: $1"
            ;;

    esac
}


# -----------------------------------------------------------------------------
# Resolve caller selection
# -----------------------------------------------------------------------------

selected_callers() {

    if [[ "${TARGET_CALLER}" == "all" ]]; then

        printf '%s\n' "${CALLERS[@]}"
        return

    fi

    case "${TARGET_CALLER}" in

        manta|delly|lumpy|gridss|wham)

            printf '%s\n' "${TARGET_CALLER}"
            ;;

        *)

            die "Unsupported caller '${TARGET_CALLER}'. Use manta, delly, lumpy, gridss, wham, or all."
            ;;

    esac
}


# =============================================================================
# Common input checks
# =============================================================================

require_file "${TRUTH_FINAL}"
require_file "${REF_FA}"

mapfile -t ACTIVE_CALLERS < <(selected_callers)


for CALLER in "${ACTIVE_CALLERS[@]}"; do

    require_file "$(caller_vcf "${CALLER}")"

done


# =============================================================================
# Truvari sensitivity
# =============================================================================

run_truvari_sensitivity() {

    require_cmd truvari

    local CONFIG_FILE="${CONFIG_DIR}/truvari_configs.tsv"
    local OUTPUT_ROOT="${OUT_DIR}/outputs/${SAMPLE}/truvari"
    local TOOL_VERSION

    require_file "${CONFIG_FILE}"

    TOOL_VERSION="$(truvari --version 2>&1 || true)"

    mkdir -p "${OUTPUT_ROOT}"


    while IFS=$'\t' read -r \
        config_id \
        refdist \
        pctsize \
        pctseq \
        pctovl \
        design \
        description
    do

        [[ -z "${config_id:-}" ]] && continue
        [[ "${config_id}" == "config_id" ]] && continue
        [[ "${config_id}" == \#* ]] && continue

        matches_filter \
            "${config_id}" \
            "${design}" \
            "${CONFIG_FILTER}" \
            || continue


        for CALLER in "${ACTIVE_CALLERS[@]}"; do

            local CALLER_VCF
            local RUN_DIR
            local STAGE_DIR
            local CMD_TEXT

            local BED_ARGS=()
            local CMD=()


            CALLER_VCF="$(caller_vcf "${CALLER}")"

            RUN_DIR="${OUTPUT_ROOT}/${CALLER}/${config_id}"


            if should_skip_completed "${RUN_DIR}"; then
                continue
            fi


            archive_existing_run "${RUN_DIR}"

            mkdir -p "$(dirname "${RUN_DIR}")"


            STAGE_DIR="${RUN_DIR}.running.$$"

            rm -rf "${STAGE_DIR}"


            # -------------------------------------------------------------
            # HG002 benchmark BED
            #
            # This mirrors the baseline Truvari evaluation.
            # -------------------------------------------------------------

            if [[ -n "${TRUTH_BED}" ]]; then

                BED_ARGS=(
                    --includebed "${TRUTH_BED}"
                )

            fi


            CMD=(
                truvari bench
                --base "${TRUTH_FINAL}"
                --comp "${CALLER_VCF}"
                --output "${STAGE_DIR}"
                --reference "${REF_FA}"
                --refdist "${refdist}"
                --pctsize "${pctsize}"
                --pctseq "${pctseq}"
                --pctovl "${pctovl}"
                "${BED_ARGS[@]}"
            )


            printf -v CMD_TEXT '%q ' "${CMD[@]}"


            log "Truvari | ${SAMPLE} | ${CALLER} | ${config_id}"

            log \
                "refdist=${refdist} pctsize=${pctsize} pctseq=${pctseq} pctovl=${pctovl}"


            if "${CMD[@]}" \
                > "${STAGE_DIR}.log" \
                2>&1
            then

                [[ -d "${STAGE_DIR}" ]] \
                    || die "Truvari returned success but output directory was not created: ${STAGE_DIR}"


                mv \
                    "${STAGE_DIR}.log" \
                    "${STAGE_DIR}/run.log"


                write_metadata \
                    "${STAGE_DIR}" \
                    $'config_id\trefdist\tpctsize\tpctseq\tpctovl\tdesign\tdescription' \
                    "${config_id}"$'\t'"${refdist}"$'\t'"${pctsize}"$'\t'"${pctseq}"$'\t'"${pctovl}"$'\t'"${design}"$'\t'"${description}" \
                    "${CMD_TEXT}" \
                    "${TOOL_VERSION}"


                mv \
                    "${STAGE_DIR}" \
                    "${RUN_DIR}"


                log "Finished: ${RUN_DIR}"


            else

                mkdir -p "${STAGE_DIR}"

                mv \
                    "${STAGE_DIR}.log" \
                    "${STAGE_DIR}/run.log" \
                    2>/dev/null \
                    || true


                die \
                    "Truvari failed: ${SAMPLE} / ${CALLER} / ${config_id}. See ${STAGE_DIR}/run.log"

            fi

        done

    done < "${CONFIG_FILE}"
}


# =============================================================================
# SVbenchmark sensitivity
# =============================================================================

run_svbenchmark_sensitivity() {

    require_cmd svanalyzer

    local CONFIG_FILE="${CONFIG_DIR}/svbenchmark_configs.tsv"
    local OUTPUT_ROOT="${OUT_DIR}/outputs/${SAMPLE}/svbenchmark"

    local TOOL_VERSION

    require_file "${CONFIG_FILE}"

    TOOL_VERSION="$(svanalyzer --version 2>&1 || true)"

    mkdir -p "${OUTPUT_ROOT}"


    while IFS=$'\t' read -r \
        config_id \
        maxdist \
        normshift \
        normsizediff \
        normdist \
        design \
        description
    do

        [[ -z "${config_id:-}" ]] && continue
        [[ "${config_id}" == "config_id" ]] && continue
        [[ "${config_id}" == \#* ]] && continue


        matches_filter \
            "${config_id}" \
            "${design}" \
            "${CONFIG_FILTER}" \
            || continue


        for CALLER in "${ACTIVE_CALLERS[@]}"; do

            local CALLER_VCF
            local RUN_DIR
            local STAGE_DIR
            local CMD_TEXT

            local CMD=()


            CALLER_VCF="$(caller_vcf "${CALLER}")"

            RUN_DIR="${OUTPUT_ROOT}/${CALLER}/${config_id}"


            if should_skip_completed "${RUN_DIR}"; then
                continue
            fi


            archive_existing_run "${RUN_DIR}"

            mkdir -p "$(dirname "${RUN_DIR}")"


            STAGE_DIR="${RUN_DIR}.running.$$"

            rm -rf "${STAGE_DIR}"

            mkdir -p "${STAGE_DIR}"


            CMD=(
                svanalyzer benchmark
                --ref "${REF_FA}"
                --test "${CALLER_VCF}"
                --truth "${TRUTH_FINAL}"
                --maxdist "${maxdist}"
                --normshift "${normshift}"
                --normsizediff "${normsizediff}"
                --normdist "${normdist}"
                --minsize 0
                --prefix benchmark
            )


            printf -v CMD_TEXT '%q ' "${CMD[@]}"


            log \
                "SVbenchmark | ${SAMPLE} | ${CALLER} | ${config_id}"


            log \
                "maxdist=${maxdist} normshift=${normshift} normsizediff=${normsizediff} normdist=${normdist} minsize=0"


            if (
                cd "${STAGE_DIR}" \
                && "${CMD[@]}" > run.log 2>&1
            )
            then

                write_metadata \
                    "${STAGE_DIR}" \
                    $'config_id\tmaxdist\tnormshift\tnormsizediff\tnormdist\tminsize\tdesign\tdescription' \
                    "${config_id}"$'\t'"${maxdist}"$'\t'"${normshift}"$'\t'"${normsizediff}"$'\t'"${normdist}"$'\t0\t'"${design}"$'\t'"${description}" \
                    "${CMD_TEXT}" \
                    "${TOOL_VERSION}"


                mv \
                    "${STAGE_DIR}" \
                    "${RUN_DIR}"


                log "Finished: ${RUN_DIR}"


            else

                die \
                    "SVbenchmark failed: ${SAMPLE} / ${CALLER} / ${config_id}. See ${STAGE_DIR}/run.log"

            fi

        done

    done < "${CONFIG_FILE}"
}


# =============================================================================
# EvalSVcallers sensitivity
# =============================================================================

run_evalsvcallers_sensitivity() {

    require_cmd perl
    require_cmd "${BCFTOOLS_BIN}"
    require_cmd sha256sum


    local CONFIG_FILE="${CONFIG_DIR}/evalsvcallers_configs.tsv"

    local OUTPUT_ROOT="${OUT_DIR}/outputs/${SAMPLE}/evalsvcallers"

    local PREP_ROOT="${OUTPUT_ROOT}/_prepared_inputs"


    local CONVERT="${EVALSVCALLERS_DIR}/scripts/convert_SV_callers_vcf.pl"

    local EVALUATE="${EVALSVCALLERS_DIR}/scripts/evaluate_SV_callers.pl"


    local EXPECTED_CONVERT_SHA256
    local EXPECTED_EVALUATE_SHA256

    EXPECTED_CONVERT_SHA256="27ae83446c09414ab529ea3871f1612de0c97679174e55f1e77ae65d7435fe4b"

    EXPECTED_EVALUATE_SHA256="e63661f68ec91283c7d2e8c9dc15c4e26c1a9ef0fcfbbfaf49844ed5f2c12fb6"


    local ACTUAL_CONVERT_SHA256
    local ACTUAL_EVALUATE_SHA256
    local TOOL_VERSION
    local EVALSV_TRUTH


    require_file "${CONFIG_FILE}"
    require_file "${CONVERT}"
    require_file "${EVALUATE}"


    # -------------------------------------------------------------------------
    # Verify exact EvalSVcallers scripts
    # -------------------------------------------------------------------------

    ACTUAL_CONVERT_SHA256="$(
        sha256sum "${CONVERT}" \
            | awk '{print $1}'
    )"


    ACTUAL_EVALUATE_SHA256="$(
        sha256sum "${EVALUATE}" \
            | awk '{print $1}'
    )"


    [[ "${ACTUAL_CONVERT_SHA256}" == "${EXPECTED_CONVERT_SHA256}" ]] \
        || die "SHA-256 mismatch for convert_SV_callers_vcf.pl"


    [[ "${ACTUAL_EVALUATE_SHA256}" == "${EXPECTED_EVALUATE_SHA256}" ]] \
        || die "SHA-256 mismatch for evaluate_SV_callers.pl"


    TOOL_VERSION="$(
        perl --version 2>&1 \
            | head -n 2 \
            | tr '\n' ' '
    ); convert_SHA256=${ACTUAL_CONVERT_SHA256}; evaluate_SHA256=${ACTUAL_EVALUATE_SHA256}"


    mkdir -p "${PREP_ROOT}"


    # -------------------------------------------------------------------------
    # Prepare external truth VCF
    #
    # This only changes the physical VCF representation from bgzip-compressed
    # VCF to plain VCF. No additional biological filtering is performed.
    # -------------------------------------------------------------------------

    EVALSV_TRUTH="${PREP_ROOT}/${SAMPLE}.truth.vcf"


    log "Preparing EvalSVcallers external truth VCF..."


    "${BCFTOOLS_BIN}" view \
        -Ov \
        -o "${EVALSV_TRUTH}" \
        "${TRUTH_FINAL}"


    # -------------------------------------------------------------------------
    # Prepare each caller once, then evaluate all parameter configurations.
    # -------------------------------------------------------------------------

    for CALLER in "${ACTIVE_CALLERS[@]}"; do

        local CALLER_VCF
        local LABEL

        local CALLER_PREP_DIR
        local PLAIN_VCF
        local CONVERTED_VCF


        CALLER_VCF="$(caller_vcf "${CALLER}")"

        LABEL="$(caller_label "${CALLER}")"


        CALLER_PREP_DIR="${PREP_ROOT}/${CALLER}"

        PLAIN_VCF="${CALLER_PREP_DIR}/${CALLER}.input.vcf"

        CONVERTED_VCF="${CALLER_PREP_DIR}/${CALLER}_converted.vcf"


        mkdir -p "${CALLER_PREP_DIR}"


        log "Preparing EvalSVcallers caller input: ${CALLER}"


        "${BCFTOOLS_BIN}" view \
            -Ov \
            -o "${PLAIN_VCF}" \
            "${CALLER_VCF}"


        perl "${CONVERT}" \
            -t "${LABEL}" \
            "${PLAIN_VCF}" \
            > "${CONVERTED_VCF}"


        [[ -s "${CONVERTED_VCF}" ]] \
            || die "EvalSVcallers conversion produced an empty VCF: ${CONVERTED_VCF}"


        while IFS=$'\t' read -r \
            config_id \
            min_ovl \
            min_ins \
            design \
            description
        do

            [[ -z "${config_id:-}" ]] && continue
            [[ "${config_id}" == "config_id" ]] && continue
            [[ "${config_id}" == \#* ]] && continue


            matches_filter \
                "${config_id}" \
                "${design}" \
                "${CONFIG_FILTER}" \
                || continue


            local RUN_DIR
            local STAGE_DIR
            local CMD_TEXT

            local CMD=()


            RUN_DIR="${OUTPUT_ROOT}/${CALLER}/${config_id}"


            if should_skip_completed "${RUN_DIR}"; then
                continue
            fi


            archive_existing_run "${RUN_DIR}"

            mkdir -p "$(dirname "${RUN_DIR}")"


            STAGE_DIR="${RUN_DIR}.running.$$"

            rm -rf "${STAGE_DIR}"

            mkdir -p "${STAGE_DIR}"


            # -----------------------------------------------------------------
            # EvalSVcallers sensitivity design
            #
            # xlen and ref_xlen are intentionally held fixed at 2,000,000 bp.
            #
            # These options change the evaluated SV-size domain rather than
            # functioning as the primary matching thresholds. The systematic
            # sensitivity analysis therefore varies min_ovl and min_ins only.
            # -----------------------------------------------------------------

            CMD=(
                perl "${EVALUATE}"
                -r2 "${EVALSV_TRUTH}" "${CONVERTED_VCF}"
                -mo "${min_ovl}"
                -xl 2000000
                -rxl 2000000
                -mins "${min_ins}"
                -of 3
            )


            printf -v CMD_TEXT '%q ' "${CMD[@]}"


            log \
                "EvalSVcallers | ${SAMPLE} | ${CALLER} | ${config_id}"


            log \
                "min_ovl=${min_ovl} min_ins=${min_ins} xlen=2000000 ref_xlen=2000000"


            if (
                cd "${STAGE_DIR}" \
                && "${CMD[@]}" \
                    > caller_overlap.vcf \
                    2> run.log
            )
            then

                [[ -s "${STAGE_DIR}/caller_overlap.vcf" ]] \
                    || die "EvalSVcallers created an empty output: ${STAGE_DIR}/caller_overlap.vcf"


                write_metadata \
                    "${STAGE_DIR}" \
                    $'config_id\tmin_ovl\tmin_ins\txlen\tref_xlen\tdesign\tdescription' \
                    "${config_id}"$'\t'"${min_ovl}"$'\t'"${min_ins}"$'\t2000000\t2000000\t'"${design}"$'\t'"${description}" \
                    "${CMD_TEXT}" \
                    "${TOOL_VERSION}"


                mv \
                    "${STAGE_DIR}" \
                    "${RUN_DIR}"


                log "Finished: ${RUN_DIR}"


            else

                die \
                    "EvalSVcallers failed: ${SAMPLE} / ${CALLER} / ${config_id}. See ${STAGE_DIR}/run.log"

            fi

        done < "${CONFIG_FILE}"

    done
}


# =============================================================================
# Dispatcher
# =============================================================================

case "${FRAMEWORK}" in

    truvari)

        run_truvari_sensitivity
        ;;


    evalsvcallers|evalsv)

        run_evalsvcallers_sensitivity
        ;;


    svbenchmark)

        run_svbenchmark_sensitivity
        ;;


    *)

        die \
            "Unknown framework '${FRAMEWORK}'. Use truvari, evalsvcallers, or svbenchmark."
        ;;

esac


log \
    "Sensitivity analysis complete: framework=${FRAMEWORK}, sample=${SAMPLE}, caller=${TARGET_CALLER}, filter=${CONFIG_FILTER}"
