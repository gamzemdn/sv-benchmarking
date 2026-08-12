#!/usr/bin/env bash
# Collect caller-specific record counts before/after OctopuSV standardization
# and after each common preprocessing stage.
#
# Run after 02_preprocess_callers.sh has completed for all five callers.
# Run once per sample (SAMPLE is taken from 00_config.sh).
#
# Output:
#   ${OUT_DIR}/preprocessing_qc/<SAMPLE>_caller_preprocessing_counts.tsv
set -Eeuo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/../00_config.sh"

CALLERS=(manta delly lumpy gridss wham)
QC_DIR="${OUT_DIR}/preprocessing_qc"
OUT="${QC_DIR}/${SAMPLE}_caller_preprocessing_counts.tsv"
mkdir -p "${QC_DIR}"

count_records () {
    local f="$1"
    if [[ ! -s "$f" ]]; then
        printf 'NA'
        return
    fi
    "${BCFTOOLS_BIN}" view -H "$f" 2>/dev/null | wc -l | tr -d ' '
}

count_type () {
    local f="$1"
    local typ="$2"
    if [[ ! -s "$f" ]]; then
        printf 'NA'
        return
    fi
    "${BCFTOOLS_BIN}" view -H -i "INFO/SVTYPE=\"${typ}\"" "$f" 2>/dev/null | wc -l | tr -d ' '
}

printf 'Sample\tCaller\tRaw_records\tRaw_BND\tAfter_OctopuSV\tAfter_OctopuSV_BND\tAutosomes\tPASS\tDEL_INS\tMin50\tFinal_after_BED\tFinal_DEL\tFinal_INS\n' > "${OUT}"

for caller in "${CALLERS[@]}"; do
    case "$caller" in
        manta)  raw="${MANTA_RAW}";  dir="${MANTA_OUT}" ;;
        delly)  raw="${DELLY_RAW}";  dir="${DELLY_OUT}" ;;
        lumpy)  raw="${LUMPY_RAW}";  dir="${LUMPY_OUT}" ;;
        gridss) raw="${GRIDSS_RAW}"; dir="${GRIDSS_OUT}" ;;
        wham)   raw="${WHAM_RAW}";   dir="${WHAM_OUT}" ;;
    esac

    p="${dir}/${caller}"
    std="${p}.standardized.vcf.gz"
    auto="${p}.autosomes.vcf.gz"
    pass="${p}.pass.vcf.gz"
    di="${p}.del_ins.vcf.gz"
    min50="${p}.min${SVLEN_MIN}.vcf.gz"
    final="${p}.final.vcf.gz"

    printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' \
        "${SAMPLE}" "${caller}" \
        "$(count_records "$raw")" \
        "$(count_type "$raw" BND)" \
        "$(count_records "$std")" \
        "$(count_type "$std" BND)" \
        "$(count_records "$auto")" \
        "$(count_records "$pass")" \
        "$(count_records "$di")" \
        "$(count_records "$min50")" \
        "$(count_records "$final")" \
        "$(count_type "$final" DEL)" \
        "$(count_type "$final" INS)" \
        >> "${OUT}"
done

echo "Saved: ${OUT}"
