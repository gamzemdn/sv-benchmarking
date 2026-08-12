#!/usr/bin/env bash
# Static + optional data-aware release checks.
set -Eeuo pipefail

REPO="${1:-.}"
MODE="${2:-static}"   # static | data
REPO="$(readlink -f "${REPO}")"

fail=0
warn=0

ok()   { printf '[OK]   %s\n' "$*"; }
bad()  { printf '[FAIL] %s\n' "$*"; fail=$((fail+1)); }
note() { printf '[WARN] %s\n' "$*"; warn=$((warn+1)); }

echo "Repository preflight: ${REPO}"
echo

# Hard-coded personal paths in executable analysis code.
if grep -RIn --exclude-dir=.git --exclude='*.md' --exclude='*.txt' \
    '/home/gamze' "${REPO}/scripts" "${REPO}/configs" 2>/dev/null \
    | grep -v '/preflight_repository.sh:' | grep -q .; then
    bad "Hard-coded /home/gamze path remains in scripts/configs."
else
    ok "No hard-coded /home/gamze paths in scripts/configs."
fi

# Stale sensitivity vocabulary.
if grep -RIn --exclude-dir=.git --include='*.py' --include='*.sh' --include='*.tsv' \
    'pctsim' "${REPO}/scripts" "${REPO}/configs" 2>/dev/null \
    | grep -v '/preflight_repository.sh:' | grep -q .; then
    bad "Stale pctsim found. Final Truvari analysis must use pctseq."
else
    ok "No stale pctsim in executable analysis/config files."
fi

# Correct config row counts (excluding header).
check_rows () {
    local f="$1"; local expected="$2"; local label="$3"
    if [[ ! -f "$f" ]]; then bad "Missing ${f}"; return; fi
    local n
    n=$(awk 'NR>1 && NF>0 {n++} END{print n+0}' "$f")
    if [[ "$n" == "$expected" ]]; then ok "${label}: ${n} configurations"; else bad "${label}: expected ${expected}, found ${n}"; fi
}
check_rows "${REPO}/configs/truvari_configs.tsv" 17 "Truvari"
check_rows "${REPO}/configs/svbenchmark_configs.tsv" 17 "SVbenchmark"
check_rows "${REPO}/configs/evalsvcallers_configs.tsv" 9 "EvalSVcallers"

# Exact baseline checks.
awk -F'\t' '$1=="BASELINE"{if($2==500 && $3==0.7 && $4==0.7 && ($5==0 || $5==0.0)) ok=1} END{exit !ok}' \
    "${REPO}/configs/truvari_configs.tsv" && ok "Truvari baseline correct." || bad "Truvari baseline mismatch."

awk -F'\t' '$1=="BASELINE"{if($2==100000 && $3==1.0 && $4==1.0 && $5==1.0) ok=1} END{exit !ok}' \
    "${REPO}/configs/svbenchmark_configs.tsv" && ok "SVbenchmark baseline correct." || bad "SVbenchmark baseline mismatch."

awk -F'\t' '$1=="BASELINE"{if($2==0.5 && $3==200) ok=1} END{exit !ok}' \
    "${REPO}/configs/evalsvcallers_configs.tsv" && ok "EvalSVcallers baseline correct." || bad "EvalSVcallers baseline mismatch."

# Final sensitivity output convention.
if grep -q '\${OUT_DIR}/outputs/\${SAMPLE}' "${REPO}/scripts/06_sensitivity.sh"; then
    ok "Sensitivity outputs use OUT_DIR/outputs/<sample>/..."
else
    bad "06_sensitivity.sh is not using final outputs/ layout."
fi

# Eval xlen/ref_xlen must stay fixed.
if grep -q -- '-xl 2000000' "${REPO}/scripts/06_sensitivity.sh" \
   && grep -q -- '-rxl 2000000' "${REPO}/scripts/06_sensitivity.sh"; then
    ok "EvalSVcallers xlen/ref_xlen fixed at 2,000,000 in sensitivity script."
else
    bad "EvalSVcallers fixed xlen/ref_xlen settings not found."
fi

# Optional data-aware checks after user has configured 00_config.sh.
if [[ "${MODE}" == "data" ]]; then
    echo
    echo "Data-aware checks"
    # shellcheck disable=SC1091
    source "${REPO}/scripts/00_config.sh"

    command -v bcftools >/dev/null 2>&1 || bad "bcftools is required for data-aware preflight."

    if [[ -f "${TRUTH_VCF}" ]]; then
        echo "Raw truth FILTER distribution (${SAMPLE}):"
        bcftools query -f '%FILTER\n' "${TRUTH_VCF}" | sort | uniq -c || true

        n_pass=$(bcftools view -H -f PASS "${TRUTH_VCF}" 2>/dev/null | wc -l | tr -d ' ')
        n_all=$(bcftools view -H "${TRUTH_VCF}" 2>/dev/null | wc -l | tr -d ' ')
        if [[ "${n_pass}" -eq 0 && "${n_all}" -gt 0 ]] && grep -q -- '-f PASS' "${REPO}/scripts/01_preprocess_truth.sh"; then
            bad "Truth VCF has no PASS records but 01_preprocess_truth.sh uses -f PASS. Resolve before release."
        else
            ok "Truth PASS filtering is compatible with observed raw FILTER field."
        fi
    else
        note "TRUTH_VCF not found; raw truth FILTER compatibility was not checked."
    fi

    if [[ -f "${TRUTH_FINAL}" ]]; then
        n=$(bcftools view -H "${TRUTH_FINAL}" | wc -l | tr -d ' ')
        ok "Final truth exists (${n} records)."
    else
        note "TRUTH_FINAL does not exist yet."
    fi
fi

echo
echo "Preflight completed: FAIL=${fail}, WARN=${warn}"
[[ "${fail}" -eq 0 ]]
