#!/usr/bin/env bash
# Stage/symlink the already-preprocessed study inputs into the canonical
# analysis layout expected by the sensitivity-bootstrap and cross-framework
# post-processing scripts.
#
# Run once for HG002 and once for NA12878 after setting SAMPLE in 00_config.sh.
#
# Output:
#   ${OUT_DIR}/inputs/<SAMPLE>/callers/{manta,delly,lumpy,gridss,wham}.vcf.gz
#   ${OUT_DIR}/inputs/<SAMPLE>/truth/truth.vcf.gz
#
# No biological filtering is performed here.
set -Eeuo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/../00_config.sh"

ROOT="${OUT_DIR}"
DEST="${ROOT}/inputs/${SAMPLE}"
mkdir -p "${DEST}/callers" "${DEST}/truth"

link_vcf () {
    local src="$1"
    local dst="$2"
    [[ -s "${src}" ]] || { echo "ERROR: missing input: ${src}" >&2; exit 1; }
    ln -sfn "$(readlink -f "${src}")" "${dst}"
    if [[ -f "${src}.tbi" ]]; then
        ln -sfn "$(readlink -f "${src}.tbi")" "${dst}.tbi"
    elif [[ -f "${src}.csi" ]]; then
        ln -sfn "$(readlink -f "${src}.csi")" "${dst}.csi"
    fi
}

link_vcf "${MANTA_OUT}/manta.final.vcf.gz"   "${DEST}/callers/manta.vcf.gz"
link_vcf "${DELLY_OUT}/delly.final.vcf.gz"   "${DEST}/callers/delly.vcf.gz"
link_vcf "${LUMPY_OUT}/lumpy.final.vcf.gz"   "${DEST}/callers/lumpy.vcf.gz"
link_vcf "${GRIDSS_OUT}/gridss.final.vcf.gz" "${DEST}/callers/gridss.vcf.gz"
link_vcf "${WHAM_OUT}/wham.final.vcf.gz"     "${DEST}/callers/wham.vcf.gz"
link_vcf "${TRUTH_FINAL}"                     "${DEST}/truth/truth.vcf.gz"

echo "Prepared canonical analysis inputs:"
find "${DEST}" -maxdepth 2 -type l -printf '%p -> %l\n' | sort
