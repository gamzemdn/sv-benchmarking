#!/usr/bin/env bash
# =============================================================================
# run_pipeline.sh — Master SV Benchmarking Pipeline Runner
#
# Runs the complete workflow from structural variant calling to benchmarking.
# Before starting, configure all sample-specific paths and tool locations in:
#
#   00_config.sh
#
# Pipeline:
#
#   BAM + reference
#        │
#        ▼
#   run_callers.sh
#        │
#        ▼
#   Raw caller VCFs
#        │
#        ▼
#   Truth + caller preprocessing
#        │
#        ▼
#   Truvari / EvalSVcallers / SVbenchmark
#
# IMPORTANT
# ----------
# Each benchmarking framework uses its own conda environment:
#
#   conda activate truvari
#       → Truvari
#
#   conda activate evalsvcallers
#       → EvalSVcallers
#
#   conda activate svbenchmark
#       → SVbenchmark / svanalyzer
#
# Structural variant calling requires the caller executables specified in
# 00_config.sh.
#
# Preprocessing requires:
#   bcftools
#   tabix
#   bgzip
#   OctopuSV
#
# Usage
# -----
# Full pipeline:
#   bash run_pipeline.sh
#
# Individual stages:
#   bash run_pipeline.sh calling       # run all SV callers
#   bash run_pipeline.sh truth         # truth-set preprocessing
#   bash run_pipeline.sh callers       # caller-VCF preprocessing
#   bash run_pipeline.sh eval          # run all three evaluators
#
# Individual benchmarking frameworks:
#   bash run_pipeline.sh truvari
#   bash run_pipeline.sh evalsv
#   bash run_pipeline.sh svbenchmark
#
# NOTE:
# Running "all" assumes that all required caller and benchmarking executables
# are available in the current PATH. If the benchmarking frameworks are kept
# in separate conda environments, run the evaluation stages individually
# after activating the corresponding environment.
# =============================================================================

set -euo pipefail


# -----------------------------------------------------------------------------
# General configuration
# -----------------------------------------------------------------------------

SCRIPTS_DIR="$(cd "$(dirname "$0")" && pwd)"

CALLERS=(
    manta
    delly
    lumpy
    gridss
    wham
)


# =============================================================================
# Stage 1 — Structural Variant Calling
# =============================================================================

run_calling() {

    echo "========================================"
    echo " [1/4] Structural variant calling"
    echo "========================================"

    bash "${SCRIPTS_DIR}/run_callers.sh" all
}


# =============================================================================
# Stage 2 — Truth-Set Preprocessing
# =============================================================================

run_truth() {

    echo "========================================"
    echo " [2/4] Truth-set preprocessing"
    echo "========================================"

    bash "${SCRIPTS_DIR}/01_preprocess_truth.sh"
}


# =============================================================================
# Stage 3 — Caller VCF Preprocessing
# =============================================================================

run_caller_preprocessing() {

    echo "========================================"
    echo " [3/4] Caller VCF preprocessing"
    echo "========================================"

    for C in "${CALLERS[@]}"; do

        echo ""
        echo "--- ${C} ---"

        bash "${SCRIPTS_DIR}/02_preprocess_callers.sh" "${C}"

    done
}


# =============================================================================
# Stage 4a — Truvari
# =============================================================================

run_truvari() {

    echo "========================================"
    echo " [4a] Evaluation: Truvari"
    echo "========================================"

    if ! command -v truvari &> /dev/null; then

        echo "ERROR: truvari was not found in PATH."
        echo ""
        echo "Activate the Truvari environment and run:"
        echo ""
        echo "  conda activate truvari"
        echo "  bash run_pipeline.sh truvari"
        echo ""

        return 1
    fi

    bash "${SCRIPTS_DIR}/03_evaluate_truvari.sh" all
}


# =============================================================================
# Stage 4b — EvalSVcallers
# =============================================================================

run_evalsv() {

    echo "========================================"
    echo " [4b] Evaluation: EvalSVcallers"
    echo "========================================"

    bash "${SCRIPTS_DIR}/04_evaluate_evalsvcallers.sh" all
}


# =============================================================================
# Stage 4c — SVbenchmark
# =============================================================================

run_svbenchmark() {

    echo "========================================"
    echo " [4c] Evaluation: SVbenchmark"
    echo "========================================"

    if ! command -v svanalyzer &> /dev/null; then

        echo "ERROR: svanalyzer was not found in PATH."
        echo ""
        echo "Activate the SVbenchmark environment and run:"
        echo ""
        echo "  conda activate svbenchmark"
        echo "  bash run_pipeline.sh svbenchmark"
        echo ""

        return 1
    fi

    bash "${SCRIPTS_DIR}/05_evaluate_svbenchmark.sh" all
}


# =============================================================================
# Command Dispatcher
# =============================================================================

case "${1:-all}" in

    calling)
        run_calling
        ;;

    truth)
        run_truth
        ;;

    callers)
        run_caller_preprocessing
        ;;

    truvari)
        run_truvari
        ;;

    evalsv)
        run_evalsv
        ;;

    svbenchmark)
        run_svbenchmark
        ;;

    eval)
        run_truvari
        run_evalsv
        run_svbenchmark
        ;;

    all)

        echo ""
        echo "========================================"
        echo " SV Benchmarking Pipeline"
        echo " Sample-to-evaluation workflow"
        echo "========================================"
        echo ""

        run_calling

        echo ""

        run_truth

        echo ""

        run_caller_preprocessing

        echo ""

        run_truvari

        echo ""

        run_evalsv

        echo ""

        run_svbenchmark

        echo ""
        echo "========================================"
        echo " Pipeline complete."
        echo "========================================"
        echo ""
        ;;

    *)

        echo "Unknown option: ${1}"
        echo ""
        echo "Usage:"
        echo ""
        echo "  bash run_pipeline.sh [OPTION]"
        echo ""
        echo "Options:"
        echo "  all          Run the complete workflow"
        echo "  calling      Run all structural variant callers"
        echo "  truth        Preprocess the truth set"
        echo "  callers      Preprocess all caller VCFs"
        echo "  eval         Run all benchmarking frameworks"
        echo "  truvari      Run Truvari only"
        echo "  evalsv       Run EvalSVcallers only"
        echo "  svbenchmark  Run SVbenchmark only"
        echo ""

        exit 1
        ;;
esac