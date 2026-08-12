#!/usr/bin/env python3
"""
Create supplementary FP/FN characterization figures from the unified
baseline TP/FP/FN characterization tables.

Inputs
------
<root>/tp_fp_fn_characterization/
    reviewer_error_rates_by_SVTYPE.csv
    reviewer_error_rates_by_SVTYPE_and_size.csv

Outputs
-------
<root>/figures/error_characterization/
    Figure_S1_caller_side_FP_by_SVTYPE.png/.pdf
    Figure_S2_truth_FN_by_SVTYPE_and_size.png/.pdf

The default figure numbering follows the revised manuscript, where the
baseline FP/FN characterization figures are Supplementary Figures S1 and S2.
"""

from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


SAMPLES = ["HG002", "NA12878"]
FRAMEWORKS = ["Truvari", "SVbenchmark", "EvalSVcallers"]
CALLERS = ["Manta", "Delly", "Lumpy", "GRIDSS", "Wham"]
SVTYPES = ["DEL", "INS"]
SIZE_BINS = [
    "50–99 bp",
    "100–499 bp",
    "500–999 bp",
    "1–9.9 kb",
    "≥10 kb",
]
DPI = 600


def require_columns(df: pd.DataFrame, required: set[str], label: str) -> None:
    missing = required - set(df.columns)
    if missing:
        raise ValueError(
            f"{label} is missing required columns: {sorted(missing)}"
        )


def heat(ax, matrix, rows, cols, title):
    im = ax.imshow(
        matrix,
        aspect="auto",
        vmin=0,
        vmax=1,
    )

    ax.set_xticks(range(len(cols)))
    ax.set_xticklabels(cols)
    ax.set_yticks(range(len(rows)))
    ax.set_yticklabels(rows)
    ax.set_title(title, fontsize=11)

    for i in range(matrix.shape[0]):
        for j in range(matrix.shape[1]):
            if np.isfinite(matrix[i, j]):
                ax.text(
                    j,
                    i,
                    f"{matrix[i, j]:.2f}",
                    ha="center",
                    va="center",
                    fontsize=7,
                )

    return im


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Plot baseline caller-side FP and truth-side FN profiles."
    )

    parser.add_argument(
        "--root",
        type=Path,
        required=True,
        help="Analysis root containing tp_fp_fn_characterization/.",
    )

    parser.add_argument(
        "--input-dir",
        type=Path,
        default=None,
        help=(
            "Optional characterization-table directory. "
            "Default: <root>/tp_fp_fn_characterization"
        ),
    )

    parser.add_argument(
        "--output-dir",
        type=Path,
        default=None,
        help=(
            "Optional figure output directory. "
            "Default: <root>/figures/error_characterization"
        ),
    )

    args = parser.parse_args()

    root = args.root.expanduser().resolve()

    if args.input_dir is None:
        indir = root / "tp_fp_fn_characterization"
    else:
        indir = args.input_dir.expanduser().resolve()

    if args.output_dir is None:
        outdir = root / "figures" / "error_characterization"
    else:
        outdir = args.output_dir.expanduser().resolve()

    outdir.mkdir(parents=True, exist_ok=True)

    type_file = indir / "reviewer_error_rates_by_SVTYPE.csv"
    size_file = indir / "reviewer_error_rates_by_SVTYPE_and_size.csv"

    if not type_file.is_file():
        raise FileNotFoundError(type_file)

    if not size_file.is_file():
        raise FileNotFoundError(size_file)

    by_type = pd.read_csv(type_file)
    by_size = pd.read_csv(size_file)

    require_columns(
        by_type,
        {
            "Sample",
            "Caller",
            "Framework",
            "SVTYPE",
            "FP_rate",
        },
        type_file.name,
    )

    require_columns(
        by_size,
        {
            "Sample",
            "Caller",
            "Framework",
            "SVTYPE",
            "Size_bin",
            "FN_rate",
        },
        size_file.name,
    )

    # =====================================================================
    # Figure S1 — caller-side FP rate by SVTYPE
    # =====================================================================

    fig, axes = plt.subplots(
        2,
        3,
        figsize=(13.5, 8),
        constrained_layout=True,
    )

    im = None

    for ri, sample in enumerate(SAMPLES):
        for ci, framework in enumerate(FRAMEWORKS):
            sub = by_type[
                (by_type["Sample"] == sample)
                & (by_type["Framework"] == framework)
            ]

            matrix = np.full(
                (len(CALLERS), len(SVTYPES)),
                np.nan,
            )

            for i, caller in enumerate(CALLERS):
                for j, svtype in enumerate(SVTYPES):
                    x = sub[
                        (sub["Caller"] == caller)
                        & (sub["SVTYPE"] == svtype)
                    ]

                    if len(x) == 1:
                        matrix[i, j] = float(x.iloc[0]["FP_rate"])
                    elif len(x) > 1:
                        raise ValueError(
                            "Duplicate FP-rate rows for "
                            f"{sample}/{framework}/{caller}/{svtype}"
                        )

            im = heat(
                axes[ri, ci],
                matrix,
                CALLERS,
                SVTYPES,
                f"{sample} — {framework}",
            )

            if ci > 0:
                axes[ri, ci].set_yticklabels([])

    fig.colorbar(
        im,
        ax=axes,
        shrink=0.9,
        pad=0.02,
        label="Caller-side FP rate",
    )

    fig.suptitle(
        "Baseline FP burden by SV type",
        fontsize=14,
    )

    s1_stem = outdir / "Figure_S1_caller_side_FP_by_SVTYPE"

    fig.savefig(
        s1_stem.with_suffix(".png"),
        dpi=DPI,
        bbox_inches="tight",
    )
    fig.savefig(
        s1_stem.with_suffix(".pdf"),
        bbox_inches="tight",
    )
    plt.close(fig)

    # =====================================================================
    # Figure S2 — truth-side FN rate by SVTYPE + size
    # =====================================================================

    row_labels = [
        f"{caller} {svtype}"
        for caller in CALLERS
        for svtype in SVTYPES
    ]

    fig, axes = plt.subplots(
        2,
        3,
        figsize=(16, 11),
        constrained_layout=True,
    )

    im = None

    for ri, sample in enumerate(SAMPLES):
        for ci, framework in enumerate(FRAMEWORKS):
            sub = by_size[
                (by_size["Sample"] == sample)
                & (by_size["Framework"] == framework)
            ]

            matrix = np.full(
                (len(row_labels), len(SIZE_BINS)),
                np.nan,
            )

            k = 0

            for caller in CALLERS:
                for svtype in SVTYPES:
                    for j, size_bin in enumerate(SIZE_BINS):
                        x = sub[
                            (sub["Caller"] == caller)
                            & (sub["SVTYPE"] == svtype)
                            & (sub["Size_bin"] == size_bin)
                        ]

                        if len(x) == 1:
                            matrix[k, j] = float(x.iloc[0]["FN_rate"])
                        elif len(x) > 1:
                            raise ValueError(
                                "Duplicate FN-rate rows for "
                                f"{sample}/{framework}/{caller}/"
                                f"{svtype}/{size_bin}"
                            )

                    k += 1

            im = heat(
                axes[ri, ci],
                matrix,
                row_labels,
                SIZE_BINS,
                f"{sample} — {framework}",
            )

            axes[ri, ci].tick_params(
                axis="x",
                labelrotation=45,
            )

            if ci > 0:
                axes[ri, ci].set_yticklabels([])

    fig.colorbar(
        im,
        ax=axes,
        shrink=0.9,
        pad=0.02,
        label="Truth-side FN rate",
    )

    fig.suptitle(
        "Baseline FN burden across SV type and size",
        fontsize=14,
    )

    s2_stem = outdir / "Figure_S2_truth_FN_by_SVTYPE_and_size"

    fig.savefig(
        s2_stem.with_suffix(".png"),
        dpi=DPI,
        bbox_inches="tight",
    )
    fig.savefig(
        s2_stem.with_suffix(".pdf"),
        bbox_inches="tight",
    )
    plt.close(fig)

    print("========================================")
    print("FP/FN CHARACTERIZATION FIGURES COMPLETE")
    print("========================================")
    print(f"Input directory : {indir}")
    print(f"Output directory: {outdir}")
    print(s1_stem.with_suffix(".png"))
    print(s1_stem.with_suffix(".pdf"))
    print(s2_stem.with_suffix(".png"))
    print(s2_stem.with_suffix(".pdf"))


if __name__ == "__main__":
    main()
