#!/usr/bin/env python3
"""
Create Figures S9 and S10 for the cross-framework variant characterization.

Input
-----
<root>/cross_framework_characterization/agreement_group_summary.csv

Default output
--------------
<root>/figures/cross_framework/
    Figure_S9_DEL_variant_characteristics.png
    Figure_S9_DEL_variant_characteristics.pdf
    Figure_S10_INS_variant_characteristics.png
    Figure_S10_INS_variant_characteristics.pdf

Figure design
-------------
Figure S9 (DEL)
    A. Median breakpoint displacement
    B. Median size ratio
    C. Median reciprocal overlap

Figure S10 (INS)
    A. Median breakpoint displacement
    B. Median absolute size difference
    C. Median size ratio

Rows are Sample–Caller combinations.
Columns are:
    All three frameworks
    Two frameworks
    One framework

Cells with n < 10 are retained and labeled with their sample size, but are not
quantitatively color-coded. This preserves the manuscript analysis convention:
small strata remain visible but are not interpreted as distribution-level
patterns.
"""

from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap


# =============================================================================
# Settings
# =============================================================================

MIN_N = 10

GROUP_ORDER = [
    "ALL_TP",
    "TWO_TP",
    "ONE_TP",
]

GROUP_LABELS = {
    "ALL_TP": "All three",
    "TWO_TP": "Two\nframeworks",
    "ONE_TP": "One\nframework",
}

SAMPLE_ORDER = [
    "HG002",
    "NA12878",
]

CALLER_ORDER = [
    "Manta",
    "Delly",
    "Lumpy",
    "GRIDSS",
    "Wham",
]

ROW_ORDER = [
    (sample, caller)
    for sample in SAMPLE_ORDER
    for caller in CALLER_ORDER
]

ROW_LABELS = [
    f"{sample} – {caller}"
    for sample, caller in ROW_ORDER
]


plt.rcParams.update(
    {
        "font.size": 11,
        "axes.titlesize": 13,
        "axes.labelsize": 11,
        "xtick.labelsize": 10,
        "ytick.labelsize": 10,
        "figure.dpi": 300,
        "savefig.dpi": 300,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "font.family": "sans-serif",
    }
)


# =============================================================================
# Colormaps
# =============================================================================

def truncate_colormap(
    cmap_name: str,
    minval: float = 0.02,
    maxval: float = 0.55,
    n: int = 256,
):
    """
    Return a light truncated version of a Matplotlib colormap.
    """

    base = plt.get_cmap(
        cmap_name
    )

    colors = base(
        np.linspace(
            minval,
            maxval,
            n,
        )
    )

    return LinearSegmentedColormap.from_list(
        f"{cmap_name}_light",
        colors,
    )


# Same panel role = same color family in DEL and INS.
CMAP_A = truncate_colormap(
    "YlOrRd",
    0.02,
    0.55,
)

CMAP_B = truncate_colormap(
    "PuBuGn",
    0.02,
    0.50,
)

CMAP_C = truncate_colormap(
    "Blues",
    0.02,
    0.55,
)


# =============================================================================
# Helpers
# =============================================================================

def validate_input(
    df: pd.DataFrame,
) -> pd.DataFrame:
    """
    Validate and normalize agreement_group_summary.csv.
    """

    required = {
        "Sample",
        "Caller",
        "SVTYPE",
        "Agreement_group",
        "N",
        "Median_breakpoint_displacement",
        "Median_absolute_size_difference",
        "Median_size_ratio",
        "Median_reciprocal_overlap_DEL",
    }

    missing = (
        required
        - set(df.columns)
    )

    if missing:
        raise ValueError(
            "agreement_group_summary.csv is missing columns: "
            f"{sorted(missing)}"
        )

    df = df.copy()

    numeric_cols = [
        "N",
        "Median_breakpoint_displacement",
        "Median_absolute_size_difference",
        "Median_size_ratio",
        "Median_reciprocal_overlap_DEL",
    ]

    for column in numeric_cols:
        df[column] = pd.to_numeric(
            df[column],
            errors="coerce",
        )

    df["SVTYPE"] = (
        df["SVTYPE"]
        .astype(str)
        .str.upper()
        .str.strip()
    )

    df["Agreement_group"] = (
        df["Agreement_group"]
        .astype(str)
        .str.upper()
        .str.strip()
    )

    df = df[
        df["Agreement_group"].isin(
            GROUP_ORDER
        )
    ].copy()

    if df.empty:
        raise RuntimeError(
            "No ALL_TP/TWO_TP/ONE_TP rows found in "
            "agreement_group_summary.csv."
        )

    return df


def build_matrix(
    dataframe: pd.DataFrame,
    svtype: str,
    metric: str,
):
    """
    Build value and sample-size matrices for one SVTYPE/metric.
    """

    sub = dataframe[
        dataframe["SVTYPE"] == svtype
    ].copy()

    mat = np.full(
        (
            len(ROW_ORDER),
            len(GROUP_ORDER),
        ),
        np.nan,
        dtype=float,
    )

    nmat = np.full(
        (
            len(ROW_ORDER),
            len(GROUP_ORDER),
        ),
        np.nan,
        dtype=float,
    )

    for i, (
        sample,
        caller,
    ) in enumerate(
        ROW_ORDER
    ):

        for j, group in enumerate(
            GROUP_ORDER
        ):

            hit = sub[
                (sub["Sample"] == sample)
                & (sub["Caller"] == caller)
                & (
                    sub["Agreement_group"]
                    == group
                )
            ]

            if len(hit) > 1:
                raise ValueError(
                    "Expected at most one summary row for "
                    f"{sample}/{caller}/{svtype}/{group}; "
                    f"found {len(hit)}."
                )

            if len(hit) == 1:

                mat[i, j] = (
                    hit.iloc[0][metric]
                )

                nmat[i, j] = (
                    hit.iloc[0]["N"]
                )

    return (
        mat,
        nmat,
    )


def valid_max(
    values: np.ndarray,
    counts: np.ndarray,
) -> float:
    """
    Maximum among strata with n >= MIN_N.
    """

    mask = (
        np.isfinite(values)
        & np.isfinite(counts)
        & (counts >= MIN_N)
    )

    vals = values[
        mask
    ]

    if len(vals) == 0:
        return 1.0

    vmax = float(
        np.nanmax(vals)
    )

    return (
        vmax
        if vmax > 0
        else 1.0
    )


def annotate_heatmap(
    ax,
    values: np.ndarray,
    counts: np.ndarray,
    fmt: str = "{:.2f}",
    integer: bool = False,
):
    """
    Annotate every cell with metric value and n.
    """

    nrows, ncols = (
        values.shape
    )

    for i in range(
        nrows
    ):

        for j in range(
            ncols
        ):

            value = (
                values[i, j]
            )

            n = (
                counts[i, j]
            )

            if not np.isfinite(
                n
            ):

                text = "–"

            elif n < MIN_N:

                text = (
                    f"n={int(n)}\n"
                    f"(<{MIN_N})"
                )

            elif np.isfinite(
                value
            ):

                if integer:

                    value_text = (
                        f"{int(round(value))}"
                    )

                else:

                    value_text = (
                        fmt.format(
                            value
                        )
                    )

                text = (
                    f"{value_text}\n"
                    f"(n={int(n)})"
                )

            else:

                text = (
                    f"n={int(n)}"
                )

            ax.text(
                j,
                i,
                text,
                ha="center",
                va="center",
                fontsize=10,
                color="black",
            )


def draw_heatmap_panel(
    ax,
    values: np.ndarray,
    counts: np.ndarray,
    title: str,
    cmap,
    vmin=None,
    vmax=None,
    integer: bool = False,
    fmt: str = "{:.2f}",
):
    """
    Draw one heatmap panel.

    n < MIN_N strata remain visible as gray annotated cells but are excluded
    from quantitative color encoding.
    """

    plot_values = (
        values.copy()
    )

    low_n = (
        np.isfinite(counts)
        & (counts < MIN_N)
    )

    plot_values[
        low_n
    ] = np.nan

    cmap_local = (
        cmap.copy()
    )

    cmap_local.set_bad(
        "#eeeeee"
    )

    masked = (
        np.ma.masked_invalid(
            plot_values
        )
    )

    image = ax.imshow(
        masked,
        aspect="auto",
        cmap=cmap_local,
        vmin=vmin,
        vmax=vmax,
    )

    ax.set_title(
        title,
        pad=10,
    )

    ax.set_xticks(
        np.arange(
            len(GROUP_ORDER)
        )
    )

    ax.set_xticklabels(
        [
            GROUP_LABELS[group]
            for group in GROUP_ORDER
        ]
    )

    ax.set_yticks(
        np.arange(
            len(ROW_LABELS)
        )
    )

    ax.set_yticklabels(
        ROW_LABELS
    )

    # Cell grid.
    ax.set_xticks(
        np.arange(
            -0.5,
            len(GROUP_ORDER),
            1,
        ),
        minor=True,
    )

    ax.set_yticks(
        np.arange(
            -0.5,
            len(ROW_LABELS),
            1,
        ),
        minor=True,
    )

    ax.grid(
        which="minor",
        color="white",
        linestyle="-",
        linewidth=1,
    )

    ax.tick_params(
        which="minor",
        bottom=False,
        left=False,
    )

    annotate_heatmap(
        ax,
        values,
        counts,
        fmt=fmt,
        integer=integer,
    )

    return image


def figure_title_and_save(
    fig,
    output_dir: Path,
    png_name: str,
    pdf_name: str,
):
    """
    Preserve the layout behavior of the manuscript figure.
    """

    fig.tight_layout()

    fig.savefig(
        output_dir / png_name,
        bbox_inches="tight",
        facecolor="white",
    )

    fig.savefig(
        output_dir / pdf_name,
        bbox_inches="tight",
        facecolor="white",
    )

    plt.close(
        fig
    )


# =============================================================================
# Figure S9 — DEL
# =============================================================================

def make_del_figure(
    df: pd.DataFrame,
    output_dir: Path,
):
    del_bp, del_n = (
        build_matrix(
            df,
            "DEL",
            "Median_breakpoint_displacement",
        )
    )

    del_sr, _ = (
        build_matrix(
            df,
            "DEL",
            "Median_size_ratio",
        )
    )

    del_ovl, _ = (
        build_matrix(
            df,
            "DEL",
            "Median_reciprocal_overlap_DEL",
        )
    )

    bp_max_del = valid_max(
        del_bp,
        del_n,
    )

    fig, axes = plt.subplots(
        1,
        3,
        figsize=(17, 10),
        constrained_layout=False,
    )

    # ------------------------------------------------------------------
    # A. Breakpoint displacement
    # ------------------------------------------------------------------

    image_a = draw_heatmap_panel(
        axes[0],
        del_bp,
        del_n,
        "A. Median breakpoint displacement (bp)",
        cmap=CMAP_A,
        vmin=0,
        vmax=bp_max_del,
        integer=True,
    )

    colorbar_a = fig.colorbar(
        image_a,
        ax=axes[0],
        fraction=0.046,
        pad=0.04,
    )

    colorbar_a.set_label(
        "Breakpoint displacement (bp)"
    )


    # ------------------------------------------------------------------
    # B. Size ratio
    # ------------------------------------------------------------------

    image_b = draw_heatmap_panel(
        axes[1],
        del_sr,
        del_n,
        "B. Median size ratio",
        cmap=CMAP_B,
        vmin=0,
        vmax=1,
        integer=False,
        fmt="{:.2f}",
    )

    colorbar_b = fig.colorbar(
        image_b,
        ax=axes[1],
        fraction=0.046,
        pad=0.04,
    )

    colorbar_b.set_label(
        "Size ratio"
    )


    # ------------------------------------------------------------------
    # C. Reciprocal overlap
    # ------------------------------------------------------------------

    image_c = draw_heatmap_panel(
        axes[2],
        del_ovl,
        del_n,
        "C. Median reciprocal overlap",
        cmap=CMAP_C,
        vmin=0,
        vmax=1,
        integer=False,
        fmt="{:.2f}",
    )

    colorbar_c = fig.colorbar(
        image_c,
        ax=axes[2],
        fraction=0.046,
        pad=0.04,
    )

    colorbar_c.set_label(
        "Reciprocal overlap"
    )

    fig.suptitle(
        "Figure S9. DEL variant characteristics by "
        "cross-framework TP agreement group",
        fontsize=15,
        y=1.02,
    )

    figure_title_and_save(
        fig,
        output_dir,
        "Figure_S9_DEL_variant_characteristics.png",
        "Figure_S9_DEL_variant_characteristics.pdf",
    )


# =============================================================================
# Figure S10 — INS
# =============================================================================

def make_ins_figure(
    df: pd.DataFrame,
    output_dir: Path,
):
    ins_bp, ins_n = (
        build_matrix(
            df,
            "INS",
            "Median_breakpoint_displacement",
        )
    )

    ins_sd, _ = (
        build_matrix(
            df,
            "INS",
            "Median_absolute_size_difference",
        )
    )

    ins_sr, _ = (
        build_matrix(
            df,
            "INS",
            "Median_size_ratio",
        )
    )

    bp_max_ins = valid_max(
        ins_bp,
        ins_n,
    )

    sd_max_ins = valid_max(
        ins_sd,
        ins_n,
    )

    fig, axes = plt.subplots(
        1,
        3,
        figsize=(17, 10),
        constrained_layout=False,
    )


    # ------------------------------------------------------------------
    # A. Breakpoint displacement
    # ------------------------------------------------------------------

    image_a = draw_heatmap_panel(
        axes[0],
        ins_bp,
        ins_n,
        "A. Median breakpoint displacement (bp)",
        cmap=CMAP_A,
        vmin=0,
        vmax=bp_max_ins,
        integer=True,
    )

    colorbar_a = fig.colorbar(
        image_a,
        ax=axes[0],
        fraction=0.046,
        pad=0.04,
    )

    colorbar_a.set_label(
        "Breakpoint displacement (bp)"
    )


    # ------------------------------------------------------------------
    # B. Absolute size difference
    # ------------------------------------------------------------------

    image_b = draw_heatmap_panel(
        axes[1],
        ins_sd,
        ins_n,
        "B. Median absolute size difference (bp)",
        cmap=CMAP_B,
        vmin=0,
        vmax=sd_max_ins,
        integer=True,
    )

    colorbar_b = fig.colorbar(
        image_b,
        ax=axes[1],
        fraction=0.046,
        pad=0.04,
    )

    colorbar_b.set_label(
        "Absolute size difference (bp)"
    )


    # ------------------------------------------------------------------
    # C. Size ratio
    # ------------------------------------------------------------------

    image_c = draw_heatmap_panel(
        axes[2],
        ins_sr,
        ins_n,
        "C. Median size ratio",
        cmap=CMAP_C,
        vmin=0,
        vmax=1,
        integer=False,
        fmt="{:.2f}",
    )

    colorbar_c = fig.colorbar(
        image_c,
        ax=axes[2],
        fraction=0.046,
        pad=0.04,
    )

    colorbar_c.set_label(
        "Size ratio"
    )

    fig.suptitle(
        "Figure S10. INS variant characteristics by "
        "cross-framework TP agreement group",
        fontsize=15,
        y=1.02,
    )

    figure_title_and_save(
        fig,
        output_dir,
        "Figure_S10_INS_variant_characteristics.png",
        "Figure_S10_INS_variant_characteristics.pdf",
    )


# =============================================================================
# Main
# =============================================================================

def main() -> None:
    parser = argparse.ArgumentParser(
        description=(
            "Create Figures S9 and S10 from "
            "agreement_group_summary.csv."
        )
    )

    parser.add_argument(
        "--root",
        type=Path,
        required=True,
        help=(
            "Analysis root containing "
            "cross_framework_characterization/."
        ),
    )

    parser.add_argument(
        "--input-file",
        type=Path,
        default=None,
        help=(
            "Optional agreement_group_summary.csv path. "
            "Default: <root>/cross_framework_characterization/"
            "agreement_group_summary.csv"
        ),
    )

    parser.add_argument(
        "--output-dir",
        type=Path,
        default=None,
        help=(
            "Optional output directory. "
            "Default: <root>/figures/cross_framework"
        ),
    )

    args = parser.parse_args()

    root = (
        args.root
        .expanduser()
        .resolve()
    )

    input_file = (
        args.input_file
        .expanduser()
        .resolve()
        if args.input_file is not None
        else (
            root
            / "cross_framework_characterization"
            / "agreement_group_summary.csv"
        )
    )

    output_dir = (
        args.output_dir
        .expanduser()
        .resolve()
        if args.output_dir is not None
        else (
            root
            / "figures"
            / "cross_framework"
        )
    )

    if not input_file.is_file():
        raise FileNotFoundError(
            input_file
        )

    output_dir.mkdir(
        parents=True,
        exist_ok=True,
    )

    df = pd.read_csv(
        input_file
    )

    df = validate_input(
        df
    )

    make_del_figure(
        df,
        output_dir,
    )

    make_ins_figure(
        df,
        output_dir,
    )

    print(
        "Done."
    )

    print()

    print(
        "Input:"
    )

    print(
        input_file
    )

    print()

    print(
        "Saved files:"
    )

    for filename in [
        "Figure_S9_DEL_variant_characteristics.png",
        "Figure_S9_DEL_variant_characteristics.pdf",
        "Figure_S10_INS_variant_characteristics.png",
        "Figure_S10_INS_variant_characteristics.pdf",
    ]:

        print(
            output_dir
            / filename
        )


if __name__ == "__main__":
    main()
