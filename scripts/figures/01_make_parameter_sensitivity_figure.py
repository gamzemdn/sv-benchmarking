#!/usr/bin/env python3
"""
Create the main revision figure for the systematic OFAT parameter-sensitivity analysis.

Inputs
------
<root>/metric_tables/revision_sensitivity_master_long.csv
<root>/metric_tables/revision_sensitivity_parameter_summary.csv

Outputs
-------
<root>/revision_figures/
    Figure_Parameter_Sensitivity_Revision.png
    Figure_Parameter_Sensitivity_Revision.pdf
    Figure_Parameter_Sensitivity_Revision.svg
    Figure_Parameter_Sensitivity_plotted_data.csv

Figure design
-------------
A. Framework-level distribution of parameter-specific F1 ranges.
B. Truvari pctseq trajectories for selected caller/sample cases.
C. SVbenchmark Manta trajectories for normdist, normshift, and normsizediff
   in HG002 and NA12878.

The script reads the baseline parameter values directly from the master table,
so baseline points are inserted at pctseq=0.7 and normalized SVbenchmark
threshold=1.0 without hard-coding the F1 values.
"""

from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D


FRAMEWORK_ORDER = ["Truvari", "SVbenchmark", "EvalSVcallers"]

PANEL_B_CASES = [
    ("NA12878", "Lumpy"),
    ("HG002", "GRIDSS"),
    ("HG002", "Manta"),
]

PANEL_C_PARAMETERS = [
    "normdist",
    "normshift",
    "normsizediff",
]

DPI = 600


def trajectory(
    master: pd.DataFrame,
    sample: str,
    framework: str,
    caller: str,
    parameter: str,
) -> pd.DataFrame:
    """
    Return parameter value + F1 for all OFAT alternatives and the baseline.

    The baseline x value is read from Baseline_parameter_value in the
    corresponding alternative rows.
    """
    alternatives = master[
        (master["Sample"] == sample)
        & (master["Framework"] == framework)
        & (master["Caller"] == caller)
        & (master["Parameter"] == parameter)
        & (master["Configuration"] != "BASELINE")
    ].copy()

    if alternatives.empty:
        raise ValueError(
            f"No alternatives found for {sample}/{framework}/{caller}/{parameter}"
        )

    baseline_rows = master[
        (master["Sample"] == sample)
        & (master["Framework"] == framework)
        & (master["Caller"] == caller)
        & (master["Configuration"] == "BASELINE")
    ]

    if len(baseline_rows) != 1:
        raise ValueError(
            f"Expected one baseline for {sample}/{framework}/{caller}; "
            f"found {len(baseline_rows)}"
        )

    baseline_f1 = float(baseline_rows.iloc[0]["F1"])

    baseline_values = pd.to_numeric(
        alternatives["Baseline_parameter_value"],
        errors="coerce",
    ).dropna().unique()

    if len(baseline_values) != 1:
        raise ValueError(
            f"Could not resolve one baseline parameter value for "
            f"{sample}/{framework}/{caller}/{parameter}: {baseline_values}"
        )

    baseline_x = float(baseline_values[0])

    output = alternatives[
        [
            "Configuration",
            "Parameter_value",
            "F1",
            "Delta_F1",
        ]
    ].copy()

    output["Parameter_value"] = pd.to_numeric(
        output["Parameter_value"],
        errors="raise",
    )

    baseline_row = pd.DataFrame(
        [
            {
                "Configuration": "BASELINE",
                "Parameter_value": baseline_x,
                "F1": baseline_f1,
                "Delta_F1": 0.0,
            }
        ]
    )

    output = pd.concat(
        [output, baseline_row],
        ignore_index=True,
    ).sort_values("Parameter_value")

    return output


def jittered_positions(
    x_index: int,
    n: int,
    width: float = 0.16,
) -> np.ndarray:
    if n <= 1:
        return np.array([float(x_index)])

    offsets = np.linspace(-width, width, n)
    return x_index + offsets


def save_all(fig: plt.Figure, output_stem: Path) -> None:
    fig.savefig(
        output_stem.with_suffix(".png"),
        dpi=DPI,
        bbox_inches="tight",
    )
    fig.savefig(
        output_stem.with_suffix(".pdf"),
        bbox_inches="tight",
    )
    fig.savefig(
        output_stem.with_suffix(".svg"),
        bbox_inches="tight",
    )


def main() -> None:
    parser = argparse.ArgumentParser()

    parser.add_argument(
        "--root", type=Path, default=None,
        help="Analysis root. If supplied, defaults metric-dir=<root>/metric_tables and output-dir=<root>/revision_figures.",
    )

    parser.add_argument(
        "--metric-dir",
        type=Path,
        default=None,
    )
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=None,
    )

    args = parser.parse_args()

    root = args.root.expanduser().resolve() if args.root is not None else None
    if args.metric_dir is not None:
        metric_dir = args.metric_dir.expanduser().resolve()
    elif root is not None:
        metric_dir = root / "metric_tables"
    else:
        raise ValueError("Provide --root or --metric-dir.")

    if args.output_dir is not None:
        output_dir = args.output_dir.expanduser().resolve()
    elif root is not None:
        output_dir = root / "revision_figures"
    else:
        output_dir = Path("revision_figures").resolve()

    output_dir.mkdir(parents=True, exist_ok=True)

    master_file = metric_dir / "revision_sensitivity_master_long.csv"
    summary_file = metric_dir / "revision_sensitivity_parameter_summary.csv"

    if not master_file.is_file():
        raise FileNotFoundError(master_file)

    if not summary_file.is_file():
        raise FileNotFoundError(summary_file)

    master = pd.read_csv(master_file)
    summary = pd.read_csv(summary_file)

    required_master = {
        "Sample",
        "Framework",
        "Caller",
        "Configuration",
        "Parameter",
        "Parameter_value",
        "Baseline_parameter_value",
        "F1",
        "Delta_F1",
    }

    missing = required_master - set(master.columns)

    if missing:
        raise ValueError(
            f"Master table is missing columns: {sorted(missing)}"
        )

    plotted_records = []

    # ------------------------------------------------------------------
    # Figure canvas
    # ------------------------------------------------------------------

    fig = plt.figure(figsize=(16, 9))

    grid = fig.add_gridspec(
        2,
        2,
        height_ratios=[0.9, 1.2],
        hspace=0.30,
        wspace=0.28,
    )

    ax_a = fig.add_subplot(grid[0, :])
    ax_b = fig.add_subplot(grid[1, 0])
    ax_c = fig.add_subplot(grid[1, 1])

    # ==================================================================
    # Panel A — framework-level range distributions
    # ==================================================================

    distributions = []

    for framework in FRAMEWORK_ORDER:
        values = (
            summary.loc[
                summary["Framework"] == framework,
                "F1_range_including_baseline",
            ]
            .dropna()
            .astype(float)
            .to_numpy()
        )

        distributions.append(values)

    box = ax_a.boxplot(
        distributions,
        positions=np.arange(1, len(FRAMEWORK_ORDER) + 1),
        widths=0.48,
        patch_artist=False,
        showfliers=False,
        medianprops={"linewidth": 1.7},
        whiskerprops={"linewidth": 1.2},
        capprops={"linewidth": 1.2},
        boxprops={"linewidth": 1.3},
    )

    for index, (framework, values) in enumerate(
        zip(FRAMEWORK_ORDER, distributions),
        start=1,
    ):
        x = jittered_positions(index, len(values))

        ax_a.scatter(
            x,
            values,
            s=26,
            alpha=0.55,
            zorder=3,
        )

        mean_value = float(np.mean(values))

        ax_a.scatter(
            [index],
            [mean_value],
            marker="D",
            s=58,
            zorder=4,
        )

        for value in values:
            plotted_records.append(
                {
                    "Panel": "A",
                    "Framework": framework,
                    "Sample": "",
                    "Caller": "",
                    "Parameter": "",
                    "Parameter_value": "",
                    "F1_or_range": value,
                    "Configuration": "",
                }
            )

    ax_a.set_xticks(
        np.arange(1, len(FRAMEWORK_ORDER) + 1)
    )
    ax_a.set_xticklabels(
        FRAMEWORK_ORDER,
        fontsize=11,
    )
    ax_a.set_ylabel(
        "Parameter-specific F1 range\n(including baseline)",
        fontsize=11,
    )
    ax_a.set_title(
        "A  Distribution of parameter-specific F1 ranges",
        loc="left",
        fontsize=13,
        fontweight="bold",
        pad=10,
    )
    ax_a.grid(
        axis="y",
        alpha=0.22,
    )

    mean_handle = Line2D(
        [0],
        [0],
        marker="D",
        linestyle="None",
        markersize=7,
        label="Mean",
    )
    point_handle = Line2D(
        [0],
        [0],
        marker="o",
        linestyle="None",
        markersize=6,
        alpha=0.6,
        label="Sample–caller–parameter group",
    )

    ax_a.legend(
        handles=[mean_handle, point_handle],
        frameon=False,
        loc="upper right",
        fontsize=9,
    )

    # ==================================================================
    # Panel B — Truvari pctseq
    # ==================================================================

    markers = ["o", "s", "^"]

    for marker, (sample, caller) in zip(
        markers,
        PANEL_B_CASES,
    ):
        data = trajectory(
            master,
            sample=sample,
            framework="Truvari",
            caller=caller,
            parameter="pctseq",
        )

        label = f"{sample}–{caller}"

        ax_b.plot(
            data["Parameter_value"],
            data["F1"],
            marker=marker,
            linewidth=2.0,
            markersize=6,
            label=label,
        )

        for _, row in data.iterrows():
            plotted_records.append(
                {
                    "Panel": "B",
                    "Framework": "Truvari",
                    "Sample": sample,
                    "Caller": caller,
                    "Parameter": "pctseq",
                    "Parameter_value": row["Parameter_value"],
                    "F1_or_range": row["F1"],
                    "Configuration": row["Configuration"],
                }
            )

    ax_b.axvline(
        0.7,
        linestyle="--",
        linewidth=1.2,
        alpha=0.7,
    )
    ax_b.text(
        0.7,
        0.985,
        " baseline = 0.7",
        transform=ax_b.get_xaxis_transform(),
        ha="left",
        va="top",
        fontsize=8.5,
    )

    ax_b.set_xticks(
        [0.5, 0.6, 0.7, 0.8, 0.9]
    )
    ax_b.set_xlabel(
        "Truvari pctseq",
        fontsize=11,
    )
    ax_b.set_ylabel(
        "F1 score",
        fontsize=11,
    )
    ax_b.set_title(
        "B  Truvari pctseq response",
        loc="left",
        fontsize=13,
        fontweight="bold",
        pad=10,
    )
    ax_b.grid(
        alpha=0.22,
    )
    ax_b.legend(
        frameon=False,
        fontsize=9,
        loc="best",
    )

    # ==================================================================
    # Panel C — SVbenchmark Manta
    # ==================================================================

    cycle_colors = plt.rcParams["axes.prop_cycle"].by_key()["color"]

    parameter_styles = {
        parameter: cycle_colors[i % len(cycle_colors)]
        for i, parameter in enumerate(PANEL_C_PARAMETERS)
    }

    sample_styles = {
        "HG002": "-",
        "NA12878": "--",
    }

    parameter_markers = {
        "normdist": "o",
        "normshift": "s",
        "normsizediff": "^",
    }

    for parameter in PANEL_C_PARAMETERS:
        for sample in ("HG002", "NA12878"):
            data = trajectory(
                master,
                sample=sample,
                framework="SVbenchmark",
                caller="Manta",
                parameter=parameter,
            )

            ax_c.plot(
                data["Parameter_value"],
                data["F1"],
                color=parameter_styles[parameter],
                linestyle=sample_styles[sample],
                marker=parameter_markers[parameter],
                linewidth=1.9,
                markersize=5.5,
            )

            for _, row in data.iterrows():
                plotted_records.append(
                    {
                        "Panel": "C",
                        "Framework": "SVbenchmark",
                        "Sample": sample,
                        "Caller": "Manta",
                        "Parameter": parameter,
                        "Parameter_value": row["Parameter_value"],
                        "F1_or_range": row["F1"],
                        "Configuration": row["Configuration"],
                    }
                )

    ax_c.axvline(
        1.0,
        linestyle=":",
        linewidth=1.2,
        alpha=0.75,
    )

    ax_c.text(
        1.0,
        0.985,
        " baseline = 1.0",
        transform=ax_c.get_xaxis_transform(),
        ha="right",
        va="top",
        fontsize=8.5,
    )

    ax_c.set_xticks(
        [0.1, 0.3, 0.5, 0.7, 1.0]
    )
    ax_c.set_xlabel(
        "Normalized matching threshold",
        fontsize=11,
    )
    ax_c.set_ylabel(
        "F1 score",
        fontsize=11,
    )
    ax_c.set_title(
        "C  SVbenchmark Manta response",
        loc="left",
        fontsize=13,
        fontweight="bold",
        pad=10,
    )
    ax_c.grid(
        alpha=0.22,
    )

    parameter_handles = [
        Line2D(
            [0],
            [0],
            color=parameter_styles[p],
            linewidth=2,
            marker=parameter_markers[p],
            markersize=5.5,
            label=p,
        )
        for p in PANEL_C_PARAMETERS
    ]

    sample_handles = [
        Line2D(
            [0],
            [0],
            linestyle=sample_styles[s],
            linewidth=1.8,
            label=s,
        )
        for s in ("HG002", "NA12878")
    ]

    legend_parameters = ax_c.legend(
        handles=parameter_handles,
        title="Parameter",
        frameon=False,
        fontsize=8.5,
        title_fontsize=9,
        loc="center left",
        bbox_to_anchor=(1.01, 0.30),
    )
    ax_c.add_artist(legend_parameters)

    ax_c.legend(
        handles=sample_handles,
        title="Sample",
        frameon=False,
        fontsize=8.5,
        title_fontsize=9,
        loc="upper left",
    )

    # ------------------------------------------------------------------
    # Global formatting
    # ------------------------------------------------------------------

    # Overall title and explanatory text are kept in the manuscript caption.

    fig.subplots_adjust(top=0.96, bottom=0.08, right=0.91)

    output_stem = output_dir / "Figure_Parameter_Sensitivity_Revision"

    save_all(
        fig,
        output_stem,
    )

    plotted_data_file = (
        output_dir
        / "Figure_Parameter_Sensitivity_plotted_data.csv"
    )

    pd.DataFrame(
        plotted_records
    ).to_csv(
        plotted_data_file,
        index=False,
    )

    print("Created:")
    print(output_stem.with_suffix(".png"))
    print(output_stem.with_suffix(".pdf"))
    print(output_stem.with_suffix(".svg"))
    print(plotted_data_file)


if __name__ == "__main__":
    main()
