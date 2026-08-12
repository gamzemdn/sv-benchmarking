#!/usr/bin/env python3
"""
Combine genomic block-resampling results from all three benchmarking
frameworks and calculate empirical summary statistics.

Reported for Precision, Recall, and F1:

    mean
    standard deviation
    median
    minimum
    maximum
    empirical 2.5th percentile
    empirical 97.5th percentile
"""

import argparse
from pathlib import Path

import pandas as pd


def main():

    parser = argparse.ArgumentParser()

    parser.add_argument(
        "--base-dir",
        required=True,
        help="Path to block_resampling directory.",
    )

    args = parser.parse_args()

    base = Path(args.base_dir)

    tru_svb_file = (
        base
        / "metrics_truvari_svbenchmark_resampling.csv"
    )

    eval_file = (
        base
        / "metrics_evalsvcallers_resampling_default_overall_estimated.csv"
    )

    if not tru_svb_file.exists():

        raise FileNotFoundError(
            tru_svb_file
        )

    if not eval_file.exists():

        raise FileNotFoundError(
            eval_file
        )

    df1 = pd.read_csv(
        tru_svb_file
    )

    df2 = pd.read_csv(
        eval_file
    )

    columns = [
        "Sample",
        "Bootstrap",
        "Caller",
        "Benchmark_tool",
        "TP_base",
        "TP_call",
        "FP",
        "FN",
        "Precision",
        "Recall",
        "F1",
        "Base_count",
        "Call_count",
        "Source_file",
    ]

    df1 = df1[columns]
    df2 = df2[columns]

    all_df = pd.concat(
        [df1, df2],
        ignore_index=True,
    )

    all_df = all_df.sort_values(
        [
            "Benchmark_tool",
            "Sample",
            "Bootstrap",
            "Caller",
        ]
    )

    combined_file = (
        base
        / "metrics_all_frameworks_resampling.csv"
    )

    all_df.to_csv(
        combined_file,
        index=False,
    )

    # =====================================================================
    # Empirical summaries
    # =====================================================================

    metrics = [
        "Precision",
        "Recall",
        "F1",
    ]

    summary_rows = []

    for (
        sample,
        caller,
        tool,
    ), group in all_df.groupby(
        [
            "Sample",
            "Caller",
            "Benchmark_tool",
        ]
    ):

        row = {
            "Sample": sample,
            "Caller": caller,
            "Benchmark_tool": tool,
            "N_resampling": len(group),
        }

        for metric in metrics:

            values = (
                group[metric]
                .dropna()
                .astype(float)
            )

            row[
                f"{metric}_mean"
            ] = values.mean()

            row[
                f"{metric}_sd"
            ] = values.std(
                ddof=1
            )

            row[
                f"{metric}_median"
            ] = values.median()

            row[
                f"{metric}_min"
            ] = values.min()

            row[
                f"{metric}_max"
            ] = values.max()

            row[
                f"{metric}_p2.5"
            ] = values.quantile(
                0.025
            )

            row[
                f"{metric}_p97.5"
            ] = values.quantile(
                0.975
            )

        summary_rows.append(row)

    summary_df = pd.DataFrame(
        summary_rows
    )

    summary_df = summary_df.sort_values(
        [
            "Sample",
            "Benchmark_tool",
            "Caller",
        ]
    )

    summary_file = (
        base
        / "genomic_block_resampling_summary.csv"
    )

    summary_df.to_csv(
        summary_file,
        index=False,
    )

    print()
    print("Combined metrics:")
    print(combined_file)
    print()
    print("Summary:")
    print(summary_file)
    print()
    print("Rows by framework/sample:")
    print(
        all_df.groupby(
            [
                "Benchmark_tool",
                "Sample",
            ]
        ).size()
    )
    print()
    print(
        "Summary rows:",
        len(summary_df),
    )


if __name__ == "__main__":
    main()