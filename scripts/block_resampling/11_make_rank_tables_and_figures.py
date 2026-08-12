#!/usr/bin/env python3
"""
Create caller rankings from genomic block-resampling summaries.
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

    summary_file = (
        base
        / "genomic_block_resampling_summary.csv"
    )

    if not summary_file.exists():

        raise FileNotFoundError(
            summary_file
        )

    df = pd.read_csv(
        summary_file
    )

    df[
        "F1_rank_within_sample_framework"
    ] = (
        df.groupby(
            [
                "Sample",
                "Benchmark_tool",
            ]
        )["F1_mean"]
        .rank(
            ascending=False,
            method="min",
        )
        .astype(int)
    )

    df[
        "F1_empirical_interval_width"
    ] = (
        df["F1_p97.5"]
        - df["F1_p2.5"]
    )

    ranked = df.sort_values(
        [
            "Sample",
            "Benchmark_tool",
            "F1_rank_within_sample_framework",
            "Caller",
        ]
    )

    ranked_file = (
        base
        / "genomic_block_resampling_ranked.csv"
    )

    ranked.to_csv(
        ranked_file,
        index=False,
    )

    best = ranked[
        ranked[
            "F1_rank_within_sample_framework"
        ] == 1
    ][
        [
            "Sample",
            "Benchmark_tool",
            "Caller",
            "Precision_mean",
            "Recall_mean",
            "F1_mean",
            "F1_p2.5",
            "F1_p97.5",
        ]
    ]

    best_file = (
        base
        / "genomic_block_resampling_best_callers.csv"
    )

    best.to_csv(
        best_file,
        index=False,
    )

    print()
    print("Ranked table:")
    print(ranked_file)
    print()
    print("Highest-ranked caller:")
    print(
        best.to_string(
            index=False
        )
    )


if __name__ == "__main__":
    main()