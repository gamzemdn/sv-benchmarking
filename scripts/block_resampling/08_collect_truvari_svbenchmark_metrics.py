#!/usr/bin/env python3
"""
Collect genomic block-resampling metrics for Truvari and SVbenchmark.

Expected input structure
------------------------
<root>/block_resampling/outputs/

    truvari_default/
        HG002/
            bootstrap_0001/
                manta/
                    summary.txt
                delly/
                lumpy/
                gridss/
                wham/
            ...
        NA12878/
            ...

    svbenchmark_default/
        HG002/
            bootstrap_0001/
                manta/
                    benchmark.report
                ...
        NA12878/
            ...

Output
------
<root>/block_resampling/
    metrics_truvari_svbenchmark_bootstrap.csv

The output columns are intentionally kept identical to the historical
genomic block-resampling analysis so that the downstream EvalSVcallers
combination and summary scripts remain compatible.
"""

from __future__ import annotations

import argparse
import json
import math
import re
from pathlib import Path
from typing import Any

import pandas as pd


EXPECTED_SAMPLES = {
    "HG002",
    "NA12878",
}

EXPECTED_CALLERS = {
    "manta",
    "delly",
    "lumpy",
    "gridss",
    "wham",
}

EXPECTED_BOOTSTRAPS_PER_GROUP = 200


# =============================================================================
# Generic helpers
# =============================================================================

def safe_float(
    value: Any,
) -> float | None:
    """
    Convert value to finite float.

    Returns None when conversion is impossible or value is non-finite.
    """

    if value is None:
        return None

    try:
        number = float(
            value
        )
    except (
        TypeError,
        ValueError,
    ):
        return None

    if not math.isfinite(
        number
    ):
        return None

    return number


def safe_int(
    value: Any,
) -> int | None:
    """
    Convert value to integer when possible.
    """

    if value is None:
        return None

    try:
        return int(
            value
        )
    except (
        TypeError,
        ValueError,
    ):
        return None


def calculate_f1(
    precision: float | None,
    recall: float | None,
) -> float | None:
    """
    Calculate F1 from precision and recall.
    """

    if (
        precision is None
        or recall is None
    ):
        return None

    if (
        precision + recall
        == 0
    ):
        return 0.0

    return (
        2.0
        * precision
        * recall
        / (
            precision
            + recall
        )
    )


# =============================================================================
# Truvari
# =============================================================================

def parse_truvari_summary(
    summary_file: Path,
) -> dict[str, Any]:
    """
    Parse Truvari summary.txt.

    Truvari 3.0.0 summary.txt is JSON-formatted.
    """

    with summary_file.open(
        "r",
        encoding="utf-8",
    ) as handle:

        data = json.load(
            handle
        )

    return {
        "TP_base":
            safe_int(
                data.get(
                    "TP-base"
                )
            ),

        "TP_call":
            safe_int(
                data.get(
                    "TP-call"
                )
            ),

        "FP":
            safe_int(
                data.get(
                    "FP"
                )
            ),

        "FN":
            safe_int(
                data.get(
                    "FN"
                )
            ),

        "Precision":
            safe_float(
                data.get(
                    "precision"
                )
            ),

        "Recall":
            safe_float(
                data.get(
                    "recall"
                )
            ),

        "F1":
            safe_float(
                data.get(
                    "f1"
                )
            ),

        "Base_count":
            safe_int(
                data.get(
                    "base cnt"
                )
            ),

        "Call_count":
            safe_int(
                data.get(
                    "call cnt"
                )
            ),
    }


def collect_truvari(
    truvari_base: Path,
) -> tuple[
    list[dict[str, Any]],
    list[str],
]:

    rows: list[
        dict[str, Any]
    ] = []

    warnings: list[
        str
    ] = []


    if not truvari_base.is_dir():

        warnings.append(
            "Truvari output directory "
            f"not found: {truvari_base}"
        )

        return (
            rows,
            warnings,
        )


    summary_files = sorted(
        truvari_base.glob(
            "*/*/*/summary.txt"
        )
    )


    for summary_file in (
        summary_files
    ):

        # Expected:
        #
        # truvari_default/
        # SAMPLE/
        # bootstrap_xxxx/
        # caller/
        # summary.txt

        caller = (
            summary_file
            .parent
            .name
        )

        bootstrap = (
            summary_file
            .parent
            .parent
            .name
        )

        sample = (
            summary_file
            .parent
            .parent
            .parent
            .name
        )


        if (
            sample
            not in EXPECTED_SAMPLES
        ):

            warnings.append(
                "Unexpected sample in "
                f"{summary_file}: "
                f"{sample}"
            )


        if (
            caller
            not in EXPECTED_CALLERS
        ):

            warnings.append(
                "Unexpected caller in "
                f"{summary_file}: "
                f"{caller}"
            )


        try:

            data = (
                parse_truvari_summary(
                    summary_file
                )
            )

        except (
            OSError,
            json.JSONDecodeError,
        ) as exc:

            warnings.append(
                "Could not parse Truvari "
                f"summary: {summary_file}: "
                f"{exc}"
            )

            continue


        rows.append(
            {
                "Sample":
                    sample,

                "Bootstrap":
                    bootstrap,

                "Caller":
                    caller,

                "Benchmark_tool":
                    "Truvari",

                "TP_base":
                    data[
                        "TP_base"
                    ],

                "TP_call":
                    data[
                        "TP_call"
                    ],

                "FP":
                    data[
                        "FP"
                    ],

                "FN":
                    data[
                        "FN"
                    ],

                "Precision":
                    data[
                        "Precision"
                    ],

                "Recall":
                    data[
                        "Recall"
                    ],

                "F1":
                    data[
                        "F1"
                    ],

                "Base_count":
                    data[
                        "Base_count"
                    ],

                "Call_count":
                    data[
                        "Call_count"
                    ],

                "Source_file":
                    str(
                        summary_file
                    ),
            }
        )


    return (
        rows,
        warnings,
    )


# =============================================================================
# SVbenchmark
# =============================================================================

def extract_int(
    text: str,
    pattern: str,
) -> int | None:

    match = re.search(
        pattern,
        text,
        flags=(
            re.IGNORECASE
            | re.MULTILINE
        ),
    )

    if not match:
        return None

    return int(
        match.group(1)
    )


def extract_percentage(
    text: str,
    pattern: str,
) -> float | None:

    match = re.search(
        pattern,
        text,
        flags=(
            re.IGNORECASE
            | re.MULTILINE
        ),
    )

    if not match:
        return None

    return (
        float(
            match.group(1)
        )
        / 100.0
    )


def extract_f1(
    text: str,
) -> float | None:
    """
    Extract the F1 value written in benchmark.report.

    SVbenchmark writes an unrounded F1 value. This is preferred over
    recalculating F1 from the rounded percentage values when available.
    """

    patterns = [
        (
            r"^\s*F1\b.*?:\s*"
            r"([+-]?"
            r"(?:\d+(?:\.\d*)?"
            r"|\.\d+"
            r"|nan"
            r"|inf"
            r"|-inf))"
        ),
    ]


    for pattern in patterns:

        match = re.search(
            pattern,
            text,
            flags=(
                re.IGNORECASE
                | re.MULTILINE
            ),
        )

        if match:

            return safe_float(
                match.group(1)
            )


    return None


def parse_svbenchmark_report(
    report_file: Path,
) -> dict[str, Any]:

    text = (
        report_file
        .read_text(
            encoding="utf-8",
            errors="replace",
        )
    )


    dtp = extract_int(
        text,
        (
            r"Number\s+of\s+detected\s+"
            r"true\s+variants\s*"
            r"\(DTP\)\s*:\s*(\d+)"
        ),
    )


    fn = extract_int(
        text,
        (
            r"Number\s+of\s+undetected\s+"
            r"true\s+variants\s*"
            r"\(FN\)\s*:\s*(\d+)"
        ),
    )


    ptp = extract_int(
        text,
        (
            r"Number\s+of\s+predictions\s+"
            r"that\s+are\s+true\s*"
            r"\(PTP\)\s*:\s*(\d+)"
        ),
    )


    fp = extract_int(
        text,
        (
            r"Number\s+of\s+false\s+"
            r"positives\s*"
            r"\(FP\)\s*:\s*(\d+)"
        ),
    )


    recall = extract_percentage(
        text,
        (
            r"Recall\s*"
            r"\(DTP/\(DTP\+FN\)\)"
            r"\s*:\s*"
            r"([+-]?"
            r"(?:\d+(?:\.\d*)?"
            r"|\.\d+))"
            r"\s*%"
        ),
    )


    precision = extract_percentage(
        text,
        (
            r"Precision\s*"
            r"\(PTP/\(PTP\+FP\)\)"
            r"\s*:\s*"
            r"([+-]?"
            r"(?:\d+(?:\.\d*)?"
            r"|\.\d+))"
            r"\s*%"
        ),
    )


    reported_f1 = (
        extract_f1(
            text
        )
    )


    if (
        reported_f1
        is None
    ):

        f1 = calculate_f1(
            precision,
            recall,
        )

        f1_source = (
            "recalculated_from_"
            "rounded_precision_recall"
        )

    else:

        f1 = reported_f1

        f1_source = (
            "benchmark.report"
        )


    return {
        "TP_base":
            dtp,

        "TP_call":
            ptp,

        "FP":
            fp,

        "FN":
            fn,

        "Precision":
            precision,

        "Recall":
            recall,

        "F1":
            f1,

        # These fields are not directly needed by the downstream
        # summary script but are useful for provenance.
        "_F1_source":
            f1_source,
    }


def collect_svbenchmark(
    svbenchmark_base: Path,
) -> tuple[
    list[dict[str, Any]],
    list[str],
]:

    rows: list[
        dict[str, Any]
    ] = []

    warnings: list[
        str
    ] = []


    if not svbenchmark_base.is_dir():

        warnings.append(
            "SVbenchmark output directory "
            f"not found: "
            f"{svbenchmark_base}"
        )

        return (
            rows,
            warnings,
        )


    report_files = sorted(
        svbenchmark_base.glob(
            "*/*/*/benchmark.report"
        )
    )


    for report_file in (
        report_files
    ):

        # Expected:
        #
        # svbenchmark_default/
        # SAMPLE/
        # bootstrap_xxxx/
        # caller/
        # benchmark.report

        caller = (
            report_file
            .parent
            .name
        )

        bootstrap = (
            report_file
            .parent
            .parent
            .name
        )

        sample = (
            report_file
            .parent
            .parent
            .parent
            .name
        )


        if (
            sample
            not in EXPECTED_SAMPLES
        ):

            warnings.append(
                "Unexpected sample in "
                f"{report_file}: "
                f"{sample}"
            )


        if (
            caller
            not in EXPECTED_CALLERS
        ):

            warnings.append(
                "Unexpected caller in "
                f"{report_file}: "
                f"{caller}"
            )


        try:

            data = (
                parse_svbenchmark_report(
                    report_file
                )
            )

        except OSError as exc:

            warnings.append(
                "Could not parse "
                "SVbenchmark report: "
                f"{report_file}: "
                f"{exc}"
            )

            continue


        missing_metrics = [
            metric
            for metric in (
                "TP_base",
                "TP_call",
                "FP",
                "FN",
                "Precision",
                "Recall",
                "F1",
            )
            if data[
                metric
            ] is None
        ]


        if missing_metrics:

            warnings.append(
                "Missing SVbenchmark metrics "
                f"in {report_file}: "
                + ", ".join(
                    missing_metrics
                )
            )


        rows.append(
            {
                "Sample":
                    sample,

                "Bootstrap":
                    bootstrap,

                "Caller":
                    caller,

                "Benchmark_tool":
                    "SVBenchmark",

                # Important:
                # DTP is the truth-side TP count,
                # whereas PTP is the caller-side
                # accepted prediction count.
                "TP_base":
                    data[
                        "TP_base"
                    ],

                "TP_call":
                    data[
                        "TP_call"
                    ],

                "FP":
                    data[
                        "FP"
                    ],

                "FN":
                    data[
                        "FN"
                    ],

                "Precision":
                    data[
                        "Precision"
                    ],

                "Recall":
                    data[
                        "Recall"
                    ],

                "F1":
                    data[
                        "F1"
                    ],

                "Base_count":
                    None,

                "Call_count":
                    None,

                "Source_file":
                    str(
                        report_file
                    ),
            }
        )


    return (
        rows,
        warnings,
    )


# =============================================================================
# Validation
# =============================================================================

def validate_counts(
    dataframe: pd.DataFrame,
) -> list[str]:

    warnings: list[
        str
    ] = []


    if dataframe.empty:

        warnings.append(
            "No metric rows were collected."
        )

        return warnings


    for tool in (
        "Truvari",
        "SVBenchmark",
    ):

        tool_df = dataframe[
            dataframe[
                "Benchmark_tool"
            ] == tool
        ]


        expected_total = (
            len(
                EXPECTED_SAMPLES
            )
            * len(
                EXPECTED_CALLERS
            )
            * EXPECTED_BOOTSTRAPS_PER_GROUP
        )


        observed_total = len(
            tool_df
        )


        if (
            observed_total
            != expected_total
        ):

            warnings.append(
                f"{tool}: expected "
                f"{expected_total} rows "
                f"(2 samples × 5 callers × "
                f"{EXPECTED_BOOTSTRAPS_PER_GROUP} "
                f"iterations), observed "
                f"{observed_total}."
            )


        group_counts = (
            tool_df
            .groupby(
                [
                    "Sample",
                    "Caller",
                ]
            )
            .size()
        )


        for sample in sorted(
            EXPECTED_SAMPLES
        ):

            for caller in sorted(
                EXPECTED_CALLERS
            ):

                observed = int(
                    group_counts.get(
                        (
                            sample,
                            caller,
                        ),
                        0,
                    )
                )


                if (
                    observed
                    != EXPECTED_BOOTSTRAPS_PER_GROUP
                ):

                    warnings.append(
                        f"{tool}: "
                        f"{sample}/{caller}: "
                        f"expected "
                        f"{EXPECTED_BOOTSTRAPS_PER_GROUP} "
                        f"iterations, observed "
                        f"{observed}."
                    )


    duplicates = (
        dataframe
        .duplicated(
            [
                "Sample",
                "Bootstrap",
                "Caller",
                "Benchmark_tool",
            ]
        )
    )


    if duplicates.any():

        warnings.append(
            "Duplicate "
            "Sample/Bootstrap/Caller/"
            "Benchmark_tool rows detected: "
            f"{int(duplicates.sum())}"
        )


    return warnings


# =============================================================================
# Main
# =============================================================================

def main() -> None:

    parser = argparse.ArgumentParser(
        description=(
            "Collect Truvari and "
            "SVbenchmark metrics from "
            "genomic block-resampling outputs."
        )
    )


    parser.add_argument(
        "--root",
        type=Path,
        required=True,
        help=(
            "Main analysis output root. "
            "The script expects "
            "<root>/block_resampling/."
        ),
    )


    parser.add_argument(
        "--output-file",
        type=Path,
        default=None,
        help=(
            "Optional custom output CSV. "
            "Default: "
            "<root>/block_resampling/"
            "metrics_truvari_svbenchmark_bootstrap.csv"
        ),
    )


    parser.add_argument(
        "--strict",
        action="store_true",
        help=(
            "Exit with an error unless all "
            "2 × 5 × 200 results are present "
            "for both frameworks."
        ),
    )


    args = parser.parse_args()


    root = (
        args.root
        .expanduser()
        .resolve()
    )


    base = (
        root
        / "block_resampling"
    )


    truvari_base = (
        base
        / "outputs"
        / "truvari_default"
    )


    svbenchmark_base = (
        base
        / "outputs"
        / "svbenchmark_default"
    )


    if (
        args.output_file
        is None
    ):

        output_file = (
            base
            / "metrics_truvari_svbenchmark_bootstrap.csv"
        )

    else:

        output_file = (
            args.output_file
            .expanduser()
            .resolve()
        )


    output_file.parent.mkdir(
        parents=True,
        exist_ok=True,
    )


    # -------------------------------------------------------------------------
    # Collect
    # -------------------------------------------------------------------------

    truvari_rows, truvari_warnings = (
        collect_truvari(
            truvari_base
        )
    )


    svbenchmark_rows, svbenchmark_warnings = (
        collect_svbenchmark(
            svbenchmark_base
        )
    )


    rows = (
        truvari_rows
        + svbenchmark_rows
    )


    if not rows:

        raise RuntimeError(
            "No Truvari or SVbenchmark "
            "block-resampling metrics found."
        )


    dataframe = pd.DataFrame(
        rows
    )


    expected_columns = [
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


    dataframe = dataframe[
        expected_columns
    ]


    dataframe = (
        dataframe
        .sort_values(
            [
                "Benchmark_tool",
                "Sample",
                "Bootstrap",
                "Caller",
            ]
        )
        .reset_index(
            drop=True
        )
    )


    # -------------------------------------------------------------------------
    # Validation
    # -------------------------------------------------------------------------

    warnings = (
        truvari_warnings
        + svbenchmark_warnings
        + validate_counts(
            dataframe
        )
    )


    # -------------------------------------------------------------------------
    # Save
    # -------------------------------------------------------------------------

    dataframe.to_csv(
        output_file,
        index=False,
    )


    # -------------------------------------------------------------------------
    # Console report
    # -------------------------------------------------------------------------

    print()
    print(
        "=" * 72
    )

    print(
        "TRUVARI + SVBENCHMARK "
        "BLOCK-RESAMPLING METRICS"
    )

    print(
        "=" * 72
    )


    print(
        f"Saved: {output_file}"
    )

    print()


    print(
        "Rows by framework:"
    )

    print(
        dataframe[
            "Benchmark_tool"
        ]
        .value_counts()
        .sort_index()
        .to_string()
    )

    print()


    print(
        "Rows by sample/framework:"
    )

    print(
        dataframe
        .groupby(
            [
                "Sample",
                "Benchmark_tool",
            ]
        )
        .size()
        .to_string()
    )

    print()


    print(
        f"Total rows: {len(dataframe)}"
    )


    if warnings:

        print()

        print(
            "WARNINGS:"
        )

        for warning in (
            dict.fromkeys(
                warnings
            )
        ):

            print(
                f"  - {warning}"
            )

    else:

        print()

        print(
            "Validation: OK"
        )

        print(
            "Expected:"
        )

        print(
            "  Truvari     = 2000 rows"
        )

        print(
            "  SVBenchmark = 2000 rows"
        )

        print(
            "  Total        = 4000 rows"
        )


    if (
        args.strict
        and warnings
    ):

        raise RuntimeError(
            "Strict validation failed. "
            "See warnings above."
        )


if __name__ == "__main__":
    main()
