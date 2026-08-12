#!/usr/bin/env python3
"""
Collect EvalSVcallers genomic block-resampling metrics.

The analysis uses:

    Category A
    support threshold = 2

EvalSVcallers reports precision and recall percentages rounded to one
decimal place. Overall DEL+INS TP/FP/FN values are therefore estimated
from the reported percentages and record counts, reproducing the
procedure used in the original analysis.
"""

import argparse
import re
from pathlib import Path

import numpy as np
import pandas as pd


DEFAULT_THRESHOLD = 2
DEFAULT_CATEGORY = "A"


def safe_float(value):

    try:
        return float(value)

    except Exception:
        return np.nan


def parse_eval_file(path):

    text = path.read_text(
        errors="replace"
    )

    lines = text.splitlines()

    # ---------------------------------------------------------------------
    # Reference counts
    # ---------------------------------------------------------------------

    ref_counts = {}

    for line in lines:

        match = re.match(
            r"^Ref-(DEL|INS|DUP|INV):\s*(\d+)",
            line.strip(),
        )

        if match:

            ref_counts[
                match.group(1)
            ] = int(match.group(2))

    current_svtype = None
    thresholds = []
    parsed = {}

    i = 0

    while i < len(lines):

        stripped = lines[i].strip()

        # -------------------------------------------------------------
        # SVTYPE section
        # -------------------------------------------------------------

        match_sv = re.match(
            r"^##\s*(DEL|INS|DUP|INV)\s*##",
            stripped,
        )

        if match_sv:

            current_svtype = (
                match_sv.group(1)
            )

            thresholds = []

            i += 1
            continue

        # -------------------------------------------------------------
        # Support threshold header
        # -------------------------------------------------------------

        if (
            "<Number of supporting reads>"
            in stripped
        ):

            if i + 1 < len(lines):

                thresholds = [
                    int(value)
                    for value
                    in lines[i + 1].strip().split()
                    if value.strip().isdigit()
                ]

            i += 2
            continue

        # -------------------------------------------------------------
        # Metric rows
        # -------------------------------------------------------------

        match_row = re.match(
            r"^(Call|Recall|Precis)\s+\(([^)]+)\)\s+(.*)$",
            stripped,
        )

        if (
            match_row
            and current_svtype
            and thresholds
        ):

            metric = match_row.group(1)
            category = match_row.group(2)

            values = (
                match_row
                .group(3)
                .strip()
                .split()
            )

            for threshold, value in zip(
                thresholds,
                values,
            ):

                key = (
                    current_svtype,
                    category,
                    threshold,
                )

                if key not in parsed:

                    parsed[key] = {
                        "SVTYPE": current_svtype,
                        "Category": category,
                        "Support_threshold": threshold,
                        "Ref_count": ref_counts.get(
                            current_svtype,
                            np.nan,
                        ),
                        "Call_count": np.nan,
                        "Recall": np.nan,
                        "Precision": np.nan,
                    }

                if metric == "Call":

                    parsed[key][
                        "Call_count"
                    ] = int(float(value))

                elif metric == "Recall":

                    parsed[key][
                        "Recall"
                    ] = safe_float(value) / 100

                elif metric == "Precis":

                    parsed[key][
                        "Precision"
                    ] = safe_float(value) / 100

        i += 1

    output = []

    for item in parsed.values():

        precision = item["Precision"]
        recall = item["Recall"]

        if (
            pd.isna(precision)
            or pd.isna(recall)
            or (precision + recall) == 0
        ):

            f1 = np.nan

        else:

            f1 = (
                2
                * precision
                * recall
                / (precision + recall)
            )

        item["F1"] = f1

        # -------------------------------------------------------------
        # Estimated counts
        #
        # EvalSVcallers reports percentages rounded to one decimal place.
        # Therefore these counts are approximate.
        # -------------------------------------------------------------

        ref_count = item["Ref_count"]
        call_count = item["Call_count"]

        if (
            not pd.isna(ref_count)
            and not pd.isna(recall)
        ):

            item["TP_base_est"] = int(
                round(
                    ref_count
                    * recall
                )
            )

            item["FN_est"] = int(
                round(
                    ref_count
                    - item["TP_base_est"]
                )
            )

        else:

            item["TP_base_est"] = np.nan
            item["FN_est"] = np.nan

        if (
            not pd.isna(call_count)
            and not pd.isna(precision)
        ):

            item["TP_call_est"] = int(
                round(
                    call_count
                    * precision
                )
            )

            item["FP_est"] = int(
                round(
                    call_count
                    - item["TP_call_est"]
                )
            )

        else:

            item["TP_call_est"] = np.nan
            item["FP_est"] = np.nan

        output.append(item)

    return output


def main():

    parser = argparse.ArgumentParser()

    parser.add_argument(
        "--base-dir",
        required=True,
        help="Path to block_resampling directory.",
    )

    args = parser.parse_args()

    base = Path(args.base_dir)

    eval_base = (
        base
        / "outputs"
        / "evalsvcallers_default"
    )

    rows = []

    for file in sorted(
        eval_base.glob(
            "*/bootstrap_*/*/caller_overlap.vcf"
        )
    ):

        caller = file.parent.name

        iteration = (
            file.parent.parent.name
        )

        sample = (
            file.parent.parent.parent.name
        )

        parsed_rows = parse_eval_file(
            file
        )

        for row in parsed_rows:

            row.update(
                {
                    "Sample": sample,
                    "Bootstrap": iteration,
                    "Caller": caller,
                    "Benchmark_tool": (
                        "EvalSVcallers"
                    ),
                    "Source_file": str(file),
                }
            )

            rows.append(row)

    df = pd.DataFrame(rows)

    if df.empty:

        raise RuntimeError(
            "No EvalSVcallers results were parsed."
        )

    df = df[
        [
            "Sample",
            "Bootstrap",
            "Caller",
            "Benchmark_tool",
            "SVTYPE",
            "Category",
            "Support_threshold",
            "Ref_count",
            "Call_count",
            "TP_base_est",
            "TP_call_est",
            "FP_est",
            "FN_est",
            "Precision",
            "Recall",
            "F1",
            "Source_file",
        ]
    ]

    df = df.sort_values(
        [
            "Sample",
            "Bootstrap",
            "Caller",
            "SVTYPE",
            "Category",
            "Support_threshold",
        ]
    )

    all_file = (
        base
        / "metrics_evalsvcallers_resampling_by_svtype_threshold.csv"
    )

    df.to_csv(
        all_file,
        index=False,
    )

    # =====================================================================
    # Extract study default:
    #
    # Category A
    # Support threshold = 2
    # =====================================================================

    default_df = df[
        (df["Category"] == DEFAULT_CATEGORY)
        & (
            df["Support_threshold"]
            == DEFAULT_THRESHOLD
        )
    ].copy()

    default_file = (
        base
        / "metrics_evalsvcallers_resampling_default_by_svtype.csv"
    )

    default_df.to_csv(
        default_file,
        index=False,
    )

    # =====================================================================
    # Overall DEL + INS metrics
    # =====================================================================

    overall_rows = []

    group_columns = [
        "Sample",
        "Bootstrap",
        "Caller",
        "Benchmark_tool",
    ]

    for keys, group in default_df.groupby(
        group_columns
    ):

        (
            sample,
            iteration,
            caller,
            tool,
        ) = keys

        ref_sum = group[
            "Ref_count"
        ].sum()

        call_sum = group[
            "Call_count"
        ].sum()

        tp_base_sum = group[
            "TP_base_est"
        ].sum()

        tp_call_sum = group[
            "TP_call_est"
        ].sum()

        fn_sum = group[
            "FN_est"
        ].sum()

        fp_sum = group[
            "FP_est"
        ].sum()

        precision = (
            tp_call_sum / call_sum
            if call_sum > 0
            else np.nan
        )

        recall = (
            tp_base_sum / ref_sum
            if ref_sum > 0
            else np.nan
        )

        if (
            pd.isna(precision)
            or pd.isna(recall)
            or (precision + recall) == 0
        ):

            f1 = np.nan

        else:

            f1 = (
                2
                * precision
                * recall
                / (precision + recall)
            )

        overall_rows.append(
            {
                "Sample": sample,
                "Bootstrap": iteration,
                "Caller": caller,
                "Benchmark_tool": tool,
                "TP_base": tp_base_sum,
                "TP_call": tp_call_sum,
                "FP": fp_sum,
                "FN": fn_sum,
                "Precision": precision,
                "Recall": recall,
                "F1": f1,
                "Base_count": ref_sum,
                "Call_count": call_sum,
                "Source_file": (
                    "EvalSVcallers overall estimated "
                    "from DEL+INS; Category A; "
                    "support threshold 2"
                ),
            }
        )

    overall_df = pd.DataFrame(
        overall_rows
    )

    overall_df = overall_df.sort_values(
        [
            "Sample",
            "Bootstrap",
            "Caller",
        ]
    )

    overall_file = (
        base
        / "metrics_evalsvcallers_resampling_default_overall_estimated.csv"
    )

    overall_df.to_csv(
        overall_file,
        index=False,
    )

    print("Saved:")
    print(all_file)
    print(default_file)
    print(overall_file)
    print()
    print(
        "Overall EvalSVcallers rows:",
        len(overall_df),
    )


if __name__ == "__main__":
    main()