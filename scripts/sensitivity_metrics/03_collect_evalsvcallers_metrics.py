#!/usr/bin/env python3
"""
Collect EvalSVcallers revision metrics.

This preserves the study-specific aggregation logic:
  * Category A
  * support threshold = 2
  * DEL + INS only
  * overall precision/recall obtained from weighted estimated counts
  * overall F1 calculated from those overall precision/recall values

EvalSVcallers reports precision and recall rounded to one decimal place.
Therefore TP/FP/FN values reconstructed from those percentages are estimates.

Expected structure:
  <URDUN_ROOT>/outputs/<SAMPLE>/evalsvcallers/
      <CALLER>/<CONFIGURATION>/caller_overlap.vcf

Configuration order is taken from:
  <URDUN_ROOT>/configs/evalsvcallers_configs.tsv
"""

from __future__ import annotations

import csv
import re
import sys
from pathlib import Path
import os

import numpy as np
import pandas as pd

PROJECT_ROOT = Path(os.environ.get("URDUN_ROOT", ".")).expanduser().resolve()
OUTPUT_ROOT = PROJECT_ROOT / "outputs"
TABLE_DIR = PROJECT_ROOT / "metric_tables"
CONFIG_FILE = PROJECT_ROOT / "configs" / "evalsvcallers_configs.tsv"

DEFAULT_THRESHOLD = 2
DEFAULT_CATEGORY = "A"
INCLUDED_SVTYPES = ("DEL", "INS")

ALL_ROWS_FILE = TABLE_DIR / "evalsvcallers_all_by_svtype_threshold.csv"
DEFAULT_ROWS_FILE = TABLE_DIR / "evalsvcallers_A_threshold2_by_svtype.csv"
OVERALL_LONG_FILE = TABLE_DIR / "evalsvcallers_overall_estimated_long.csv"
OVERALL_WIDE_FILE = TABLE_DIR / "evalsvcallers_overall_estimated_wide.csv"
WARNING_FILE = TABLE_DIR / "evalsvcallers_metric_collection_warnings.txt"

CALLER_ORDER = {
    "manta": 0,
    "delly": 1,
    "lumpy": 2,
    "gridss": 3,
    "wham": 4,
}


def read_config_order() -> tuple[list[str], dict[str, int]]:
    if not CONFIG_FILE.is_file():
        raise FileNotFoundError(f"Configuration file not found: {CONFIG_FILE}")

    with CONFIG_FILE.open("r", encoding="utf-8-sig", newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))

    if not rows or "config_id" not in rows[0]:
        raise ValueError(f"Invalid configuration TSV: {CONFIG_FILE}")

    config_ids = [str(row["config_id"]).strip() for row in rows]
    return config_ids, {config_id: i for i, config_id in enumerate(config_ids)}


def safe_float(value):
    try:
        number = float(value)
    except (TypeError, ValueError):
        return np.nan

    if not np.isfinite(number):
        return np.nan

    return number


def safe_f1(precision, recall):
    if pd.isna(precision) or pd.isna(recall):
        return np.nan

    denominator = precision + recall

    if denominator == 0:
        return 0.0

    return 2.0 * precision * recall / denominator


def parse_eval_file(path: Path):
    text = path.read_text(encoding="utf-8", errors="replace")
    lines = text.splitlines()

    ref_counts = {}

    for line in lines:
        match = re.match(
            r"^Ref-(DEL|INS|DUP|INV):\s*(\d+)",
            line.strip(),
        )
        if match:
            ref_counts[match.group(1)] = int(match.group(2))

    current_svtype = None
    thresholds = []
    parsed = {}

    i = 0

    while i < len(lines):
        stripped = lines[i].strip()

        svtype_match = re.match(
            r"^##\s*(DEL|INS|DUP|INV)\s*##",
            stripped,
        )

        if svtype_match:
            current_svtype = svtype_match.group(1)
            thresholds = []
            i += 1
            continue

        if "<Number of supporting reads>" in stripped:
            if i + 1 < len(lines):
                thresholds = [
                    int(token)
                    for token in lines[i + 1].strip().split()
                    if token.isdigit()
                ]

            i += 2
            continue

        row_match = re.match(
            r"^(Call|Recall|Precis)\s+\(([^)]+)\)\s+(.*)$",
            stripped,
        )

        if row_match and current_svtype and thresholds:
            metric = row_match.group(1)
            category = row_match.group(2).strip()
            values = row_match.group(3).strip().split()

            for threshold, value in zip(thresholds, values):
                key = (current_svtype, category, threshold)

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
                    numeric = safe_float(value)
                    if not pd.isna(numeric):
                        parsed[key]["Call_count"] = int(numeric)

                elif metric == "Recall":
                    numeric = safe_float(value)
                    if not pd.isna(numeric):
                        parsed[key]["Recall"] = numeric / 100.0

                elif metric == "Precis":
                    numeric = safe_float(value)
                    if not pd.isna(numeric):
                        parsed[key]["Precision"] = numeric / 100.0

        i += 1

    output_rows = []

    for item in parsed.values():
        precision = item["Precision"]
        recall = item["Recall"]

        item["F1"] = safe_f1(precision, recall)

        ref_count = item["Ref_count"]
        call_count = item["Call_count"]

        if not pd.isna(ref_count) and not pd.isna(recall):
            tp_base_est = ref_count * recall
            fn_est = ref_count - tp_base_est
        else:
            tp_base_est = np.nan
            fn_est = np.nan

        if not pd.isna(call_count) and not pd.isna(precision):
            tp_call_est = call_count * precision
            fp_est = call_count - tp_call_est
        else:
            tp_call_est = np.nan
            fp_est = np.nan

        item["TP_base_est"] = tp_base_est
        item["TP_call_est"] = tp_call_est
        item["FN_est"] = fn_est
        item["FP_est"] = fp_est

        output_rows.append(item)

    return output_rows


def find_report_files():
    report_files = []

    for path in OUTPUT_ROOT.rglob("caller_overlap.vcf"):
        try:
            parts = path.relative_to(OUTPUT_ROOT).parts
        except ValueError:
            continue

        if len(parts) >= 5 and parts[1] == "evalsvcallers":
            report_files.append(path)

    return sorted(report_files)


def collect_all_rows(config_rank: dict[str, int]):
    rows = []
    warnings = []

    for file in find_report_files():
        parts = file.relative_to(OUTPUT_ROOT).parts

        sample = parts[0]
        caller = parts[2]
        configuration = parts[3]

        if configuration not in config_rank:
            warnings.append(
                f"Configuration absent from {CONFIG_FILE.name}: "
                f"{configuration} ({file})"
            )

        parsed_rows = parse_eval_file(file)

        if not parsed_rows:
            warnings.append(f"No metrics parsed: {file}")
            continue

        for row in parsed_rows:
            row.update(
                {
                    "Sample": sample,
                    "Caller": caller,
                    "Configuration": configuration,
                    "Benchmark_tool": "EvalSVcallers",
                    "Source_file": str(file),
                }
            )
            rows.append(row)

    return rows, warnings


def make_overall_table(default_df: pd.DataFrame):
    """
    Combine DEL and INS using estimated counts.

    Precision = sum(TP_call_est) / sum(Call_count)
    Recall    = sum(TP_base_est) / sum(Ref_count)
    F1        = harmonic mean(overall Precision, overall Recall)
    """
    overall_rows = []
    warnings = []

    group_columns = [
        "Sample",
        "Caller",
        "Configuration",
        "Benchmark_tool",
    ]

    for keys, group in default_df.groupby(group_columns, dropna=False):
        sample, caller, configuration, tool = keys

        available_svtypes = set(group["SVTYPE"].dropna())
        missing_svtypes = set(INCLUDED_SVTYPES) - available_svtypes

        if missing_svtypes:
            warnings.append(
                f"Missing {','.join(sorted(missing_svtypes))}: "
                f"{sample}/{caller}/{configuration}"
            )

        group = group[group["SVTYPE"].isin(INCLUDED_SVTYPES)].copy()

        ref_sum = group["Ref_count"].sum(min_count=1)
        call_sum = group["Call_count"].sum(min_count=1)
        tp_base_sum = group["TP_base_est"].sum(min_count=1)
        tp_call_sum = group["TP_call_est"].sum(min_count=1)
        fn_sum = group["FN_est"].sum(min_count=1)
        fp_sum = group["FP_est"].sum(min_count=1)

        precision = (
            tp_call_sum / call_sum
            if not pd.isna(call_sum) and call_sum > 0
            else 0.0
        )

        recall = (
            tp_base_sum / ref_sum
            if not pd.isna(ref_sum) and ref_sum > 0
            else 0.0
        )

        f1 = safe_f1(precision, recall)

        overall_rows.append(
            {
                "Sample": sample,
                "Caller": caller,
                "Configuration": configuration,
                "Benchmark_tool": tool,
                "Precision": precision,
                "Recall": recall,
                "F1": f1,
                "TP_base_est": tp_base_sum,
                "TP_call_est": tp_call_sum,
                "FP_est": fp_sum,
                "FN_est": fn_sum,
                "Base_count": ref_sum,
                "Call_count": call_sum,
                "Included_SVTYPES": "DEL+INS",
                "Category": DEFAULT_CATEGORY,
                "Support_threshold": DEFAULT_THRESHOLD,
                "Count_note": (
                    "Weighted DEL+INS aggregation from EvalSVcallers "
                    "percentages rounded to one decimal place; "
                    "estimated counts kept fractional"
                ),
            }
        )

    return pd.DataFrame(overall_rows), warnings


def make_wide_table(
    overall_df: pd.DataFrame,
    config_ids: list[str],
) -> pd.DataFrame:
    if overall_df.empty:
        return pd.DataFrame()

    grouped = {}

    for _, row in overall_df.iterrows():
        key = (str(row["Sample"]), str(row["Caller"]))

        if key not in grouped:
            grouped[key] = {
                "Sample": row["Sample"],
                "Caller": row["Caller"],
            }

        configuration = str(row["Configuration"])

        for metric in ("Precision", "Recall", "F1"):
            grouped[key][f"{configuration}_{metric}"] = row[metric]

    headers = ["Sample", "Caller"]

    present_configs = set(overall_df["Configuration"].astype(str))
    for configuration in config_ids:
        if configuration in present_configs:
            headers.extend(
                [
                    f"{configuration}_Precision",
                    f"{configuration}_Recall",
                    f"{configuration}_F1",
                ]
            )

    rows = sorted(
        grouped.values(),
        key=lambda row: (
            str(row["Sample"]).lower(),
            CALLER_ORDER.get(str(row["Caller"]).lower(), 999),
            str(row["Caller"]).lower(),
        ),
    )

    return pd.DataFrame(rows).reindex(columns=headers)


def main():
    if not OUTPUT_ROOT.is_dir():
        raise RuntimeError(f"Output directory not found: {OUTPUT_ROOT}")

    config_ids, config_rank = read_config_order()
    TABLE_DIR.mkdir(parents=True, exist_ok=True)

    rows, warnings = collect_all_rows(config_rank)
    all_df = pd.DataFrame(rows)

    if all_df.empty:
        raise RuntimeError(
            "No EvalSVcallers metrics were parsed under:\n"
            f"{OUTPUT_ROOT}"
        )

    all_df["_Caller_order"] = (
        all_df["Caller"].str.lower().map(CALLER_ORDER).fillna(999)
    )
    all_df["_Configuration_order"] = (
        all_df["Configuration"].map(config_rank).fillna(999999)
    )

    all_df = all_df.sort_values(
        [
            "Sample",
            "_Caller_order",
            "_Configuration_order",
            "SVTYPE",
            "Category",
            "Support_threshold",
        ]
    ).drop(
        columns=["_Caller_order", "_Configuration_order"]
    )

    all_df.to_csv(ALL_ROWS_FILE, index=False)

    default_df = all_df[
        (all_df["Category"] == DEFAULT_CATEGORY)
        & (all_df["Support_threshold"] == DEFAULT_THRESHOLD)
        & (all_df["SVTYPE"].isin(INCLUDED_SVTYPES))
    ].copy()

    default_df.to_csv(DEFAULT_ROWS_FILE, index=False)

    overall_df, overall_warnings = make_overall_table(default_df)
    warnings.extend(overall_warnings)

    if overall_df.empty:
        raise RuntimeError(
            "No Category A / threshold 2 DEL+INS rows were found."
        )

    overall_df["_Caller_order"] = (
        overall_df["Caller"].str.lower().map(CALLER_ORDER).fillna(999)
    )
    overall_df["_Configuration_order"] = (
        overall_df["Configuration"].map(config_rank).fillna(999999)
    )

    overall_df = overall_df.sort_values(
        [
            "Sample",
            "_Caller_order",
            "_Configuration_order",
        ]
    ).drop(
        columns=["_Caller_order", "_Configuration_order"]
    )

    overall_df.to_csv(OVERALL_LONG_FILE, index=False)

    wide_df = make_wide_table(overall_df, config_ids)
    wide_df.to_csv(OVERALL_WIDE_FILE, index=False)

    if warnings:
        WARNING_FILE.write_text(
            "\n".join(dict.fromkeys(warnings)) + "\n",
            encoding="utf-8",
        )

    print(f"Report files parsed      : {len(find_report_files())}")
    print("Expected revision reports: 90")
    print(f"Overall result count     : {len(overall_df)}")
    print("Expected overall count   : 90")
    print()
    print(f"Overall long CSV         : {OVERALL_LONG_FILE}")
    print(f"Overall wide CSV         : {OVERALL_WIDE_FILE}")

    if warnings:
        print(f"Warnings                 : {len(dict.fromkeys(warnings))}")
        print(f"Warning file             : {WARNING_FILE}")


if __name__ == "__main__":
    main()
