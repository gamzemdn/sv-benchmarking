#!/usr/bin/env python3
"""
Collect SVbenchmark revision metrics from benchmark.report files.

Expected structure:
  <URDUN_ROOT>/outputs/<SAMPLE>/svbenchmark/<CALLER>/<CONFIGURATION>/benchmark.report

Configuration order is taken from:
  <URDUN_ROOT>/configs/svbenchmark_configs.tsv

Outputs:
  <URDUN_ROOT>/metric_tables/svbenchmark_all_metrics_long.csv
  <URDUN_ROOT>/metric_tables/svbenchmark_all_metrics_wide.csv
"""

from __future__ import annotations

import csv
import math
import re
import sys
from pathlib import Path
import os
from typing import Any

PROJECT_ROOT = Path(os.environ.get("URDUN_ROOT", ".")).expanduser().resolve()
OUTPUT_ROOT = PROJECT_ROOT / "outputs"
TABLE_DIR = PROJECT_ROOT / "metric_tables"
CONFIG_FILE = PROJECT_ROOT / "configs" / "svbenchmark_configs.tsv"

LONG_OUTPUT = TABLE_DIR / "svbenchmark_all_metrics_long.csv"
WIDE_OUTPUT = TABLE_DIR / "svbenchmark_all_metrics_wide.csv"
WARNING_OUTPUT = TABLE_DIR / "svbenchmark_metric_collection_warnings.txt"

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


def caller_sort_key(name: str) -> tuple[int, str]:
    lower = str(name).lower()
    return CALLER_ORDER.get(lower, 999), lower


def safe_float(value: str | float | int | None) -> float | str:
    if value is None:
        return ""

    try:
        number = float(value)
    except (TypeError, ValueError):
        return ""

    if not math.isfinite(number):
        return 0.0

    return number


def extract_int(text: str, pattern: str) -> int | str:
    match = re.search(pattern, text, flags=re.IGNORECASE | re.MULTILINE)
    if not match:
        return ""
    return int(match.group(1))


def extract_percentage(text: str, pattern: str) -> float | str:
    match = re.search(pattern, text, flags=re.IGNORECASE | re.MULTILINE)
    if not match:
        return ""

    value = safe_float(match.group(1))
    if value == "":
        return ""

    return float(value) / 100.0


def extract_f1(text: str) -> float | str:
    match = re.search(
        r"^\s*F1\s*\([^:\n]*\)\s*:\s*"
        r"([+-]?(?:\d+(?:\.\d*)?|\.\d+|nan|inf|-inf))",
        text,
        flags=re.IGNORECASE | re.MULTILINE,
    )

    if not match:
        match = re.search(
            r"^\s*F1\b.*?:\s*"
            r"([+-]?(?:\d+(?:\.\d*)?|\.\d+|nan|inf|-inf))",
            text,
            flags=re.IGNORECASE | re.MULTILINE,
        )

    if not match:
        return ""

    return safe_float(match.group(1))


def calculate_f1(precision: Any, recall: Any) -> float | str:
    if precision == "" or recall == "":
        return ""

    precision = float(precision)
    recall = float(recall)

    if precision + recall == 0:
        return 0.0

    return 2.0 * precision * recall / (precision + recall)


def parse_report(report_file: Path) -> dict[str, Any]:
    text = report_file.read_text(encoding="utf-8", errors="replace")

    dtp = extract_int(
        text,
        r"Number\s+of\s+detected\s+true\s+variants\s*\(DTP\)\s*:\s*(\d+)",
    )
    fn = extract_int(
        text,
        r"Number\s+of\s+undetected\s+true\s+variants\s*\(FN\)\s*:\s*(\d+)",
    )
    ptp = extract_int(
        text,
        r"Number\s+of\s+predictions\s+that\s+are\s+true\s*\(PTP\)\s*:\s*(\d+)",
    )
    fp = extract_int(
        text,
        r"Number\s+of\s+false\s+positives\s*\(FP\)\s*:\s*(\d+)",
    )

    recall = extract_percentage(
        text,
        r"Recall\s*\(DTP/\(DTP\+FN\)\)\s*:\s*"
        r"([+-]?(?:\d+(?:\.\d*)?|\.\d+))\s*%",
    )
    precision = extract_percentage(
        text,
        r"Precision\s*\(PTP/\(PTP\+FP\)\)\s*:\s*"
        r"([+-]?(?:\d+(?:\.\d*)?|\.\d+))\s*%",
    )
    reported_f1 = extract_f1(text)

    if reported_f1 == "":
        f1 = calculate_f1(precision, recall)
        f1_source = "recalculated_from_rounded_precision_recall"
    else:
        f1 = reported_f1
        f1_source = "benchmark.report"

    return {
        "Precision": precision,
        "Recall": recall,
        "F1": f1,
        "DTP": dtp,
        "FN": fn,
        "PTP": ptp,
        "FP": fp,
        "F1_source": f1_source,
    }


def collect_rows(config_rank: dict[str, int]) -> tuple[list[dict[str, Any]], list[str]]:
    rows: list[dict[str, Any]] = []
    warnings: list[str] = []

    for report_file in sorted(OUTPUT_ROOT.rglob("benchmark.report")):
        parts = report_file.relative_to(OUTPUT_ROOT).parts

        # SAMPLE/svbenchmark/CALLER/CONFIGURATION/benchmark.report
        if len(parts) < 5 or parts[1] != "svbenchmark":
            continue

        sample = parts[0]
        caller = parts[2]
        configuration = parts[3]

        if configuration not in config_rank:
            warnings.append(
                f"Configuration absent from {CONFIG_FILE.name}: "
                f"{configuration} ({report_file})"
            )

        try:
            metrics = parse_report(report_file)
        except OSError as exc:
            warnings.append(f"Could not read {report_file}: {exc}")
            continue

        for metric_name in ("Precision", "Recall", "F1"):
            metric_value = metrics[metric_name]

            if metric_value == "":
                warnings.append(f"Missing {metric_name}: {report_file}")
            elif not 0 <= float(metric_value) <= 1:
                warnings.append(
                    f"{metric_name} outside 0-1 range "
                    f"({metric_value}): {report_file}"
                )

        rows.append(
            {
                "Sample": sample,
                "Caller": caller,
                "Configuration": configuration,
                **metrics,
                "Report_file": str(report_file),
            }
        )

    rows.sort(
        key=lambda row: (
            str(row["Sample"]).lower(),
            caller_sort_key(str(row["Caller"])),
            config_rank.get(str(row["Configuration"]), 999999),
            str(row["Configuration"]).lower(),
        )
    )

    return rows, warnings


def write_long_csv(rows: list[dict[str, Any]]) -> None:
    headers = [
        "Sample",
        "Caller",
        "Configuration",
        "Precision",
        "Recall",
        "F1",
        "DTP",
        "FN",
        "PTP",
        "FP",
        "F1_source",
        "Report_file",
    ]

    with LONG_OUTPUT.open("w", encoding="utf-8-sig", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=headers)
        writer.writeheader()
        writer.writerows(rows)


def write_wide_csv(rows: list[dict[str, Any]], config_ids: list[str]) -> None:
    grouped: dict[tuple[str, str], dict[str, Any]] = {}

    for row in rows:
        key = (str(row["Sample"]), str(row["Caller"]))

        if key not in grouped:
            grouped[key] = {
                "Sample": row["Sample"],
                "Caller": row["Caller"],
            }

        config = str(row["Configuration"])
        grouped[key][f"{config}_Precision"] = row["Precision"]
        grouped[key][f"{config}_Recall"] = row["Recall"]
        grouped[key][f"{config}_F1"] = row["F1"]

    headers = ["Sample", "Caller"]

    present_configs = {str(row["Configuration"]) for row in rows}
    for config in config_ids:
        if config in present_configs:
            headers.extend(
                [
                    f"{config}_Precision",
                    f"{config}_Recall",
                    f"{config}_F1",
                ]
            )

    wide_rows = sorted(
        grouped.values(),
        key=lambda row: (
            str(row["Sample"]).lower(),
            caller_sort_key(str(row["Caller"])),
        ),
    )

    with WIDE_OUTPUT.open("w", encoding="utf-8-sig", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=headers,
            extrasaction="ignore",
        )
        writer.writeheader()
        writer.writerows(wide_rows)


def main() -> int:
    if not OUTPUT_ROOT.is_dir():
        print(f"ERROR: Directory not found: {OUTPUT_ROOT}", file=sys.stderr)
        return 1

    config_ids, config_rank = read_config_order()
    TABLE_DIR.mkdir(parents=True, exist_ok=True)

    rows, warnings = collect_rows(config_rank)

    if not rows:
        print(
            f"ERROR: No SVbenchmark benchmark.report files found under {OUTPUT_ROOT}",
            file=sys.stderr,
        )
        return 2

    write_long_csv(rows)
    write_wide_csv(rows, config_ids)

    if warnings:
        WARNING_OUTPUT.write_text(
            "\n".join(dict.fromkeys(warnings)) + "\n",
            encoding="utf-8",
        )

    print(f"Collected result count : {len(rows)}")
    print("Expected revision count: 170")
    print(f"Long-format CSV        : {LONG_OUTPUT}")
    print(f"Wide-format CSV        : {WIDE_OUTPUT}")

    if warnings:
        print(f"Warnings               : {len(dict.fromkeys(warnings))}")
        print(f"Warning file           : {WARNING_OUTPUT}")

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
