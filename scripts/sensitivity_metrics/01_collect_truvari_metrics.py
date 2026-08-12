#!/usr/bin/env python3
"""
Collect Truvari revision metrics from every summary.txt file.

Expected structure:
  <URDUN_ROOT>/outputs/<SAMPLE>/truvari/<CALLER>/<CONFIGURATION>/summary.txt

Configuration order is taken from:
  <URDUN_ROOT>/configs/truvari_configs.tsv

Outputs:
  <URDUN_ROOT>/metric_tables/truvari_all_metrics_long.csv
  <URDUN_ROOT>/metric_tables/truvari_all_metrics_wide.csv
"""

from __future__ import annotations

import csv
import json
import math
import sys
from pathlib import Path
import os
from typing import Any

PROJECT_ROOT = Path(os.environ.get("URDUN_ROOT", ".")).expanduser().resolve()
OUTPUT_ROOT = PROJECT_ROOT / "outputs"
TABLE_DIR = PROJECT_ROOT / "metric_tables"
CONFIG_FILE = PROJECT_ROOT / "configs" / "truvari_configs.tsv"

LONG_OUTPUT = TABLE_DIR / "truvari_all_metrics_long.csv"
WIDE_OUTPUT = TABLE_DIR / "truvari_all_metrics_wide.csv"
WARNING_OUTPUT = TABLE_DIR / "truvari_metric_collection_warnings.txt"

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


def read_metric(data: dict[str, Any], key: str) -> float | int | str:
    value = data.get(key)

    if value is None:
        return ""

    try:
        number = float(value)
    except (TypeError, ValueError):
        return ""

    if not math.isfinite(number):
        return 0.0

    if isinstance(value, int):
        return int(number)

    return number


def collect_rows(config_rank: dict[str, int]) -> tuple[list[dict[str, Any]], list[str]]:
    rows: list[dict[str, Any]] = []
    warnings: list[str] = []

    for summary_file in sorted(OUTPUT_ROOT.rglob("summary.txt")):
        parts = summary_file.relative_to(OUTPUT_ROOT).parts

        # SAMPLE/truvari/CALLER/CONFIGURATION/summary.txt
        if len(parts) < 5 or parts[1] != "truvari":
            continue

        sample = parts[0]
        caller = parts[2]
        configuration = parts[3]

        if configuration not in config_rank:
            warnings.append(
                f"Configuration absent from {CONFIG_FILE.name}: "
                f"{configuration} ({summary_file})"
            )

        try:
            with summary_file.open("r", encoding="utf-8") as handle:
                data = json.load(handle)
        except (OSError, json.JSONDecodeError) as exc:
            warnings.append(f"Could not read {summary_file}: {exc}")
            continue

        precision = read_metric(data, "precision")
        recall = read_metric(data, "recall")
        f1 = read_metric(data, "f1")

        for metric_name, metric_value in (
            ("Precision", precision),
            ("Recall", recall),
            ("F1", f1),
        ):
            if metric_value != "" and not 0 <= float(metric_value) <= 1:
                warnings.append(
                    f"{metric_name} outside 0-1 range "
                    f"({metric_value}): {summary_file}"
                )

        rows.append(
            {
                "Sample": sample,
                "Caller": caller,
                "Configuration": configuration,
                "Precision": precision,
                "Recall": recall,
                "F1": f1,
                "TP_base": read_metric(data, "TP-base"),
                "TP_call": read_metric(data, "TP-call"),
                "FP": read_metric(data, "FP"),
                "FN": read_metric(data, "FN"),
                "Base_count": read_metric(data, "base cnt"),
                "Call_count": read_metric(data, "call cnt"),
                "Summary_file": str(summary_file),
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
        "TP_base",
        "TP_call",
        "FP",
        "FN",
        "Base_count",
        "Call_count",
        "Summary_file",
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
            f"ERROR: No Truvari summary.txt files found under {OUTPUT_ROOT}",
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
