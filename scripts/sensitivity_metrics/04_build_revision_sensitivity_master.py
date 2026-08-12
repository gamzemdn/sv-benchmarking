#!/usr/bin/env python3
"""
Build the final revision parameter-sensitivity tables from the three framework
metric collectors.

Inputs:
  <URDUN_ROOT>/metric_tables/truvari_all_metrics_long.csv
  <URDUN_ROOT>/metric_tables/svbenchmark_all_metrics_long.csv
  <URDUN_ROOT>/metric_tables/evalsvcallers_overall_estimated_long.csv

Configuration metadata:
  <URDUN_ROOT>/configs/truvari_configs.tsv
  <URDUN_ROOT>/configs/svbenchmark_configs.tsv
  <URDUN_ROOT>/configs/evalsvcallers_configs.tsv

Outputs:
  revision_sensitivity_master_long.csv
  revision_sensitivity_parameter_summary.csv
  revision_sensitivity_framework_summary.csv
  revision_sensitivity_validation.txt
"""

from __future__ import annotations

from pathlib import Path
import os

import pandas as pd

PROJECT_ROOT = Path(os.environ.get("URDUN_ROOT", ".")).expanduser().resolve()
TABLE_DIR = PROJECT_ROOT / "metric_tables"
CONFIG_DIR = PROJECT_ROOT / "configs"

MASTER_FILE = TABLE_DIR / "revision_sensitivity_master_long.csv"
PARAMETER_SUMMARY_FILE = TABLE_DIR / "revision_sensitivity_parameter_summary.csv"
FRAMEWORK_SUMMARY_FILE = TABLE_DIR / "revision_sensitivity_framework_summary.csv"
VALIDATION_FILE = TABLE_DIR / "revision_sensitivity_validation.txt"

CALLER_DISPLAY = {
    "manta": "Manta",
    "delly": "Delly",
    "lumpy": "Lumpy",
    "gridss": "GRIDSS",
    "wham": "Wham",
}

FRAMEWORK_SPECS = {
    "Truvari": {
        "metric_file": TABLE_DIR / "truvari_all_metrics_long.csv",
        "config_file": CONFIG_DIR / "truvari_configs.tsv",
        "parameters": ["refdist", "pctsize", "pctseq", "pctovl"],
    },
    "SVbenchmark": {
        "metric_file": TABLE_DIR / "svbenchmark_all_metrics_long.csv",
        "config_file": CONFIG_DIR / "svbenchmark_configs.tsv",
        "parameters": ["maxdist", "normshift", "normsizediff", "normdist"],
    },
    "EvalSVcallers": {
        "metric_file": TABLE_DIR / "evalsvcallers_overall_estimated_long.csv",
        "config_file": CONFIG_DIR / "evalsvcallers_configs.tsv",
        "parameters": ["min_ovl", "min_ins"],
    },
}


def load_config(
    path: Path,
    parameters: list[str],
) -> pd.DataFrame:
    if not path.is_file():
        raise FileNotFoundError(path)

    config = pd.read_csv(path, sep="\t", dtype=str)

    required = {"config_id", "design", "description", *parameters}
    missing = required - set(config.columns)

    if missing:
        raise ValueError(
            f"Missing columns in {path}: {', '.join(sorted(missing))}"
        )

    config["Config_order"] = range(len(config))

    baseline = config.loc[config["config_id"] == "BASELINE"]

    if len(baseline) != 1:
        raise ValueError(
            f"{path}: exactly one BASELINE row is required."
        )

    baseline = baseline.iloc[0]

    parameter_names = []
    parameter_values = []
    baseline_values = []

    for _, row in config.iterrows():
        if row["config_id"] == "BASELINE":
            parameter_names.append("baseline")
            parameter_values.append("")
            baseline_values.append("")
            continue

        changed = [
            parameter
            for parameter in parameters
            if str(row[parameter]) != str(baseline[parameter])
        ]

        if len(changed) != 1:
            parameter_names.append("MULTIPLE_OR_NONE")
            parameter_values.append("")
            baseline_values.append("")
            continue

        parameter = changed[0]

        parameter_names.append(parameter)
        parameter_values.append(row[parameter])
        baseline_values.append(baseline[parameter])

    config["Parameter"] = parameter_names
    config["Parameter_value"] = parameter_values
    config["Baseline_parameter_value"] = baseline_values

    return config


def normalize_caller(value: object) -> str:
    text = str(value).strip()
    return CALLER_DISPLAY.get(text.lower(), text)


def build_framework_table(
    framework: str,
    spec: dict,
) -> pd.DataFrame:
    metric_file = Path(spec["metric_file"])
    config_file = Path(spec["config_file"])
    parameters = list(spec["parameters"])

    if not metric_file.is_file():
        raise FileNotFoundError(metric_file)

    metrics = pd.read_csv(metric_file)
    config = load_config(config_file, parameters)

    required_metrics = {
        "Sample",
        "Caller",
        "Configuration",
        "Precision",
        "Recall",
        "F1",
    }

    missing = required_metrics - set(metrics.columns)

    if missing:
        raise ValueError(
            f"{framework}: missing metric columns "
            f"{', '.join(sorted(missing))}"
        )

    metrics["Caller"] = metrics["Caller"].map(normalize_caller)
    metrics["Framework"] = framework

    config_for_merge = config.rename(
        columns={"config_id": "Configuration"}
    )

    metadata_columns = [
        "Configuration",
        "design",
        "description",
        "Config_order",
        "Parameter",
        "Parameter_value",
        "Baseline_parameter_value",
        *parameters,
    ]

    merged = metrics.merge(
        config_for_merge[metadata_columns],
        on="Configuration",
        how="left",
        validate="many_to_one",
    )

    missing_config = merged["Config_order"].isna()

    if missing_config.any():
        values = sorted(
            merged.loc[missing_config, "Configuration"]
            .astype(str)
            .unique()
        )
        raise ValueError(
            f"{framework}: metric rows contain configurations "
            f"missing from TSV: {values}"
        )

    baseline = merged.loc[
        merged["Configuration"] == "BASELINE",
        [
            "Sample",
            "Caller",
            "Precision",
            "Recall",
            "F1",
        ],
    ].copy()

    if baseline.duplicated(["Sample", "Caller"]).any():
        raise ValueError(
            f"{framework}: duplicate baseline rows detected."
        )

    baseline = baseline.rename(
        columns={
            "Precision": "Baseline_Precision",
            "Recall": "Baseline_Recall",
            "F1": "Baseline_F1",
        }
    )

    merged = merged.merge(
        baseline,
        on=["Sample", "Caller"],
        how="left",
        validate="many_to_one",
    )

    if merged["Baseline_F1"].isna().any():
        raise ValueError(
            f"{framework}: at least one sample/caller lacks BASELINE."
        )

    merged["Delta_Precision"] = (
        merged["Precision"] - merged["Baseline_Precision"]
    )
    merged["Delta_Recall"] = (
        merged["Recall"] - merged["Baseline_Recall"]
    )
    merged["Delta_F1"] = (
        merged["F1"] - merged["Baseline_F1"]
    )
    merged["Abs_Delta_F1"] = merged["Delta_F1"].abs()

    merged = merged.rename(
        columns={
            "design": "Design",
            "description": "Description",
        }
    )

    return merged


def build_parameter_summary(
    master: pd.DataFrame,
) -> pd.DataFrame:
    alternatives = master[
        master["Configuration"] != "BASELINE"
    ].copy()

    rows = []

    for keys, group in alternatives.groupby(
        ["Sample", "Framework", "Caller", "Parameter"],
        dropna=False,
    ):
        sample, framework, caller, parameter = keys

        group = group.sort_values("Config_order")

        min_row = group.loc[group["F1"].idxmin()]
        max_row = group.loc[group["F1"].idxmax()]
        extreme_row = group.loc[group["Abs_Delta_F1"].idxmax()]

        baseline_f1 = float(group["Baseline_F1"].iloc[0])

        values_with_baseline = pd.concat(
            [
                group["F1"],
                pd.Series([baseline_f1]),
            ],
            ignore_index=True,
        )

        rows.append(
            {
                "Sample": sample,
                "Framework": framework,
                "Caller": caller,
                "Parameter": parameter,
                "Baseline_F1": baseline_f1,
                "Min_F1": min_row["F1"],
                "Min_F1_config": min_row["Configuration"],
                "Max_F1": max_row["F1"],
                "Max_F1_config": max_row["Configuration"],
                "F1_range_alternatives_only": (
                    group["F1"].max() - group["F1"].min()
                ),
                "F1_range_including_baseline": (
                    values_with_baseline.max()
                    - values_with_baseline.min()
                ),
                "Max_abs_Delta_F1": extreme_row["Abs_Delta_F1"],
                "Max_abs_Delta_F1_config": (
                    extreme_row["Configuration"]
                ),
                "Signed_Delta_F1_at_max": extreme_row["Delta_F1"],
                "N_alternative_values": len(group),
            }
        )

    return pd.DataFrame(rows)


def build_framework_summary(
    parameter_summary: pd.DataFrame,
) -> pd.DataFrame:
    rows = []

    for framework, group in parameter_summary.groupby("Framework"):
        rows.append(
            {
                "Framework": framework,
                "Mean_parameter_F1_range_including_baseline": (
                    group["F1_range_including_baseline"].mean()
                ),
                "Median_parameter_F1_range_including_baseline": (
                    group["F1_range_including_baseline"].median()
                ),
                "Maximum_parameter_F1_range_including_baseline": (
                    group["F1_range_including_baseline"].max()
                ),
                "Mean_max_abs_Delta_F1": (
                    group["Max_abs_Delta_F1"].mean()
                ),
                "Median_max_abs_Delta_F1": (
                    group["Max_abs_Delta_F1"].median()
                ),
                "Maximum_abs_Delta_F1": (
                    group["Max_abs_Delta_F1"].max()
                ),
                "N_sample_caller_parameter_groups": len(group),
            }
        )

    return pd.DataFrame(rows)


def main() -> None:
    TABLE_DIR.mkdir(parents=True, exist_ok=True)

    framework_tables = []

    for framework, spec in FRAMEWORK_SPECS.items():
        framework_tables.append(
            build_framework_table(framework, spec)
        )

    master = pd.concat(
        framework_tables,
        ignore_index=True,
        sort=False,
    )

    framework_order = {
        "Truvari": 0,
        "SVbenchmark": 1,
        "EvalSVcallers": 2,
    }

    caller_order = {
        "Manta": 0,
        "Delly": 1,
        "Lumpy": 2,
        "GRIDSS": 3,
        "Wham": 4,
    }

    master["_framework_order"] = (
        master["Framework"].map(framework_order)
    )
    master["_caller_order"] = (
        master["Caller"].map(caller_order).fillna(999)
    )

    master = master.sort_values(
        [
            "Sample",
            "_framework_order",
            "_caller_order",
            "Config_order",
        ]
    ).drop(
        columns=[
            "_framework_order",
            "_caller_order",
        ]
    )

    preferred_columns = [
        "Sample",
        "Framework",
        "Caller",
        "Configuration",
        "Design",
        "Description",
        "Parameter",
        "Parameter_value",
        "Baseline_parameter_value",
        "Precision",
        "Recall",
        "F1",
        "Baseline_Precision",
        "Baseline_Recall",
        "Baseline_F1",
        "Delta_Precision",
        "Delta_Recall",
        "Delta_F1",
        "Abs_Delta_F1",
        "Config_order",
    ]

    remaining_columns = [
        column
        for column in master.columns
        if column not in preferred_columns
    ]

    master = master[
        preferred_columns + remaining_columns
    ]

    master.to_csv(
        MASTER_FILE,
        index=False,
    )

    parameter_summary = build_parameter_summary(master)
    parameter_summary.to_csv(
        PARAMETER_SUMMARY_FILE,
        index=False,
    )

    framework_summary = build_framework_summary(
        parameter_summary
    )
    framework_summary.to_csv(
        FRAMEWORK_SUMMARY_FILE,
        index=False,
    )

    expected_counts = {
        "Truvari": 170,
        "SVbenchmark": 170,
        "EvalSVcallers": 90,
    }

    validation_lines = [
        "Revision parameter-sensitivity validation",
        "========================================",
        "",
    ]

    all_ok = True

    for framework, expected in expected_counts.items():
        observed = int(
            (master["Framework"] == framework).sum()
        )

        status = "OK" if observed == expected else "MISMATCH"

        if observed != expected:
            all_ok = False

        validation_lines.append(
            f"{framework}: observed={observed}, "
            f"expected={expected} [{status}]"
        )

    validation_lines.append("")

    total_expected = sum(expected_counts.values())
    total_observed = len(master)

    validation_lines.append(
        f"Total: observed={total_observed}, "
        f"expected={total_expected}"
    )

    bad_ofat = master[
        (master["Configuration"] != "BASELINE")
        & (master["Parameter"] == "MULTIPLE_OR_NONE")
    ]

    validation_lines.append(
        "OFAT rows with multiple/no changed parameter: "
        f"{len(bad_ofat)}"
    )

    duplicate_rows = master.duplicated(
        [
            "Sample",
            "Framework",
            "Caller",
            "Configuration",
        ]
    ).sum()

    validation_lines.append(
        f"Duplicate sample/framework/caller/config rows: "
        f"{int(duplicate_rows)}"
    )

    overall_ok = (
        all_ok
        and total_observed == total_expected
        and len(bad_ofat) == 0
        and duplicate_rows == 0
    )

    validation_lines.append(
        f"Overall status={'OK' if overall_ok else 'CHECK REQUIRED'}"
    )

    VALIDATION_FILE.write_text(
        "\n".join(validation_lines) + "\n",
        encoding="utf-8",
    )

    print(f"Master rows       : {len(master)}")
    print(f"Master CSV        : {MASTER_FILE}")
    print(f"Parameter summary : {PARAMETER_SUMMARY_FILE}")
    print(f"Framework summary : {FRAMEWORK_SUMMARY_FILE}")
    print(f"Validation report : {VALIDATION_FILE}")
    print()
    print("\n".join(validation_lines))


if __name__ == "__main__":
    main()
