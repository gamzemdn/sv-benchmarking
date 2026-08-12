#!/usr/bin/env python3
"""
Cross-framework variant-level characterization.

This script characterizes the existing unified query-variant universes used in
the manuscript. It does NOT reproduce any framework's internal matching.
Instead, for each query variant it:

  1. Retains the framework-specific TP/FP/NONE labels already present in the
     unified universe.
  2. Counts how many of the three frameworks label the query as TP.
  3. Assigns one agreement group:
         ALL_TP  = TP in all three frameworks
         TWO_TP  = TP in exactly two frameworks
         ONE_TP  = TP in exactly one framework
         NO_TP   = TP in no framework
  4. Finds the nearest truth variant of the same SVTYPE on the same chromosome
     by absolute start-position distance.
  5. Calculates descriptive query-vs-nearest-truth characteristics:
         - breakpoint displacement
         - absolute size difference
         - size ratio = min(size_q, size_t) / max(size_q, size_t)
         - reciprocal overlap for DEL
  6. Produces group summaries, exact framework-status pattern counts, size-bin
     counts, and QC tables.

Important
---------
The nearest same-type truth variant is used ONLY for descriptive
characterization. It is not assumed to be the match selected internally by any
benchmarking framework.

Expected unified-universe input columns
---------------------------------------
CHROM
POS
SVTYPE
SVLEN
Truvari_status
SVBenchmark_status
EvalSVCallers_status

Default input layout
--------------------
<root>/unified_universe/
    HG002/
        manta_merged_variant_table.csv
        delly_merged_variant_table.csv
        lumpy_merged_variant_table.csv
        gridss_merged_variant_table.csv
        wham_merged_variant_table.csv
    NA12878/
        ...

Truth VCFs are read from:
<root>/inputs/<sample>/truth/truth.vcf
or, if absent:
<root>/inputs/<sample>/truth/truth.vcf.gz

Default outputs
---------------
<root>/cross_framework_characterization/
    variant_characteristics_nearest_truth.csv
    agreement_group_summary.csv
    agreement_group_size_counts.csv
    exact_status_pattern_counts.csv
    variant_characterization_QC.csv
    variant_characterization_validation.txt
"""

from __future__ import annotations

import argparse
import gzip
from bisect import bisect_left
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd


SAMPLES = ["HG002", "NA12878"]
CALLERS = ["manta", "delly", "lumpy", "gridss", "wham"]

CALLER_DISPLAY = {
    "manta": "Manta",
    "delly": "Delly",
    "lumpy": "Lumpy",
    "gridss": "GRIDSS",
    "wham": "Wham",
}

STATUS_COLUMNS = [
    "Truvari_status",
    "SVBenchmark_status",
    "EvalSVCallers_status",
]

ALLOWED_STATUS = {"TP", "FP", "NONE"}

SIZE_BIN_ORDER = [
    "50–99 bp",
    "100–499 bp",
    "500–999 bp",
    "1–9.9 kb",
    "≥10 kb",
]


def open_text(path: Path):
    if str(path).endswith(".gz"):
        return gzip.open(path, "rt", errors="replace")
    return open(path, "r", errors="replace")


def parse_info(text: str) -> dict[str, str | bool]:
    result: dict[str, str | bool] = {}

    for item in str(text).split(";"):
        if not item:
            continue

        if "=" in item:
            key, value = item.split("=", 1)
            result[key] = value
        else:
            result[item] = True

    return result


def parse_svlen(
    info: dict[str, str | bool],
    pos: int | None = None,
    ref: str | None = None,
    alt: str | None = None,
) -> int:
    if "SVLEN" in info:
        try:
            raw = str(info["SVLEN"]).split(",")[0]
            return abs(int(float(raw)))
        except Exception:
            pass

    if "END" in info and pos is not None:
        try:
            return abs(int(float(str(info["END"]))) - int(pos))
        except Exception:
            pass

    if ref is not None and alt is not None:
        if (
            "[" not in alt
            and "]" not in alt
            and not alt.startswith("<")
            and "," not in alt
        ):
            try:
                return abs(len(alt) - len(ref))
            except Exception:
                pass

    return 0


def size_ratio(a: int, b: int) -> float:
    a = abs(int(a))
    b = abs(int(b))

    if a <= 0 or b <= 0:
        return np.nan

    return min(a, b) / max(a, b)


def reciprocal_overlap(
    a_start: int,
    a_size: int,
    b_start: int,
    b_size: int,
) -> float:
    a_start = int(a_start)
    b_start = int(b_start)
    a_size = abs(int(a_size))
    b_size = abs(int(b_size))

    if a_size <= 0 or b_size <= 0:
        return np.nan

    a_end = a_start + a_size
    b_end = b_start + b_size

    overlap = max(
        0,
        min(a_end, b_end) - max(a_start, b_start),
    )

    return min(
        overlap / a_size,
        overlap / b_size,
    )


def size_bin(size: int) -> str:
    size = abs(int(size))

    if 50 <= size <= 99:
        return "50–99 bp"
    if 100 <= size <= 499:
        return "100–499 bp"
    if 500 <= size <= 999:
        return "500–999 bp"
    if 1000 <= size <= 9999:
        return "1–9.9 kb"
    if size >= 10000:
        return "≥10 kb"

    return "<50 bp"


def agreement_group(statuses: list[str]) -> tuple[str, int]:
    n_tp = sum(status == "TP" for status in statuses)

    if n_tp == 3:
        return "ALL_TP", n_tp
    if n_tp == 2:
        return "TWO_TP", n_tp
    if n_tp == 1:
        return "ONE_TP", n_tp

    return "NO_TP", n_tp


def resolve_truth_vcf(root: Path, sample: str) -> Path:
    candidates = [
        root / "inputs" / sample / "truth" / "truth.vcf",
        root / "inputs" / sample / "truth" / "truth.vcf.gz",
    ]

    for candidate in candidates:
        if candidate.is_file():
            return candidate

    raise FileNotFoundError(
        f"Truth VCF not found for {sample}. Tried: "
        + ", ".join(str(x) for x in candidates)
    )


def load_truth(path: Path):
    grouped: dict[tuple[str, str], list[dict]] = defaultdict(list)

    with open_text(path) as handle:
        order = 0

        for line in handle:
            if not line.strip() or line.startswith("#"):
                continue

            fields = line.rstrip("\n").split("\t")
            if len(fields) < 8:
                continue

            chrom = str(fields[0])
            pos = int(fields[1])
            ref = fields[3]
            alt = fields[4]

            info = parse_info(fields[7])

            svtype = str(
                info.get(
                    "SVTYPE",
                    alt[1:-1]
                    if alt.startswith("<") and alt.endswith(">")
                    else "",
                )
            ).upper()

            if svtype not in {"DEL", "INS"}:
                continue

            svlen = parse_svlen(
                info,
                pos=pos,
                ref=ref,
                alt=alt,
            )

            if svlen < 50:
                continue

            grouped[(chrom, svtype)].append(
                {
                    "CHROM": chrom,
                    "POS": pos,
                    "SVTYPE": svtype,
                    "SVLEN": svlen,
                    "_order": order,
                }
            )

            order += 1

    starts: dict[tuple[str, str], list[int]] = {}

    for key in grouped:
        grouped[key].sort(
            key=lambda row: (
                int(row["POS"]),
                int(row["_order"]),
            )
        )

        starts[key] = [
            int(row["POS"])
            for row in grouped[key]
        ]

    return grouped, starts


def nearest_same_type_truth(
    chrom: str,
    pos: int,
    svtype: str,
    truth_by_key,
    starts_by_key,
):
    key = (str(chrom), str(svtype))

    records = truth_by_key.get(key, [])
    starts = starts_by_key.get(key, [])

    if not records:
        return None

    idx = bisect_left(starts, int(pos))

    candidate_indices = []

    if idx < len(records):
        candidate_indices.append(idx)

    if idx > 0:
        candidate_indices.append(idx - 1)

    candidate_positions = {
        starts[i]
        for i in candidate_indices
    }

    candidates = [
        row
        for row in records
        if int(row["POS"]) in candidate_positions
    ]

    if not candidates:
        return None

    return min(
        candidates,
        key=lambda row: (
            abs(int(pos) - int(row["POS"])),
            int(row["POS"]),
            int(row["_order"]),
        ),
    )


def unified_file(
    universe_dir: Path,
    sample: str,
    caller: str,
) -> Path:
    return (
        universe_dir
        / sample
        / f"{caller}_merged_variant_table.csv"
    )


def load_unified_table(path: Path) -> pd.DataFrame:
    if not path.is_file():
        raise FileNotFoundError(path)

    df = pd.read_csv(path)

    required = {
        "CHROM",
        "POS",
        "SVTYPE",
        "SVLEN",
        *STATUS_COLUMNS,
    }

    missing = required - set(df.columns)

    if missing:
        raise ValueError(
            f"{path}: missing required columns: {sorted(missing)}"
        )

    df = df.copy()

    df["CHROM"] = df["CHROM"].astype(str)
    df["POS"] = pd.to_numeric(
        df["POS"],
        errors="raise",
    ).astype(int)

    df["SVTYPE"] = (
        df["SVTYPE"]
        .astype(str)
        .str.upper()
    )

    df["SVLEN"] = (
        pd.to_numeric(
            df["SVLEN"],
            errors="raise",
        )
        .abs()
        .astype(int)
    )

    for column in STATUS_COLUMNS:
        df[column] = (
            df[column]
            .fillna("NONE")
            .astype(str)
            .str.upper()
            .str.strip()
        )

        bad = sorted(
            set(df[column])
            - ALLOWED_STATUS
        )

        if bad:
            raise ValueError(
                f"{path}: unexpected labels in {column}: {bad}"
            )

    df = df[
        df["SVTYPE"].isin(["DEL", "INS"])
    ].copy()

    return df


def characterize_sample_caller(
    sample: str,
    caller: str,
    universe_path: Path,
    truth_by_key,
    starts_by_key,
) -> tuple[list[dict], dict]:

    df = load_unified_table(
        universe_path
    )

    rows: list[dict] = []

    nearest_found = 0

    group_counts = {
        "ALL_TP": 0,
        "TWO_TP": 0,
        "ONE_TP": 0,
        "NO_TP": 0,
    }

    for record_index, row in df.reset_index(drop=True).iterrows():
        statuses = [
            str(row[column])
            for column in STATUS_COLUMNS
        ]

        group, n_tp = agreement_group(
            statuses
        )

        group_counts[group] += 1

        query_chrom = str(row["CHROM"])
        query_pos = int(row["POS"])
        query_type = str(row["SVTYPE"])
        query_size = abs(int(row["SVLEN"]))

        nearest = nearest_same_type_truth(
            chrom=query_chrom,
            pos=query_pos,
            svtype=query_type,
            truth_by_key=truth_by_key,
            starts_by_key=starts_by_key,
        )

        out = {
            "Sample": sample,
            "Caller": CALLER_DISPLAY[caller],
            "Caller_key": caller,
            "Unified_record_index": int(record_index),
            "CHROM": query_chrom,
            "POS": query_pos,
            "SVTYPE": query_type,
            "SVLEN": query_size,
            "Size_bin": size_bin(query_size),
            "Truvari_status": statuses[0],
            "SVBenchmark_status": statuses[1],
            "EvalSVCallers_status": statuses[2],
            "TP_framework_count": n_tp,
            "Agreement_group": group,
            "Nearest_truth_found": nearest is not None,
            "Nearest_truth_POS": np.nan,
            "Nearest_truth_SVLEN": np.nan,
            "Breakpoint_displacement": np.nan,
            "Absolute_size_difference": np.nan,
            "Size_ratio": np.nan,
            "Reciprocal_overlap_DEL": np.nan,
            "Source_unified_file": str(universe_path),
        }

        if nearest is not None:
            nearest_found += 1

            truth_pos = int(nearest["POS"])
            truth_size = abs(int(nearest["SVLEN"]))

            out["Nearest_truth_POS"] = truth_pos
            out["Nearest_truth_SVLEN"] = truth_size
            out["Breakpoint_displacement"] = abs(
                query_pos - truth_pos
            )
            out["Absolute_size_difference"] = abs(
                query_size - truth_size
            )
            out["Size_ratio"] = size_ratio(
                query_size,
                truth_size,
            )

            if query_type == "DEL":
                out["Reciprocal_overlap_DEL"] = reciprocal_overlap(
                    query_pos,
                    query_size,
                    truth_pos,
                    truth_size,
                )

        rows.append(out)

    qc = {
        "Sample": sample,
        "Caller": caller,
        "Unified_variants": len(df),
        "Nearest_same_type_truth_found": nearest_found,
        "No_same_type_truth_found": len(df) - nearest_found,
        "ALL_TP": group_counts["ALL_TP"],
        "TWO_TP": group_counts["TWO_TP"],
        "ONE_TP": group_counts["ONE_TP"],
        "NO_TP": group_counts["NO_TP"],
    }

    return rows, qc


def build_agreement_summary(detail: pd.DataFrame) -> pd.DataFrame:
    rows = []

    group_cols = [
        "Sample",
        "Caller",
        "SVTYPE",
        "Agreement_group",
    ]

    for keys, group in detail.groupby(
        group_cols,
        dropna=False,
        sort=True,
    ):
        sample, caller, svtype, agreement = keys

        rows.append(
            {
                "Sample": sample,
                "Caller": caller,
                "SVTYPE": svtype,
                "Agreement_group": agreement,
                "N": int(len(group)),
                "Median_breakpoint_displacement": (
                    group["Breakpoint_displacement"].median()
                ),
                "Median_absolute_size_difference": (
                    group["Absolute_size_difference"].median()
                ),
                "Median_size_ratio": (
                    group["Size_ratio"].median()
                ),
                "Median_reciprocal_overlap_DEL": (
                    group["Reciprocal_overlap_DEL"].median()
                    if svtype == "DEL"
                    else np.nan
                ),
            }
        )

    return pd.DataFrame(rows)


def build_status_pattern_counts(detail: pd.DataFrame) -> pd.DataFrame:
    columns = [
        "Sample",
        "Caller",
        "SVTYPE",
        "Truvari_status",
        "SVBenchmark_status",
        "EvalSVCallers_status",
        "Agreement_group",
    ]

    out = (
        detail
        .groupby(
            columns,
            dropna=False,
            as_index=False,
        )
        .size()
        .rename(columns={"size": "N"})
    )

    return out.sort_values(
        [
            "Sample",
            "Caller",
            "SVTYPE",
            "Agreement_group",
            "Truvari_status",
            "SVBenchmark_status",
            "EvalSVCallers_status",
        ]
    )


def build_size_counts(detail: pd.DataFrame) -> pd.DataFrame:
    work = detail[
        detail["Agreement_group"].isin(
            ["ALL_TP", "TWO_TP", "ONE_TP"]
        )
    ].copy()

    work["Size_bin"] = pd.Categorical(
        work["Size_bin"],
        categories=SIZE_BIN_ORDER,
        ordered=True,
    )

    out = (
        work
        .groupby(
            [
                "Sample",
                "Caller",
                "SVTYPE",
                "Agreement_group",
                "Size_bin",
            ],
            observed=False,
            as_index=False,
        )
        .size()
        .rename(columns={"size": "N"})
    )

    totals = (
        out.groupby(
            [
                "Sample",
                "Caller",
                "SVTYPE",
                "Agreement_group",
            ]
        )["N"]
        .transform("sum")
    )

    out["Proportion_within_agreement_group"] = np.where(
        totals > 0,
        out["N"] / totals,
        np.nan,
    )

    return out


def main() -> None:
    parser = argparse.ArgumentParser(
        description=(
            "Characterize cross-framework TP agreement/disagreement "
            "using nearest same-type truth variants."
        )
    )

    parser.add_argument(
        "--root",
        type=Path,
        required=True,
        help=(
            "Analysis root containing inputs/ and, by default, "
            "unified_universe/."
        ),
    )

    parser.add_argument(
        "--universe-dir",
        type=Path,
        default=None,
        help=(
            "Directory containing sample-specific *_merged_variant_table.csv "
            "files. Default: <root>/unified_universe"
        ),
    )

    parser.add_argument(
        "--output-dir",
        type=Path,
        default=None,
        help=(
            "Output directory. Default: "
            "<root>/cross_framework_characterization"
        ),
    )

    parser.add_argument(
        "--expected-total",
        type=int,
        default=None,
        help=(
            "Optional expected total number of unified variants for validation. "
            "For the archived manuscript analysis this was 51307."
        ),
    )

    args = parser.parse_args()

    root = args.root.expanduser().resolve()

    universe_dir = (
        args.universe_dir.expanduser().resolve()
        if args.universe_dir is not None
        else root / "unified_universe"
    )

    output_dir = (
        args.output_dir.expanduser().resolve()
        if args.output_dir is not None
        else root / "cross_framework_characterization"
    )

    if not universe_dir.is_dir():
        raise FileNotFoundError(
            f"Unified-universe directory not found: {universe_dir}"
        )

    output_dir.mkdir(
        parents=True,
        exist_ok=True,
    )

    all_rows: list[dict] = []
    qc_rows: list[dict] = []

    for sample in SAMPLES:
        truth_path = resolve_truth_vcf(
            root,
            sample,
        )

        print("=" * 72)
        print(f"Loading truth: {truth_path}")

        truth_by_key, starts_by_key = load_truth(
            truth_path
        )

        for caller in CALLERS:
            path = unified_file(
                universe_dir,
                sample,
                caller,
            )

            print(f"{sample} - {caller}")

            rows, qc = characterize_sample_caller(
                sample=sample,
                caller=caller,
                universe_path=path,
                truth_by_key=truth_by_key,
                starts_by_key=starts_by_key,
            )

            all_rows.extend(rows)
            qc_rows.append(qc)

    detail = pd.DataFrame(all_rows)

    if detail.empty:
        raise RuntimeError(
            "No unified variants were characterized."
        )

    agreement_summary = build_agreement_summary(
        detail
    )

    status_patterns = build_status_pattern_counts(
        detail
    )

    size_counts = build_size_counts(
        detail
    )

    qc = pd.DataFrame(qc_rows)

    detail_file = (
        output_dir
        / "variant_characteristics_nearest_truth.csv"
    )

    summary_file = (
        output_dir
        / "agreement_group_summary.csv"
    )

    size_file = (
        output_dir
        / "agreement_group_size_counts.csv"
    )

    patterns_file = (
        output_dir
        / "exact_status_pattern_counts.csv"
    )

    qc_file = (
        output_dir
        / "variant_characterization_QC.csv"
    )

    validation_file = (
        output_dir
        / "variant_characterization_validation.txt"
    )

    detail.to_csv(
        detail_file,
        index=False,
    )

    agreement_summary.to_csv(
        summary_file,
        index=False,
    )

    size_counts.to_csv(
        size_file,
        index=False,
    )

    status_patterns.to_csv(
        patterns_file,
        index=False,
    )

    qc.to_csv(
        qc_file,
        index=False,
    )

    total = int(len(detail))
    nearest_total = int(
        detail["Nearest_truth_found"].sum()
    )

    group_totals = (
        detail["Agreement_group"]
        .value_counts()
        .to_dict()
    )

    lines = [
        "Cross-framework variant characterization validation",
        "================================================",
        "",
        f"Total unified variants: {total}",
        f"Nearest same-type truth found: {nearest_total}",
        f"No same-type truth found: {total - nearest_total}",
        "",
        f"ALL_TP: {group_totals.get('ALL_TP', 0)}",
        f"TWO_TP: {group_totals.get('TWO_TP', 0)}",
        f"ONE_TP: {group_totals.get('ONE_TP', 0)}",
        f"NO_TP: {group_totals.get('NO_TP', 0)}",
        "",
    ]

    if args.expected_total is not None:
        status = (
            "OK"
            if total == args.expected_total
            else "MISMATCH"
        )

        lines.append(
            f"Expected total: {args.expected_total} [{status}]"
        )

        if total != args.expected_total:
            lines.append(
                "WARNING: unified-universe total differs from the supplied "
                "expected value."
            )

    validation_file.write_text(
        "\n".join(lines) + "\n",
        encoding="utf-8",
    )

    print()
    print("=" * 72)
    print("FINISHED")
    print("=" * 72)
    print("Detailed:")
    print(detail_file)
    print()
    print("Summary:")
    print(summary_file)
    print()
    print("Size counts:")
    print(size_file)
    print()
    print("Patterns:")
    print(patterns_file)
    print()
    print("QC:")
    print(qc_file)
    print()
    print("Validation:")
    print(validation_file)
    print()
    print(f"Total unified variants: {total}")


if __name__ == "__main__":
    main()
