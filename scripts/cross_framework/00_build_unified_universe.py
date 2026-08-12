#!/usr/bin/env python3
"""
Build the unified query-variant universes used for cross-framework comparison.

This is a repository-ready implementation of the historical
"kesisim_birlesim.py" logic used to create *_merged_variant_table.csv.

Historical identity key
-----------------------
Each query-side record is represented by:

    (normalized CHROM, POS, SVTYPE, abs(SVLEN))

Chromosomes are normalized to the "chr" prefix. If SVTYPE or SVLEN is absent
from INFO, the historical fallbacks "NA" and 0 are retained.

Framework-specific caller-side outcomes
---------------------------------------
Truvari
    TP = tp-call.vcf
    FP = fp.vcf

SVbenchmark
    FP = benchmark.falsepositives.vcf
    TP = original caller input minus the FP key set

EvalSVcallers
    TP / FP = status-prefixed records in <caller>_converted.TF.vcf
              (or the equivalent dot-named file)

Unified universe
----------------
The universe is the set union of all framework caller-side TP and FP keys.

For every key:
    TP   -> framework status TP
    FP   -> framework status FP
    else -> NONE

If a key appears in both a framework TP and FP set, historical precedence is
preserved: TP is assigned first.

Score is also preserved from the historical script:
    +1 for TP
    -1 for FP
     0 for NONE

Any_TP is True when at least one framework assigns TP.

Expected repository layout
--------------------------
<root>/
    inputs/
        HG002/callers/{manta,delly,lumpy,gridss,wham}.vcf.gz
        NA12878/callers/...
    outputs/
        HG002/
            truvari/<caller>/BASELINE/
            svbenchmark/<caller>/BASELINE/
            evalsvcallers/<caller>/BASELINE/
        NA12878/
            ...

Outputs
-------
<root>/unified_universe/
    HG002/
        manta_merged_variant_table.csv
        ...
    NA12878/
        ...
    unified_universe_QC.csv
    unified_universe_validation.txt
"""

from __future__ import annotations

import argparse
import gzip
import re
from pathlib import Path

import pandas as pd


SAMPLES = ["HG002", "NA12878"]
CALLERS = ["manta", "delly", "lumpy", "gridss", "wham"]

TOOLS = [
    "Truvari",
    "SVBenchmark",
    "EvalSVCallers",
]

ARCHIVED_UNIVERSE_COUNTS = {
    ("HG002", "manta"): 7232,
    ("HG002", "delly"): 3458,
    ("HG002", "lumpy"): 1081,
    ("HG002", "gridss"): 3147,
    ("HG002", "wham"): 2074,
    ("NA12878", "manta"): 7062,
    ("NA12878", "delly"): 14673,
    ("NA12878", "lumpy"): 5962,
    ("NA12878", "gridss"): 3405,
    ("NA12878", "wham"): 3213,
}

ARCHIVED_TOTAL = 51307


# =============================================================================
# Generic helpers
# =============================================================================

def open_text(path: Path):
    if str(path).endswith(".gz"):
        return gzip.open(path, "rt", errors="replace")
    return open(path, "r", errors="replace")


def require_file(path: Path) -> Path:
    if not path.is_file():
        raise FileNotFoundError(path)
    return path


def normalize_chrom(chrom: str) -> str:
    """
    Preserve historical chromosome normalization.
    """
    chrom = str(chrom).strip()
    chrom = chrom.replace("CHR", "chr").replace("Chr", "chr")

    if chrom.startswith("chr"):
        return chrom

    return "chr" + chrom


def extract_key(parts: list[str]):
    """
    Historical unified-universe key extractor.

    KEY = (CHROM, POS, SVTYPE, abs(SVLEN))

    The historical implementation parsed SVTYPE and SVLEN directly from INFO
    with regular expressions and used "NA"/0 when absent. This behavior is
    intentionally preserved to reproduce the archived universe.
    """

    if len(parts) < 8:
        return None

    try:
        chrom = normalize_chrom(parts[0])
        pos = int(parts[1])
    except Exception:
        return None

    info = parts[7]

    svtype_match = re.search(
        r"(?:^|;)SVTYPE=([^;]+)",
        info,
    )

    svlen_match = re.search(
        r"(?:^|;)SVLEN=([-\d]+)",
        info,
    )

    svtype = (
        svtype_match.group(1)
        if svtype_match
        else "NA"
    )

    svlen = (
        abs(int(svlen_match.group(1)))
        if svlen_match
        else 0
    )

    return (
        chrom,
        pos,
        svtype,
        svlen,
    )


# =============================================================================
# Standard VCF key loading
# =============================================================================

def load_standard_vcf_keys(path: Path) -> set[tuple]:
    require_file(path)

    keys: set[tuple] = set()

    with open_text(path) as handle:
        for line in handle:
            if line.startswith("#") or not line.strip():
                continue

            parts = line.rstrip("\n").split("\t")

            key = extract_key(parts)

            if key is not None:
                keys.add(key)

    return keys


# =============================================================================
# EvalSVcallers TP/FP loading
# =============================================================================

def resolve_eval_tf(
    root: Path,
    sample: str,
    caller: str,
) -> Path:

    run_dir = (
        root
        / "outputs"
        / sample
        / "evalsvcallers"
        / caller
        / "BASELINE"
    )

    candidates = [
        run_dir / f"{caller}_converted.TF.vcf",
        run_dir / f"{caller}.converted.TF.vcf",
    ]

    for candidate in candidates:
        if candidate.is_file():
            return candidate

    discovered = sorted(
        run_dir.glob("*.TF.vcf")
    )

    if len(discovered) == 1:
        return discovered[0]

    tried = ", ".join(
        str(path)
        for path in candidates
    )

    raise FileNotFoundError(
        f"EvalSVcallers TF output not found for {sample}/{caller}. "
        f"Tried: {tried}. "
        f"Discovered TF files: {[str(x) for x in discovered]}"
    )


def load_eval_tp_fp(
    path: Path,
) -> tuple[set[tuple], set[tuple]]:

    require_file(path)

    tp: set[tuple] = set()
    fp: set[tuple] = set()

    with open_text(path) as handle:
        for line in handle:

            stripped = line.strip()

            if not stripped:
                continue

            parts = stripped.split()

            if not parts:
                continue

            status = parts[0]

            if status not in {"TP", "FP"}:
                continue

            # Historical workflow first removed the leading TP/FP token and
            # then parsed the remaining pseudo-VCF as an 8+-column record.
            pseudo_vcf_fields = parts[1:]

            key = extract_key(
                pseudo_vcf_fields
            )

            if key is None:
                continue

            if status == "TP":
                tp.add(key)
            else:
                fp.add(key)

    return tp, fp


# =============================================================================
# Framework outcome sets
# =============================================================================

def caller_input(
    root: Path,
    sample: str,
    caller: str,
) -> Path:

    candidates = [
        root
        / "inputs"
        / sample
        / "callers"
        / f"{caller}.vcf.gz",

        root
        / "inputs"
        / sample
        / "callers"
        / f"{caller}.vcf",
    ]

    for candidate in candidates:
        if candidate.is_file():
            return candidate

    raise FileNotFoundError(
        f"Caller input not found for {sample}/{caller}: "
        + ", ".join(str(x) for x in candidates)
    )


def load_framework_sets(
    root: Path,
    sample: str,
    caller: str,
):
    """
    Return:
        tp_sets
        fp_sets
        source_files
    """

    # ------------------------------------------------------------------
    # Truvari
    # ------------------------------------------------------------------

    tru_dir = (
        root
        / "outputs"
        / sample
        / "truvari"
        / caller
        / "BASELINE"
    )

    tru_tp_file = (
        tru_dir
        / "tp-call.vcf"
    )

    tru_fp_file = (
        tru_dir
        / "fp.vcf"
    )

    tru_tp = load_standard_vcf_keys(
        tru_tp_file
    )

    tru_fp = load_standard_vcf_keys(
        tru_fp_file
    )


    # ------------------------------------------------------------------
    # SVbenchmark
    #
    # Historical caller_TP.vcf construction:
    # caller input minus benchmark.falsepositives.vcf.
    # ------------------------------------------------------------------

    svb_dir = (
        root
        / "outputs"
        / sample
        / "svbenchmark"
        / caller
        / "BASELINE"
    )

    svb_fp_file = (
        svb_dir
        / "benchmark.falsepositives.vcf"
    )

    full_caller_file = caller_input(
        root,
        sample,
        caller,
    )

    full_caller_keys = (
        load_standard_vcf_keys(
            full_caller_file
        )
    )

    svb_fp = load_standard_vcf_keys(
        svb_fp_file
    )

    svb_fp_not_in_input = (
        svb_fp
        - full_caller_keys
    )

    if svb_fp_not_in_input:
        examples = sorted(
            svb_fp_not_in_input
        )[:5]

        raise RuntimeError(
            f"SVbenchmark FP keys not found in original caller input for "
            f"{sample}/{caller}: {len(svb_fp_not_in_input)}. "
            f"Examples: {examples}"
        )

    svb_tp = (
        full_caller_keys
        - svb_fp
    )


    # ------------------------------------------------------------------
    # EvalSVcallers
    # ------------------------------------------------------------------

    eval_tf_file = resolve_eval_tf(
        root,
        sample,
        caller,
    )

    eval_tp, eval_fp = (
        load_eval_tp_fp(
            eval_tf_file
        )
    )


    tp_sets = {
        "Truvari": tru_tp,
        "SVBenchmark": svb_tp,
        "EvalSVCallers": eval_tp,
    }

    fp_sets = {
        "Truvari": tru_fp,
        "SVBenchmark": svb_fp,
        "EvalSVCallers": eval_fp,
    }

    source_files = {
        "Truvari_TP": str(tru_tp_file),
        "Truvari_FP": str(tru_fp_file),
        "SVBenchmark_caller_input": str(full_caller_file),
        "SVBenchmark_FP": str(svb_fp_file),
        "EvalSVCallers_TF": str(eval_tf_file),
    }

    return (
        tp_sets,
        fp_sets,
        source_files,
    )


# =============================================================================
# Unified universe
# =============================================================================

def build_unified_table(
    tp_sets: dict[str, set[tuple]],
    fp_sets: dict[str, set[tuple]],
) -> pd.DataFrame:

    universe: set[tuple] = set()

    for tool in TOOLS:
        universe |= tp_sets[tool]
        universe |= fp_sets[tool]

    rows = []

    for variant in universe:

        row = {
            "CHROM": variant[0],
            "POS": variant[1],
            "SVTYPE": variant[2],
            "SVLEN": variant[3],
        }

        score = 0
        any_tp = False

        for tool in TOOLS:

            # Preserve historical TP-first precedence.
            if variant in tp_sets[tool]:

                row[f"{tool}_status"] = "TP"
                score += 1
                any_tp = True

            elif variant in fp_sets[tool]:

                row[f"{tool}_status"] = "FP"
                score -= 1

            else:

                row[f"{tool}_status"] = "NONE"

        row["Score"] = score
        row["Any_TP"] = any_tp

        rows.append(row)

    df = pd.DataFrame(rows)

    if df.empty:
        return df

    return df.sort_values(
        [
            "CHROM",
            "POS",
            "SVTYPE",
            "SVLEN",
        ]
    ).reset_index(drop=True)


# =============================================================================
# Main
# =============================================================================

def main() -> None:

    parser = argparse.ArgumentParser(
        description=(
            "Build cross-framework unified query-variant universes "
            "from baseline benchmarking outputs."
        )
    )

    parser.add_argument(
        "--root",
        type=Path,
        required=True,
        help=(
            "Analysis root containing inputs/ and outputs/."
        ),
    )

    parser.add_argument(
        "--output-dir",
        type=Path,
        default=None,
        help=(
            "Output directory. Default: <root>/unified_universe"
        ),
    )

    parser.add_argument(
        "--validate-archived-manuscript",
        action="store_true",
        help=(
            "Compare the generated universe sizes with the archived "
            "manuscript analysis (total 51,307 variants)."
        ),
    )

    args = parser.parse_args()

    root = (
        args.root
        .expanduser()
        .resolve()
    )

    output_dir = (
        args.output_dir
        .expanduser()
        .resolve()
        if args.output_dir is not None
        else root / "unified_universe"
    )

    if not (
        root
        / "outputs"
    ).is_dir():
        raise FileNotFoundError(
            root / "outputs"
        )

    if not (
        root
        / "inputs"
    ).is_dir():
        raise FileNotFoundError(
            root / "inputs"
        )

    output_dir.mkdir(
        parents=True,
        exist_ok=True,
    )

    qc_rows = []

    total_universe = 0

    for sample in SAMPLES:

        sample_out = (
            output_dir
            / sample
        )

        sample_out.mkdir(
            parents=True,
            exist_ok=True,
        )

        for caller in CALLERS:

            print(
                "=" * 72
            )

            print(
                f"{sample} | {caller}"
            )

            tp_sets, fp_sets, source_files = (
                load_framework_sets(
                    root,
                    sample,
                    caller,
                )
            )

            df = build_unified_table(
                tp_sets,
                fp_sets,
            )

            if df.empty:
                raise RuntimeError(
                    f"Unified universe is empty: {sample}/{caller}"
                )

            outfile = (
                sample_out
                / f"{caller}_merged_variant_table.csv"
            )

            df.to_csv(
                outfile,
                index=False,
            )

            universe_size = len(df)
            total_universe += universe_size

            expected = (
                ARCHIVED_UNIVERSE_COUNTS.get(
                    (sample, caller)
                )
            )

            archived_status = ""

            if args.validate_archived_manuscript:

                archived_status = (
                    "OK"
                    if universe_size == expected
                    else "MISMATCH"
                )

            tool_overlap_counts = {
                tool: len(
                    tp_sets[tool]
                    & fp_sets[tool]
                )
                for tool in TOOLS
            }

            qc_rows.append(
                {
                    "Sample": sample,
                    "Caller": caller,
                    "Universe_size": universe_size,
                    "Truvari_TP": len(tp_sets["Truvari"]),
                    "Truvari_FP": len(fp_sets["Truvari"]),
                    "Truvari_TP_FP_overlap": (
                        tool_overlap_counts["Truvari"]
                    ),
                    "SVBenchmark_TP": len(tp_sets["SVBenchmark"]),
                    "SVBenchmark_FP": len(fp_sets["SVBenchmark"]),
                    "SVBenchmark_TP_FP_overlap": (
                        tool_overlap_counts["SVBenchmark"]
                    ),
                    "EvalSVCallers_TP": len(tp_sets["EvalSVCallers"]),
                    "EvalSVCallers_FP": len(fp_sets["EvalSVCallers"]),
                    "EvalSVCallers_TP_FP_overlap": (
                        tool_overlap_counts["EvalSVCallers"]
                    ),
                    "Archived_expected_universe_size": (
                        expected
                        if args.validate_archived_manuscript
                        else ""
                    ),
                    "Archived_size_status": archived_status,
                    **source_files,
                }
            )

            print(
                f"Universe size: {universe_size}"
            )

            print(
                f"Saved: {outfile}"
            )


    # ------------------------------------------------------------------
    # QC and validation
    # ------------------------------------------------------------------

    qc = pd.DataFrame(
        qc_rows
    )

    qc_file = (
        output_dir
        / "unified_universe_QC.csv"
    )

    qc.to_csv(
        qc_file,
        index=False,
    )

    lines = [
        "Unified-universe validation",
        "===========================",
        "",
        f"Observed total variants: {total_universe}",
        "",
    ]

    if args.validate_archived_manuscript:

        mismatches = qc[
            qc[
                "Archived_size_status"
            ]
            != "OK"
        ]

        total_status = (
            "OK"
            if total_universe == ARCHIVED_TOTAL
            else "MISMATCH"
        )

        lines.append(
            f"Archived expected total: {ARCHIVED_TOTAL} [{total_status}]"
        )

        lines.append(
            "Per-sample/caller archived size mismatches: "
            f"{len(mismatches)}"
        )

        lines.append("")

        for _, row in qc.iterrows():

            lines.append(
                f"{row['Sample']}/{row['Caller']}: "
                f"observed={row['Universe_size']} "
                f"expected={row['Archived_expected_universe_size']} "
                f"[{row['Archived_size_status']}]"
            )

        overall_ok = (
            total_universe == ARCHIVED_TOTAL
            and len(mismatches) == 0
        )

        lines.append("")
        lines.append(
            "Overall archived-analysis validation: "
            + (
                "OK"
                if overall_ok
                else "CHECK REQUIRED"
            )
        )

    validation_file = (
        output_dir
        / "unified_universe_validation.txt"
    )

    validation_file.write_text(
        "\n".join(lines) + "\n",
        encoding="utf-8",
    )

    print()
    print(
        "=" * 72
    )

    print(
        "UNIFIED UNIVERSE BUILD COMPLETE"
    )

    print(
        "=" * 72
    )

    print(
        f"Total variants: {total_universe}"
    )

    print(
        f"QC: {qc_file}"
    )

    print(
        f"Validation: {validation_file}"
    )


if __name__ == "__main__":
    main()
