#!/usr/bin/env python3

# ============================================================
# DEFAULT TP / FP / FN CHARACTERIZATION
#
# Purpose
# -------
# Characterize baseline benchmarking outcomes by:
#
#   - caller side : TP / FP
#   - truth side  : TP / FN
#   - SVTYPE      : DEL / INS
#   - SVLEN bins
#
# Frameworks:
#   Truvari
#   SVbenchmark
#   EvalSVcallers
#
# Samples:
#   HG002
#   NA12878
#
# Callers:
#   Manta
#   Delly
#   Lumpy
#   GRIDSS
#   Wham
#
# IMPORTANT
# ---------
# EvalSVcallers uses the exact reconstruction logic already
# validated in run_final_paired_variant_bootstrap.py.
#
# No benchmarking framework is rerun.
# Only existing BASELINE outputs are characterized.
# ============================================================

from pathlib import Path
from collections import Counter
import argparse
import importlib.util
import gzip
import math

import numpy as np
import pandas as pd


# ============================================================
# 1. PATHS / COMMAND-LINE ARGUMENTS
# ============================================================

SCRIPT_DIR = Path(__file__).resolve().parent

parser = argparse.ArgumentParser(
    description=(
        "Characterize baseline TP/FP/FN outcomes by SV type and size "
        "using the already generated benchmarking outputs."
    )
)

parser.add_argument(
    "--root",
    type=Path,
    required=True,
    help=(
        "Analysis root containing inputs/, outputs/, and variant_bootstrap/."
    ),
)

parser.add_argument(
    "--bootstrap-script",
    type=Path,
    default=(
        SCRIPT_DIR.parent
        / "variant_bootstrap"
        / "01_run_paired_variant_bootstrap.py"
    ),
    help=(
        "Repository-ready paired variant-bootstrap script used for the "
        "validated EvalSVcallers helper functions."
    ),
)

parser.add_argument(
    "--audit-dir",
    type=Path,
    default=None,
    help=(
        "EvalSVcallers truth-audit directory. "
        "Default: <root>/variant_bootstrap/eval_truth_audit"
    ),
)

parser.add_argument(
    "--output-dir",
    type=Path,
    default=None,
    help=(
        "Output directory. "
        "Default: <root>/tp_fp_fn_characterization"
    ),
)

args = parser.parse_args()

ROOT = args.root.expanduser().resolve()
BOOTSTRAP_SCRIPT = args.bootstrap_script.expanduser().resolve()

if args.audit_dir is None:
    EVAL_AUDIT_ROOT = ROOT / "variant_bootstrap" / "eval_truth_audit"
else:
    EVAL_AUDIT_ROOT = args.audit_dir.expanduser().resolve()

if args.output_dir is None:
    OUTDIR = ROOT / "tp_fp_fn_characterization"
else:
    OUTDIR = args.output_dir.expanduser().resolve()

if not (ROOT / "inputs").is_dir():
    raise FileNotFoundError(
        f"Input directory not found: {ROOT / 'inputs'}"
    )

if not (ROOT / "outputs").is_dir():
    raise FileNotFoundError(
        f"Benchmark output directory not found: {ROOT / 'outputs'}"
    )

if not EVAL_AUDIT_ROOT.is_dir():
    raise FileNotFoundError(
        "EvalSVcallers truth-audit directory not found: "
        f"{EVAL_AUDIT_ROOT}. Run the paired variant bootstrap first."
    )

OUTDIR.mkdir(
    parents=True,
    exist_ok=True,
)


# ============================================================
# 2. STUDY DESIGN
# ============================================================

SAMPLES = [
    "HG002",
    "NA12878",
]

CALLERS = [
    "Manta",
    "Delly",
    "Lumpy",
    "GRIDSS",
    "Wham",
]

CALLER_FILE = {
    "Manta": "manta",
    "Delly": "delly",
    "Lumpy": "lumpy",
    "GRIDSS": "gridss",
    "Wham": "wham",
}

FRAMEWORKS = [
    "Truvari",
    "SVbenchmark",
    "EvalSVcallers",
]


# ============================================================
# 3. LOAD EXACT BOOTSTRAP HELPER FUNCTIONS
# ============================================================

if not BOOTSTRAP_SCRIPT.is_file():
    raise FileNotFoundError(
        BOOTSTRAP_SCRIPT
    )

spec = importlib.util.spec_from_file_location(
    "final_bootstrap_helpers",
    BOOTSTRAP_SCRIPT,
)

boot = importlib.util.module_from_spec(
    spec
)

spec.loader.exec_module(
    boot
)

print(
    "Loaded validated helper logic from:"
)

print(
    BOOTSTRAP_SCRIPT
)


# ============================================================
# 4. BASIC FILE HELPERS
# ============================================================

def open_text(path):

    path = Path(path)

    if str(path).endswith(".gz"):
        return gzip.open(
            path,
            "rt"
        )

    return open(
        path,
        "r"
    )


def require_file(path):

    path = Path(path)

    if not path.is_file():
        raise FileNotFoundError(
            path
        )

    return path


# ============================================================
# 5. SVLEN BINNING
# ============================================================

def size_bin(svlen):

    svlen = abs(
        int(svlen)
    )

    if 50 <= svlen <= 99:
        return "50–99 bp"

    if 100 <= svlen <= 499:
        return "100–499 bp"

    if 500 <= svlen <= 999:
        return "500–999 bp"

    if 1000 <= svlen <= 9999:
        return "1–9.9 kb"

    if svlen >= 10000:
        return "≥10 kb"

    return "<50 bp"


SIZE_ORDER = [
    "50–99 bp",
    "100–499 bp",
    "500–999 bp",
    "1–9.9 kb",
    "≥10 kb",
]


# ============================================================
# 6. STANDARD VCF METADATA PARSER
# ============================================================

def info_dict(info_string):

    d = {}

    for item in str(
        info_string
    ).split(";"):

        if not item:
            continue

        if "=" in item:

            k, v = item.split(
                "=",
                1
            )

            d[k] = v

        else:

            d[item] = True

    return d


def parse_standard_vcf_meta(line):

    f = line.rstrip(
        "\n"
    ).split(
        "\t"
    )

    if len(f) < 8:
        raise RuntimeError(
            "Unexpected VCF record:\n"
            + line
        )

    chrom = str(
        f[0]
    )

    pos = int(
        f[1]
    )

    ref = str(
        f[3]
    )

    alt = str(
        f[4]
    )

    info = info_dict(
        f[7]
    )

    svtype = info.get(
        "SVTYPE"
    )

    if svtype is None:

        if alt.startswith(
            "<"
        ) and alt.endswith(
            ">"
        ):

            svtype = alt[
                1:-1
            ]

    svtype = str(
        svtype
    ).upper()


    # --------------------------------------------------------
    # SVLEN
    # --------------------------------------------------------

    svlen = None

    raw = info.get(
        "SVLEN"
    )

    if raw is not None:

        raw = str(
            raw
        ).split(
            ","
        )[0]

        try:

            svlen = abs(
                int(
                    float(
                        raw
                    )
                )
            )

        except Exception:

            svlen = None


    # --------------------------------------------------------
    # END fallback
    # --------------------------------------------------------

    if (
        svlen is None
        or svlen == 0
    ):

        end = info.get(
            "END"
        )

        if end is not None:

            try:

                svlen = abs(
                    int(
                        end
                    )
                    - pos
                )

            except Exception:

                pass


    # --------------------------------------------------------
    # Sequence fallback
    # --------------------------------------------------------

    if (
        svlen is None
        or svlen == 0
    ):

        if (
            not alt.startswith("<")
            and "," not in alt
        ):

            svlen = abs(
                len(alt)
                - len(ref)
            )


    if svlen is None:

        svlen = 0


    return {
        "CHROM": chrom,
        "POS": pos,
        "SVTYPE": svtype,
        "SVLEN": int(
            svlen
        ),
    }


# ============================================================
# 7. GENERIC ROW CREATION
# ============================================================

ALL_ROWS = []


def add_row(
    sample,
    caller,
    framework,
    side,
    status,
    chrom,
    pos,
    svtype,
    svlen,
    source,
):

    svtype = str(
        svtype
    ).upper()

    if svtype not in (
        "DEL",
        "INS",
    ):

        return

    svlen = abs(
        int(
            svlen
        )
    )

    if svlen < 50:

        raise RuntimeError(
            f"Unexpected SVLEN < 50: "
            f"{sample}/{caller}/"
            f"{framework}/"
            f"{side}/{status}: "
            f"{chrom}:{pos} "
            f"{svtype} {svlen}"
        )

    ALL_ROWS.append({
        "Sample": sample,
        "Caller": caller,
        "Framework": framework,
        "Side": side,
        "Status": status,
        "CHROM": str(
            chrom
        ),
        "POS": int(
            pos
        ),
        "SVTYPE": svtype,
        "SVLEN": svlen,
        "Size_bin": size_bin(
            svlen
        ),
        "Source": source,
    })


# ============================================================
# 8. TRUVARI
#
# Existing outputs directly provide:
#
# caller:
#   tp-call.vcf = TP
#   fp.vcf      = FP
#
# truth:
#   tp-base.vcf = TP
#   fn.vcf      = FN
# ============================================================

def process_truvari(
    sample,
    caller,
):

    c = CALLER_FILE[
        caller
    ]

    d = (
        ROOT
        / "outputs"
        / sample
        / "truvari"
        / c
        / "BASELINE"
    )

    files = [
        (
            "caller",
            "TP",
            d / "tp-call.vcf",
        ),
        (
            "caller",
            "FP",
            d / "fp.vcf",
        ),
        (
            "truth",
            "TP",
            d / "tp-base.vcf",
        ),
        (
            "truth",
            "FN",
            d / "fn.vcf",
        ),
    ]

    for (
        side,
        status,
        path,
    ) in files:

        require_file(
            path
        )

        with open_text(
            path
        ) as fh:

            for line in fh:

                if (
                    line.startswith("#")
                    or not line.strip()
                ):
                    continue

                m = (
                    parse_standard_vcf_meta(
                        line
                    )
                )

                add_row(
                    sample=sample,
                    caller=caller,
                    framework="Truvari",
                    side=side,
                    status=status,
                    chrom=m["CHROM"],
                    pos=m["POS"],
                    svtype=m["SVTYPE"],
                    svlen=m["SVLEN"],
                    source=str(
                        path
                    ),
                )


# ============================================================
# 9. SVBENCHMARK
#
# caller side:
#   original caller VCF - falsepositives = TP
#   falsepositives                      = FP
#
# truth side:
#   original truth VCF - falsenegatives = TP
#   falsenegatives                      = FN
#
# Occurrence-aware handling is used for duplicate records.
# ============================================================

def read_vcf_records_with_keys(
    path
):

    records = []

    require_file(
        path
    )

    seen = Counter()

    with open_text(
        path
    ) as fh:

        for line in fh:

            if (
                line.startswith("#")
                or not line.strip()
            ):
                continue

            base = boot.vcf_key(
                line
            )

            if base is None:
                continue

            m = (
                parse_standard_vcf_meta(
                    line
                )
            )

            if m["SVTYPE"] not in (
                "DEL",
                "INS",
            ):
                continue

            occ = seen[
                base
            ]

            seen[
                base
            ] += 1

            records.append({
                "base": base,
                "occurrence": occ,
                "CHROM": m["CHROM"],
                "POS": m["POS"],
                "SVTYPE": m["SVTYPE"],
                "SVLEN": m["SVLEN"],
            })

    return records


def read_vcf_key_counter(
    path
):

    require_file(
        path
    )

    counter = Counter()

    with open_text(
        path
    ) as fh:

        for line in fh:

            if (
                line.startswith("#")
                or not line.strip()
            ):
                continue

            base = boot.vcf_key(
                line
            )

            if base is None:
                continue

            counter[
                base
            ] += 1

    return counter


def classify_against_error_vcf(
    input_records,
    error_counter,
    error_status,
    success_status,
):

    remaining = Counter(
        error_counter
    )

    out = []

    for rec in input_records:

        base = rec[
            "base"
        ]

        if remaining[
            base
        ] > 0:

            status = (
                error_status
            )

            remaining[
                base
            ] -= 1

        else:

            status = (
                success_status
            )

        out.append(
            (
                rec,
                status,
            )
        )


    leftovers = sum(
        remaining.values()
    )

    if leftovers != 0:

        raise RuntimeError(
            f"{leftovers} error records "
            f"could not be matched "
            f"to the original VCF."
        )

    return out


def process_svbenchmark(
    sample,
    caller,
):

    c = CALLER_FILE[
        caller
    ]

    d = (
        ROOT
        / "outputs"
        / sample
        / "svbenchmark"
        / c
        / "BASELINE"
    )

    caller_input = (
        ROOT
        / "inputs"
        / sample
        / "callers"
        / f"{c}.vcf.gz"
    )

    truth_input = (
        ROOT
        / "inputs"
        / sample
        / "truth"
        / "truth.vcf.gz"
    )

    fp_file = (
        d
        / "benchmark.falsepositives.vcf"
    )

    fn_file = (
        d
        / "benchmark.falsenegatives.vcf"
    )


    # --------------------------------------------------------
    # Caller side
    # --------------------------------------------------------

    caller_records = (
        read_vcf_records_with_keys(
            caller_input
        )
    )

    fp_counter = (
        read_vcf_key_counter(
            fp_file
        )
    )

    caller_classified = (
        classify_against_error_vcf(
            input_records=caller_records,
            error_counter=fp_counter,
            error_status="FP",
            success_status="TP",
        )
    )

    for rec, status in (
        caller_classified
    ):

        add_row(
            sample=sample,
            caller=caller,
            framework="SVbenchmark",
            side="caller",
            status=status,
            chrom=rec["CHROM"],
            pos=rec["POS"],
            svtype=rec["SVTYPE"],
            svlen=rec["SVLEN"],
            source=str(
                caller_input
            ),
        )


    # --------------------------------------------------------
    # Truth side
    # --------------------------------------------------------

    truth_records = (
        read_vcf_records_with_keys(
            truth_input
        )
    )

    fn_counter = (
        read_vcf_key_counter(
            fn_file
        )
    )

    truth_classified = (
        classify_against_error_vcf(
            input_records=truth_records,
            error_counter=fn_counter,
            error_status="FN",
            success_status="TP",
        )
    )

    for rec, status in (
        truth_classified
    ):

        add_row(
            sample=sample,
            caller=caller,
            framework="SVbenchmark",
            side="truth",
            status=status,
            chrom=rec["CHROM"],
            pos=rec["POS"],
            svtype=rec["SVTYPE"],
            svlen=rec["SVLEN"],
            source=str(
                truth_input
            ),
        )


# ============================================================
# 10. EVALSVCALLERS
#
# Uses EXACT caller denominator reconstruction and the
# breakpoint-level truth audit expansion already validated
# during the final paired variant bootstrap analysis.
# ============================================================

def get_eval_record_value(
    record,
    candidates,
):

    for key in candidates:

        if key in record:
            return record[
                key
            ]

    raise RuntimeError(
        "Could not find any of "
        f"{candidates} in Eval record. "
        f"Available keys: "
        f"{list(record.keys())}"
    )



def build_eval_effective_caller_units(records):
    """
    Reconstruct EvalSVcallers' effective caller-side evaluation units.

    EvalSVcallers suppresses some overlapping/redundant calls from the
    Call(A) denominator. In an overlapping cluster, an earlier call can
    provide the denominator unit while a later overlapping call can
    provide the successful match. Therefore caller TP/FP status cannot
    be assigned simply by filtering records with call_den == 1.

    This function reproduces the same overlap logic used by the
    bootstrap-validated reconstruct_eval_caller() function, but returns
    one effective TP/FP unit per Call(A) denominator contribution.

    For a TP cluster, metadata are taken from the matched call that
    establishes the TP. For an FP cluster, metadata remain those of the
    denominator representative.
    """

    units = []

    # Per SVTYPE:
    # chrom, pos, size, previous_hit, effective_unit_index
    pre_info = {}

    orphan_matches = []

    for r in records:

        typ = str(r["svtype"])
        chrom = str(r["chrom"])
        pos = int(r["pos"])
        length = abs(int(r["svlen"]))
        reads = int(r["reads"])

        if (
            typ not in ("DEL", "INS")
            or length < boot.EVAL_MIN_SV_LEN
            or length > boot.EVAL_MAX_SV_LEN
        ):
            continue

        (
            pre_chr,
            pre_pos,
            pre_size,
            pre_hit,
            pre_unit,
        ) = pre_info.get(
            typ,
            ("", 0, 0, 0, None)
        )

        overlap_branch = False
        should_next = False

        # ----------------------------------------------------
        # INS redundancy / overlap logic
        # ----------------------------------------------------

        if (
            typ == "INS"
            and pre_chr == chrom
            and pos - pre_pos < boot.EVAL_VAR_SD
        ):

            overlap_branch = True

            inner = (
                (
                    length > 0
                    and pre_size > boot.EVAL_VAR_SD * 0.5
                    and length > boot.EVAL_VAR_SD * 0.5
                )
                or length == 0
            )

            if inner and pre_hit == 1:

                if pos + length > pre_pos + pre_size:

                    pre_info[typ] = (
                        chrom,
                        pos,
                        length,
                        1,
                        pre_unit,
                    )

                should_next = True


        # ----------------------------------------------------
        # DEL redundancy / overlap logic
        # ----------------------------------------------------

        elif (
            typ != "INS"
            and pre_chr == chrom
            and (
                pre_pos
                + pre_size
                - pos
                > length * 0.8
            )
            and (
                pre_pos
                + pre_size
                - pos
                > pre_size * 0.8
            )
            and pre_size > boot.EVAL_VAR_SD * 0.5
            and length > boot.EVAL_VAR_SD * 0.5
        ):

            overlap_branch = True

            if pre_hit == 1:

                if pos + length > pre_pos + pre_size:

                    pre_info[typ] = (
                        chrom,
                        pos,
                        length,
                        1,
                        pre_unit,
                    )

                should_next = True


        # Exactly reproduce Eval's early-next behavior
        if should_next:
            continue


        hit = (
            1
            if r["status"] == "TP"
            else 0
        )


        # ----------------------------------------------------
        # New effective caller denominator unit
        # ----------------------------------------------------

        unit_idx = pre_unit

        if not overlap_branch:

            unit_idx = None

            if reads >= boot.EVAL_SUPPORT_THRESHOLD:

                unit_idx = len(units)

                units.append({
                    "CHROM": chrom,
                    "POS": pos,
                    "SVTYPE": typ,
                    "SVLEN": length,
                    "Status": (
                        "TP"
                        if hit == 1
                        else "FP"
                    ),
                })


        # ----------------------------------------------------
        # A later overlapping call can convert the existing
        # effective unit from FP to TP.
        # ----------------------------------------------------

        if (
            hit == 1
            and reads >= boot.EVAL_SUPPORT_THRESHOLD
        ):

            if overlap_branch:

                if unit_idx is None:

                    orphan_matches.append({
                        "CHROM": chrom,
                        "POS": pos,
                        "SVTYPE": typ,
                        "SVLEN": length,
                    })

                else:

                    units[unit_idx]["Status"] = "TP"

                    # Use the matched record's metadata for a
                    # TP effective unit.
                    units[unit_idx]["CHROM"] = chrom
                    units[unit_idx]["POS"] = pos
                    units[unit_idx]["SVTYPE"] = typ
                    units[unit_idx]["SVLEN"] = length


        # Reproduce Eval's previous-record state
        pre_info[typ] = (
            chrom,
            pos,
            length,
            hit,
            unit_idx,
        )


    # --------------------------------------------------------
    # Compare directly with already validated bootstrap arrays
    # --------------------------------------------------------

    (
        _keys,
        call_den,
        match_num,
    ) = boot.reconstruct_eval_caller(
        records
    )

    expected_den = int(
        call_den.sum()
    )

    expected_tp = int(
        match_num.sum()
    )

    observed_den = len(
        units
    )

    observed_tp = sum(
        u["Status"] == "TP"
        for u in units
    )


    if orphan_matches:

        raise RuntimeError(
            "Eval effective-unit reconstruction found "
            f"{len(orphan_matches)} matched overlapping calls "
            "without a denominator cluster. "
            f"First examples: {orphan_matches[:5]}"
        )


    if observed_den != expected_den:

        raise RuntimeError(
            "Eval effective caller denominator mismatch: "
            f"{observed_den} != {expected_den}"
        )


    if observed_tp != expected_tp:

        raise RuntimeError(
            "Eval effective caller TP mismatch: "
            f"{observed_tp} != {expected_tp}"
        )


    return units



def process_evalsvcallers(
    sample,
    caller,
):

    c = CALLER_FILE[
        caller
    ]

    d = (
        ROOT
        / "outputs"
        / sample
        / "evalsvcallers"
        / c
        / "BASELINE"
    )

    tf_path = (
        d
        / f"{c}_converted.TF.vcf"
    )

    audit_path = (
        EVAL_AUDIT_ROOT
        / sample
        / c
        / "BASELINE"
        / "truth_status_support2.tsv"
    )

    require_file(
        tf_path
    )

    require_file(
        audit_path
    )


    # --------------------------------------------------------
    # Existing bootstrap-validated exact calculation
    # --------------------------------------------------------

    exact = (
        boot.load_eval_config(
            ROOT,
            EVAL_AUDIT_ROOT,
            sample,
            caller,
            "BASELINE",
        )
    )


    # ========================================================
    # CALLER SIDE
    # ========================================================

    records = (
        boot.parse_eval_tf(
            tf_path
        )
    )

    units = (
        build_eval_effective_caller_units(
            records
        )
    )


    for unit in units:

        add_row(
            sample=sample,
            caller=caller,
            framework="EvalSVcallers",
            side="caller",
            status=unit["Status"],
            chrom=unit["CHROM"],
            pos=unit["POS"],
            svtype=unit["SVTYPE"],
            svlen=unit["SVLEN"],
            source=str(
                tf_path
            ),
        )


    # ========================================================
    # TRUTH SIDE
    # ========================================================

    full_truth_records = (
        boot.read_eval_full_truth(
            ROOT,
            sample
        )
    )

    (
        truth_keys,
        truth_status,
        truth_types,
    ) = (
        boot.build_eval_truth_status(
            ROOT,
            sample,
            audit_path,
        )
    )


    if len(
        full_truth_records
    ) != len(
        truth_status
    ):

        raise RuntimeError(
            "Eval truth array lengths do not match."
        )


    for i, rec in enumerate(
        full_truth_records
    ):

        status = (
            "TP"
            if int(
                truth_status[i]
            ) == 1
            else "FN"
        )

        add_row(
            sample=sample,
            caller=caller,
            framework="EvalSVcallers",
            side="truth",
            status=status,
            chrom=rec["chrom"],
            pos=rec["pos"],
            svtype=rec["svtype"],
            svlen=rec["svlen"],
            source=str(
                audit_path
            ),
        )


    # ========================================================
    # EXACT METRIC VALIDATION
    # ========================================================

    eval_rows = [
        r
        for r in ALL_ROWS
        if (
            r["Sample"] == sample
            and r["Caller"] == caller
            and r["Framework"] == "EvalSVcallers"
        )
    ]

    caller_rows = [
        r
        for r in eval_rows
        if r["Side"] == "caller"
    ]

    truth_rows = [
        r
        for r in eval_rows
        if r["Side"] == "truth"
    ]


    ctp = sum(
        r["Status"] == "TP"
        for r in caller_rows
    )

    cfp = sum(
        r["Status"] == "FP"
        for r in caller_rows
    )

    ttp = sum(
        r["Status"] == "TP"
        for r in truth_rows
    )

    tfn = sum(
        r["Status"] == "FN"
        for r in truth_rows
    )


    p = (
        ctp / (ctp + cfp)
        if (ctp + cfp)
        else 0.0
    )

    r = (
        ttp / (ttp + tfn)
        if (ttp + tfn)
        else 0.0
    )


    if not math.isclose(
        p,
        exact["P"],
        abs_tol=1e-12,
    ):

        raise RuntimeError(
            f"Eval precision validation failed: "
            f"{sample}/{caller}: "
            f"{p} != {exact['P']}"
        )


    if not math.isclose(
        r,
        exact["R"],
        abs_tol=1e-12,
    ):

        raise RuntimeError(
            f"Eval recall validation failed: "
            f"{sample}/{caller}: "
            f"{r} != {exact['R']}"
        )




# ============================================================
# 11. PROCESS ALL 30 BASELINE GROUPS
# ============================================================

for sample in SAMPLES:

    for caller in CALLERS:

        print()
        print(
            "=" * 70
        )

        print(
            sample,
            caller
        )

        print(
            "=" * 70
        )

        print(
            "  Truvari..."
        )

        process_truvari(
            sample,
            caller
        )

        print(
            "  SVbenchmark..."
        )

        process_svbenchmark(
            sample,
            caller
        )

        print(
            "  EvalSVcallers..."
        )

        process_evalsvcallers(
            sample,
            caller
        )


# ============================================================
# 12. VARIANT-LEVEL MASTER TABLE
# ============================================================

variant_df = pd.DataFrame(
    ALL_ROWS
)

if variant_df.empty:

    raise RuntimeError(
        "No variant rows were generated."
    )


variant_df["Size_bin"] = (
    pd.Categorical(
        variant_df["Size_bin"],
        categories=SIZE_ORDER,
        ordered=True,
    )
)


variant_df = (
    variant_df.sort_values(
        [
            "Sample",
            "Caller",
            "Framework",
            "Side",
            "SVTYPE",
            "Size_bin",
            "CHROM",
            "POS",
        ]
    )
    .reset_index(
        drop=True
    )
)


variant_file = (
    OUTDIR
    / "TP_FP_FN_variant_level.csv"
)

variant_df.to_csv(
    variant_file,
    index=False
)


# ============================================================
# 13. GENERIC AGGREGATION
# ============================================================

BASE_GROUP = [
    "Sample",
    "Caller",
    "Framework",
    "Side",
]


def make_aggregate(
    strata,
    output_name,
):

    group_cols = (
        BASE_GROUP
        + strata
        + [
            "Status"
        ]
    )

    out = (
        variant_df
        .groupby(
            group_cols,
            observed=True,
        )
        .size()
        .reset_index(
            name="Count"
        )
    )


    denominator_cols = (
        BASE_GROUP
        + strata
    )


    out[
        "Stratum_total"
    ] = (
        out
        .groupby(
            denominator_cols,
            observed=True,
        )[
            "Count"
        ]
        .transform(
            "sum"
        )
    )


    out[
        "Status_proportion"
    ] = (
        out["Count"]
        / out[
            "Stratum_total"
        ]
    )


    path = (
        OUTDIR
        / output_name
    )

    out.to_csv(
        path,
        index=False
    )

    return out


# ============================================================
# 14. AGGREGATED TABLES
# ============================================================

by_svtype = (
    make_aggregate(
        strata=[
            "SVTYPE"
        ],
        output_name=(
            "TP_FP_FN_by_SVTYPE.csv"
        ),
    )
)


by_size = (
    make_aggregate(
        strata=[
            "Size_bin"
        ],
        output_name=(
            "TP_FP_FN_by_size_bin.csv"
        ),
    )
)


by_type_size = (
    make_aggregate(
        strata=[
            "SVTYPE",
            "Size_bin",
        ],
        output_name=(
            "TP_FP_FN_by_SVTYPE_and_size.csv"
        ),
    )
)


# ============================================================
# 15. OVERALL TP / FP / FN SUMMARY
# ============================================================

summary_rows = []


for (
    sample,
    caller,
    framework,
), g in (
    variant_df.groupby(
        [
            "Sample",
            "Caller",
            "Framework",
        ],
        observed=True,
    )
):

    cg = g[
        g["Side"]
        == "caller"
    ]

    tg = g[
        g["Side"]
        == "truth"
    ]


    caller_tp = int(
        (
            cg["Status"]
            == "TP"
        ).sum()
    )

    caller_fp = int(
        (
            cg["Status"]
            == "FP"
        ).sum()
    )

    truth_tp = int(
        (
            tg["Status"]
            == "TP"
        ).sum()
    )

    truth_fn = int(
        (
            tg["Status"]
            == "FN"
        ).sum()
    )


    precision = (
        caller_tp
        / (
            caller_tp
            + caller_fp
        )
        if (
            caller_tp
            + caller_fp
        )
        else 0.0
    )


    recall = (
        truth_tp
        / (
            truth_tp
            + truth_fn
        )
        if (
            truth_tp
            + truth_fn
        )
        else 0.0
    )


    f1 = (
        2
        * precision
        * recall
        / (
            precision
            + recall
        )
        if (
            precision
            + recall
        )
        else 0.0
    )


    summary_rows.append({
        "Sample": sample,
        "Caller": caller,
        "Framework": framework,
        "Caller_TP": caller_tp,
        "Caller_FP": caller_fp,
        "Truth_TP": truth_tp,
        "Truth_FN": truth_fn,
        "Precision": precision,
        "Recall": recall,
        "F1": f1,
        "FP_rate_caller_side": (
            1.0
            - precision
        ),
        "FN_rate_truth_side": (
            1.0
            - recall
        ),
    })


summary = pd.DataFrame(
    summary_rows
)

summary = summary.sort_values(
    [
        "Sample",
        "Framework",
        "Caller",
    ]
).reset_index(
    drop=True
)


summary_file = (
    OUTDIR
    / "TP_FP_FN_summary.csv"
)

summary.to_csv(
    summary_file,
    index=False
)


# ============================================================
# 16. REVIEWER-FOCUSED ERROR RATES BY SVTYPE
# ============================================================

review_rows = []


for (
    sample,
    caller,
    framework,
    svtype,
), g in (
    variant_df.groupby(
        [
            "Sample",
            "Caller",
            "Framework",
            "SVTYPE",
        ],
        observed=True,
    )
):

    cg = g[
        g["Side"]
        == "caller"
    ]

    tg = g[
        g["Side"]
        == "truth"
    ]


    ctp = int(
        (
            cg["Status"]
            == "TP"
        ).sum()
    )

    cfp = int(
        (
            cg["Status"]
            == "FP"
        ).sum()
    )

    ttp = int(
        (
            tg["Status"]
            == "TP"
        ).sum()
    )

    tfn = int(
        (
            tg["Status"]
            == "FN"
        ).sum()
    )


    review_rows.append({
        "Sample": sample,
        "Caller": caller,
        "Framework": framework,
        "SVTYPE": svtype,
        "Caller_total": (
            ctp
            + cfp
        ),
        "Caller_TP": ctp,
        "Caller_FP": cfp,
        "FP_rate": (
            cfp
            / (
                ctp
                + cfp
            )
            if (
                ctp
                + cfp
            )
            else np.nan
        ),
        "Truth_total": (
            ttp
            + tfn
        ),
        "Truth_TP": ttp,
        "Truth_FN": tfn,
        "FN_rate": (
            tfn
            / (
                ttp
                + tfn
            )
            if (
                ttp
                + tfn
            )
            else np.nan
        ),
    })


review_df = pd.DataFrame(
    review_rows
)

review_df.to_csv(
    OUTDIR
    / "reviewer_error_rates_by_SVTYPE.csv",
    index=False
)


# ============================================================
# 17. REVIEWER-FOCUSED ERROR RATES BY SVTYPE + SIZE
# ============================================================

review_size_rows = []


for (
    sample,
    caller,
    framework,
    svtype,
    sz,
), g in (
    variant_df.groupby(
        [
            "Sample",
            "Caller",
            "Framework",
            "SVTYPE",
            "Size_bin",
        ],
        observed=True,
    )
):

    cg = g[
        g["Side"]
        == "caller"
    ]

    tg = g[
        g["Side"]
        == "truth"
    ]


    ctp = int(
        (
            cg["Status"]
            == "TP"
        ).sum()
    )

    cfp = int(
        (
            cg["Status"]
            == "FP"
        ).sum()
    )

    ttp = int(
        (
            tg["Status"]
            == "TP"
        ).sum()
    )

    tfn = int(
        (
            tg["Status"]
            == "FN"
        ).sum()
    )


    review_size_rows.append({
        "Sample": sample,
        "Caller": caller,
        "Framework": framework,
        "SVTYPE": svtype,
        "Size_bin": sz,
        "Caller_total": (
            ctp
            + cfp
        ),
        "Caller_TP": ctp,
        "Caller_FP": cfp,
        "FP_rate": (
            cfp
            / (
                ctp
                + cfp
            )
            if (
                ctp
                + cfp
            )
            else np.nan
        ),
        "Truth_total": (
            ttp
            + tfn
        ),
        "Truth_TP": ttp,
        "Truth_FN": tfn,
        "FN_rate": (
            tfn
            / (
                ttp
                + tfn
            )
            if (
                ttp
                + tfn
            )
            else np.nan
        ),
    })


review_size_df = pd.DataFrame(
    review_size_rows
)

review_size_df.to_csv(
    OUTDIR
    / (
        "reviewer_error_rates_"
        "by_SVTYPE_and_size.csv"
    ),
    index=False
)


# ============================================================
# 18. FINAL VALIDATION
# ============================================================

expected_groups = (
    len(SAMPLES)
    * len(CALLERS)
    * len(FRAMEWORKS)
)

actual_groups = len(
    summary
)

if actual_groups != expected_groups:

    raise RuntimeError(
        f"Expected "
        f"{expected_groups} groups, "
        f"found {actual_groups}"
    )


if (
    variant_df["SVLEN"]
    < 50
).any():

    raise RuntimeError(
        "Found SVLEN < 50."
    )


if not set(
    variant_df["SVTYPE"]
).issubset({
    "DEL",
    "INS",
}):

    raise RuntimeError(
        "Unexpected SVTYPE."
    )


validation_file = (
    OUTDIR
    / "TP_FP_FN_VALIDATION.txt"
)

with open(
    validation_file,
    "w"
) as out:

    out.write(
        "DEFAULT TP/FP/FN CHARACTERIZATION\n"
    )

    out.write(
        "=================================\n"
    )

    out.write(
        f"Expected groups : "
        f"{expected_groups}\n"
    )

    out.write(
        f"Observed groups : "
        f"{actual_groups}\n"
    )

    out.write(
        f"Variant rows    : "
        f"{len(variant_df)}\n"
    )

    out.write(
        "SVTYPEs        : DEL, INS\n"
    )

    out.write(
        "Minimum SVLEN  : 50 bp\n"
    )

    out.write(
        "EvalSVcallers  : "
        "exact bootstrap-validated "
        "denominator reconstruction\n"
    )

    out.write(
        "STATUS         : OK\n"
    )


# ============================================================
# 19. TERMINAL SUMMARY
# ============================================================

print()
print(
    "=" * 70
)

print(
    "CHARACTERIZATION FINISHED"
)

print(
    "=" * 70
)

print(
    f"Groups       : "
    f"{actual_groups} / "
    f"{expected_groups}"
)

print(
    f"Variant rows : "
    f"{len(variant_df)}"
)

print()

print(
    "Outputs:"
)

for path in [

    variant_file,

    OUTDIR
    / "TP_FP_FN_by_SVTYPE.csv",

    OUTDIR
    / "TP_FP_FN_by_size_bin.csv",

    OUTDIR
    / (
        "TP_FP_FN_by_"
        "SVTYPE_and_size.csv"
    ),

    summary_file,

    OUTDIR
    / (
        "reviewer_error_rates_"
        "by_SVTYPE.csv"
    ),

    OUTDIR
    / (
        "reviewer_error_rates_"
        "by_SVTYPE_and_size.csv"
    ),

    validation_file,

]:

    print(
        path
    )

print()
print(
    "STATUS: OK"
)
