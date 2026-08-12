#!/usr/bin/env python3
"""
Generate:
  - Table S5 cross-framework size distribution
  - Table 1 representative HG002 loci

Inputs:
  <root>/cross_framework_characterization/
      variant_characteristics_nearest_truth.csv
      agreement_group_size_counts.csv

Representative-locus selection follows the manuscript method:
within each predefined target status pattern, select the variant closest to
the group median characteristics after scaling feature distances by IQR.
Euclidean distance is used in the IQR-scaled feature space. If an IQR is zero,
a scale of 1 is used for that feature. Ties are resolved deterministically by
chromosome, POS, then SVLEN.

The nearest same-type truth variant is descriptive only and is not assumed to
be the truth match selected internally by any framework.
"""
from __future__ import annotations
from pathlib import Path
import argparse
import math
import numpy as np
import pandas as pd

SIZE_ORDER = ["50–99 bp", "100–499 bp", "500–999 bp", "1–9.9 kb", "≥10 kb"]
GROUP_ORDER = ["ALL_TP", "TWO_TP", "ONE_TP"]
GROUP_LABEL = {
    "ALL_TP": "All three",
    "TWO_TP": "Two frameworks",
    "ONE_TP": "One framework",
}

TARGETS = [
    {
        "Example": "Concordant control",
        "Sample": "HG002", "Caller": "Manta", "SVTYPE": "DEL",
        "Truvari_status": "TP", "SVBenchmark_status": "TP", "EvalSVCallers_status": "TP",
    },
    {
        "Example": "Discordant with poorer geometric agreement",
        "Sample": "HG002", "Caller": "Manta", "SVTYPE": "DEL",
        "Truvari_status": "FP", "SVBenchmark_status": "TP", "EvalSVCallers_status": "FP",
    },
    {
        "Example": "EvalSVcallers-specific TP despite strong geometric agreement",
        "Sample": "HG002", "Caller": "Delly", "SVTYPE": "DEL",
        "Truvari_status": "NONE", "SVBenchmark_status": "NONE", "EvalSVCallers_status": "TP",
    },
    {
        "Example": "EvalSVcallers-specific INS TP despite close position/size agreement",
        "Sample": "HG002", "Caller": "GRIDSS", "SVTYPE": "INS",
        "Truvari_status": "FP", "SVBenchmark_status": "FP", "EvalSVCallers_status": "TP",
    },
]

ARCHIVED = [
    ("Manta", "chr1", 1598413, "DEL", 167),
    ("Manta", "chr19", 4511539, "DEL", 198),
    ("Delly", "chr11", 48734742, "DEL", 2182),
    ("GRIDSS", "chr13", 77890840, "INS", 58),
]

def natural_chrom_key(chrom: str):
    s = str(chrom).replace("chr", "")
    try:
        return (0, int(s))
    except Exception:
        return (1, s)

def choose_representative(g: pd.DataFrame, svtype: str) -> pd.Series:
    if svtype == "DEL":
        feats = ["Breakpoint_displacement", "Size_ratio", "Reciprocal_overlap_DEL"]
    else:
        feats = ["Breakpoint_displacement", "Absolute_size_difference", "Size_ratio"]

    x = g[feats].apply(pd.to_numeric, errors="coerce").copy()
    usable = [c for c in feats if x[c].notna().any()]
    if not usable:
        raise RuntimeError("No usable characterization features in target group.")

    x = x[usable]
    med = x.median(skipna=True)
    q1 = x.quantile(0.25)
    q3 = x.quantile(0.75)
    iqr = (q3 - q1).replace(0, 1.0).fillna(1.0)

    # Missing values are penalized by replacing them with the group median,
    # which contributes zero distance for an unavailable feature. The target
    # patterns used in the manuscript have the relevant features available.
    z = ((x.fillna(med) - med) / iqr).astype(float)
    dist = np.sqrt((z ** 2).sum(axis=1))

    ranked = g.copy()
    ranked["_distance"] = dist
    ranked["_chrkey"] = ranked["CHROM"].map(natural_chrom_key)
    ranked = ranked.sort_values(
        ["_distance", "_chrkey", "POS", "SVLEN"],
        kind="mergesort"
    )
    return ranked.iloc[0]

def make_table_s5(size_counts: pd.DataFrame):
    d = size_counts.copy()
    d = d[d["Agreement_group"].isin(GROUP_ORDER)].copy()
    d["TP agreement"] = d["Agreement_group"].map(GROUP_LABEL)
    d["Size_bin"] = pd.Categorical(d["Size_bin"], SIZE_ORDER, ordered=True)
    d["N"] = pd.to_numeric(d["N"], errors="raise").astype(int)

    keys = ["Sample", "Caller", "SVTYPE", "Agreement_group", "TP agreement"]
    totals = d.groupby(keys, observed=True)["N"].sum().rename("Group total (n)").reset_index()
    d = d.merge(totals, on=keys, how="left")
    d["Percent"] = np.where(
        d["Group total (n)"] > 0,
        100.0 * d["N"] / d["Group total (n)"],
        np.nan
    )

    long = d[
        ["Sample", "Caller", "SVTYPE", "TP agreement", "Size_bin", "N", "Group total (n)", "Percent"]
    ].copy()
    long["Size_bin"] = long["Size_bin"].astype(str)

    long["cell"] = long.apply(
        lambda r: f"{int(r['N'])} ({r['Percent']:.1f}%)", axis=1
    )
    wide = long.pivot_table(
        index=["Sample", "Caller", "SVTYPE", "TP agreement", "Group total (n)"],
        columns="Size_bin",
        values="cell",
        aggfunc="first",
        observed=True,
    ).reset_index()

    for c in SIZE_ORDER:
        if c not in wide.columns:
            wide[c] = "0 (0.0%)"

    wide = wide[
        ["Sample", "Caller", "SVTYPE", "TP agreement", "Group total (n)", *SIZE_ORDER]
    ]

    # Stable order.
    sample_order = {"HG002": 0, "NA12878": 1}
    caller_order = {"Manta":0, "Delly":1, "Lumpy":2, "GRIDSS":3, "Wham":4}
    group_order = {"All three":0, "Two frameworks":1, "One framework":2}
    wide["_s"] = wide["Sample"].map(sample_order)
    wide["_c"] = wide["Caller"].map(caller_order)
    wide["_g"] = wide["TP agreement"].map(group_order)
    wide = wide.sort_values(["_s","_c","SVTYPE","_g"]).drop(columns=["_s","_c","_g"])
    return long.drop(columns=["cell"]), wide

def make_table1(detail: pd.DataFrame):
    selected = []
    for t in TARGETS:
        mask = np.ones(len(detail), dtype=bool)
        for k, v in t.items():
            if k == "Example":
                continue
            mask &= detail[k].astype(str).eq(str(v)).to_numpy()
        g = detail.loc[mask].copy()
        if g.empty:
            raise RuntimeError(f"No variants found for target: {t}")
        row = choose_representative(g, t["SVTYPE"])
        selected.append((t["Example"], row))

    out_rows = []
    for example, r in selected:
        statuses = [r["Truvari_status"], r["SVBenchmark_status"], r["EvalSVCallers_status"]]
        n_tp = sum(x == "TP" for x in statuses)
        if n_tp == 3:
            support = "ALL_THREE"
        elif statuses == ["FP","TP","FP"]:
            support = "SVBENCHMARK_ONLY"
        elif statuses[2] == "TP" and statuses[0] != "TP" and statuses[1] != "TP":
            support = "EVAL_ONLY"
        else:
            support = f"{n_tp}_TP"

        out_rows.append({
            "Example": example,
            "Sample": r["Sample"],
            "Caller": r["Caller"],
            "CHROM": r["CHROM"],
            "POS": int(r["POS"]),
            "SVTYPE": r["SVTYPE"],
            "SVLEN": int(r["SVLEN"]),
            "Truvari": r["Truvari_status"],
            "SVbenchmark": r["SVBenchmark_status"],
            "EvalSVcallers": r["EvalSVCallers_status"],
            "Nearest_truth_POS": int(r["Nearest_truth_POS"]) if pd.notna(r["Nearest_truth_POS"]) else np.nan,
            "Nearest_truth_SVLEN": int(r["Nearest_truth_SVLEN"]) if pd.notna(r["Nearest_truth_SVLEN"]) else np.nan,
            "Breakpoint_displacement_bp": r["Breakpoint_displacement"],
            "Absolute_size_difference_bp": r["Absolute_size_difference"],
            "Size_ratio": r["Size_ratio"],
            "Reciprocal_overlap": r["Reciprocal_overlap_DEL"] if r["SVTYPE"] == "DEL" else np.nan,
            "TP_support_pattern": support,
            "Exact_status_pattern": "_".join(statuses),
            "Median_IQR_scaled_distance": float(r["_distance"]),
        })
    return pd.DataFrame(out_rows)

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", type=Path, required=True)
    ap.add_argument("--output-dir", type=Path, default=None)
    ap.add_argument("--validate-archived-manuscript", action="store_true")
    ap.add_argument("--strict-archive", action="store_true",
                    help="Exit non-zero if the four representative loci differ from archived manuscript loci.")
    args = ap.parse_args()

    root = args.root.expanduser().resolve()
    char_dir = root / "cross_framework_characterization"
    detail_file = char_dir / "variant_characteristics_nearest_truth.csv"
    size_file = char_dir / "agreement_group_size_counts.csv"
    outdir = args.output_dir.expanduser().resolve() if args.output_dir else root / "tables"
    outdir.mkdir(parents=True, exist_ok=True)

    detail = pd.read_csv(detail_file)
    size_counts = pd.read_csv(size_file)

    long, wide = make_table_s5(size_counts)
    table1 = make_table1(detail)

    long_path = outdir / "Table_S5_cross_framework_size_distribution_long.csv"
    wide_path = outdir / "Table_S5_cross_framework_size_distribution_FINAL.csv"
    t1_path = outdir / "Table1_representative_discordant_loci.csv"
    qc_path = outdir / "Table1_representative_selection_validation.txt"

    long.to_csv(long_path, index=False)
    wide.to_csv(wide_path, index=False)
    table1.to_csv(t1_path, index=False)

    lines = ["Representative-locus validation", "================================", ""]
    observed = [
        (str(r.Caller), str(r.CHROM), int(r.POS), str(r.SVTYPE), int(r.SVLEN))
        for r in table1.itertuples()
    ]
    if args.validate_archived_manuscript:
        ok = observed == ARCHIVED
        lines += [
            f"Archived expected loci: {ARCHIVED}",
            f"Observed loci:          {observed}",
            f"STATUS: {'OK' if ok else 'MISMATCH'}",
        ]
        if args.strict_archive and not ok:
            qc_path.write_text("\n".join(lines) + "\n", encoding="utf-8")
            raise SystemExit("Representative-locus archive validation failed.")
    else:
        lines.append("Archive validation not requested.")

    qc_path.write_text("\n".join(lines) + "\n", encoding="utf-8")

    print(long_path)
    print(wide_path)
    print(t1_path)
    print(qc_path)

if __name__ == "__main__":
    main()
