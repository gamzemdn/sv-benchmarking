#!/usr/bin/env python3
from __future__ import annotations
from pathlib import Path
import argparse
import pandas as pd

EXPECTED_UNIVERSE = {
    ("HG002","manta"):7232, ("HG002","delly"):3458, ("HG002","lumpy"):1081,
    ("HG002","gridss"):3147, ("HG002","wham"):2074,
    ("NA12878","manta"):7062, ("NA12878","delly"):14673, ("NA12878","lumpy"):5962,
    ("NA12878","gridss"):3405, ("NA12878","wham"):3213,
}
EXPECTED_LOCI = [
    ("Manta","chr1",1598413,"DEL",167),
    ("Manta","chr19",4511539,"DEL",198),
    ("Delly","chr11",48734742,"DEL",2182),
    ("GRIDSS","chr13",77890840,"INS",58),
]

ap = argparse.ArgumentParser()
ap.add_argument("--root", type=Path, required=True)
ap.add_argument("--allow-missing", action="store_true",
                help="Report missing optional artifacts without failing.")
args = ap.parse_args()
root = args.root.expanduser().resolve()
lines = []
fail = 0

def check(label, ok, detail=""):
    global fail
    state = "OK" if ok else "FAIL"
    lines.append(f"[{state}] {label}" + (f" — {detail}" if detail else ""))
    if not ok:
        fail += 1

def optional(label, path):
    if path.exists():
        lines.append(f"[OK] {label} — {path}")
        return True
    lines.append(f"[{'WARN' if args.allow_missing else 'FAIL'}] {label} missing — {path}")
    if not args.allow_missing:
        global fail
        fail += 1
    return False

# Master systematic sensitivity table.
master = root / "metric_tables" / "revision_sensitivity_master_long.csv"
if optional("Sensitivity master", master):
    df = pd.read_csv(master)
    check("Sensitivity master row count", len(df)==430, f"observed={len(df)}, expected=430")
    counts = df.groupby("Framework").size().to_dict()
    for fw, exp in [("Truvari",170),("SVbenchmark",170),("EvalSVcallers",90)]:
        check(f"{fw} sensitivity rows", int(counts.get(fw,0))==exp,
              f"observed={int(counts.get(fw,0))}, expected={exp}")

# Variant bootstrap.
boot = root / "variant_bootstrap" / "paired_variant_bootstrap_deltaF1.csv"
if optional("Paired variant bootstrap", boot):
    b = pd.read_csv(boot)
    check("Bootstrap comparison count", len(b)==400, f"observed={len(b)}, expected=400")
    support_col = next((c for c in ["CI_excludes_zero","Bootstrap_supported","supported"] if c in b.columns), None)
    if support_col:
        s = b[support_col]
        if s.dtype == object:
            n = s.astype(str).str.lower().isin(["true","1","yes","supported"]).sum()
        else:
            n = s.astype(bool).sum()
        check("Bootstrap-supported comparisons", int(n)==323, f"observed={int(n)}, expected=323")
    else:
        lines.append("[WARN] Bootstrap support column not recognized; row count only validated.")

# Unified universe.
uqc = root / "unified_universe" / "unified_universe_QC.csv"
if optional("Unified-universe QC", uqc):
    q = pd.read_csv(uqc)
    obs_total = int(q["Universe_size"].sum())
    check("Unified-universe total", obs_total==51307, f"observed={obs_total}, expected=51307")
    for (s,c), exp in EXPECTED_UNIVERSE.items():
        hit = q[(q["Sample"]==s) & (q["Caller"].astype(str).str.lower()==c)]
        obs = int(hit.iloc[0]["Universe_size"]) if len(hit)==1 else -1
        check(f"Universe {s}/{c}", obs==exp, f"observed={obs}, expected={exp}")

detail = root / "cross_framework_characterization" / "variant_characteristics_nearest_truth.csv"
if optional("Cross-framework detailed table", detail):
    d = pd.read_csv(detail)
    check("Cross-framework detailed row count", len(d)==51307, f"observed={len(d)}, expected=51307")

# Table 1.
t1 = root / "tables" / "Table1_representative_discordant_loci.csv"
if optional("Representative-loci table", t1):
    t = pd.read_csv(t1)
    obs = [(str(r.Caller),str(r.CHROM),int(r.POS),str(r.SVTYPE),int(r.SVLEN)) for r in t.itertuples()]
    check("Representative loci count", len(obs)==4, f"observed={len(obs)}, expected=4")
    check("Representative loci match archived manuscript", obs==EXPECTED_LOCI,
          f"observed={obs}")

# Table S5.
s5 = root / "tables" / "Table_S5_cross_framework_size_distribution_FINAL.csv"
optional("Table S5", s5)

# Error characterization.
err = root / "tp_fp_fn_characterization" / "TP_FP_FN_summary.csv"
if optional("Baseline TP/FP/FN summary", err):
    e = pd.read_csv(err)
    # summary structure can vary; only require non-empty.
    check("Baseline TP/FP/FN summary non-empty", len(e)>0, f"rows={len(e)}")

# Figures.
for label, candidates in [
    ("Parameter sensitivity figure", [
        root/"revision_figures"/"Figure_Parameter_Sensitivity_Revision.png",
        root/"figures"/"Figure_Parameter_Sensitivity_Revision.png",
    ]),
    ("Figure S1", [
        root/"figures"/"error_characterization"/"Figure_S1_caller_side_FP_by_SVTYPE.png",
        root/"figures"/"error_characterization"/"Figure_S1_caller_side_FP_by_SVTYPE_and_size.png",
    ]),
    ("Figure S2", [
        root/"figures"/"error_characterization"/"Figure_S2_truth_FN_by_SVTYPE_and_size.png",
        root/"figures"/"error_characterization"/"Figure_S2_truth_side_FN_by_SVTYPE_and_size.png",
    ]),
    ("Figure S9", [root/"figures"/"cross_framework"/"Figure_S9_DEL_variant_characteristics.png"]),
    ("Figure S10", [root/"figures"/"cross_framework"/"Figure_S10_INS_variant_characteristics.png"]),
]:
    exists = next((p for p in candidates if p.exists()), None)
    if exists:
        lines.append(f"[OK] {label} — {exists}")
    else:
        state = "WARN" if args.allow_missing else "FAIL"
        lines.append(f"[{state}] {label} missing")
        if not args.allow_missing:
            fail += 1

report = root / "REVISION_VALIDATION_REPORT.txt"
report.write_text("\n".join(lines) + f"\n\nTOTAL FAILURES: {fail}\n", encoding="utf-8")
print(report)
print("\n".join(lines))
print(f"\nTOTAL FAILURES: {fail}")
raise SystemExit(1 if fail else 0)
