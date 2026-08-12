#!/usr/bin/env python3
"""Combine per-sample preprocessing QC counts into Supplementary Table S4."""
from pathlib import Path
import argparse
import pandas as pd

ap = argparse.ArgumentParser()
ap.add_argument("--root", type=Path, required=True)
ap.add_argument("--output", type=Path, default=None)
args = ap.parse_args()

root = args.root.expanduser().resolve()
qcdir = root / "preprocessing_qc"
files = [qcdir / "HG002_caller_preprocessing_counts.tsv",
         qcdir / "NA12878_caller_preprocessing_counts.tsv"]

missing = [str(x) for x in files if not x.is_file()]
if missing:
    raise FileNotFoundError("Missing preprocessing QC files: " + ", ".join(missing))

df = pd.concat([pd.read_csv(x, sep="\t") for x in files], ignore_index=True)

caller_order = ["manta", "delly", "lumpy", "gridss", "wham"]
sample_order = ["HG002", "NA12878"]
df["Sample"] = pd.Categorical(df["Sample"], sample_order, ordered=True)
df["Caller"] = pd.Categorical(df["Caller"], caller_order, ordered=True)
df = df.sort_values(["Sample", "Caller"]).reset_index(drop=True)
df["Caller"] = df["Caller"].astype(str).replace({
    "manta":"Manta", "delly":"Delly", "lumpy":"Lumpy",
    "gridss":"GRIDSS", "wham":"Wham"
})
df["Sample"] = df["Sample"].astype(str)

out = args.output.expanduser().resolve() if args.output else root / "tables" / "Table_S4_preprocessing_counts.csv"
out.parent.mkdir(parents=True, exist_ok=True)
df.to_csv(out, index=False)
print(out)
