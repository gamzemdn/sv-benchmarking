#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
FINAL paired variant-level bootstrap for the URDUN parameter-sensitivity revision.

Design
------
For each Sample × Caller × Framework group:
  1) Caller-side variant outcomes are resampled WITH REPLACEMENT to estimate precision.
  2) Truth-side variant outcomes are independently resampled WITH REPLACEMENT to estimate recall.
  3) The SAME caller-side draw and SAME truth-side draw are applied to BASELINE and all
     alternative configurations (paired bootstrap across configurations).
  4) F1 is recomputed for each bootstrap iteration.
  5) Delta F1 = F1_alt - F1_baseline is summarized by its 2.5th and 97.5th percentiles.

This fixes the previous SVbenchmark problem: SVbenchmark uses different detected-variant
numerators on the caller side (PTP) and truth side (DTP), so recall must NOT be reconstructed
from PTP.
"""

from __future__ import annotations

import argparse
import gzip
import hashlib
import math
import os
import re
import shlex
import subprocess
from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd

SAMPLES = ["HG002", "NA12878"]
CALLERS = ["Manta", "Delly", "Lumpy", "GRIDSS", "Wham"]
FRAMEWORKS = ["Truvari", "SVbenchmark", "EvalSVcallers"]
CALLER_FILE = {
    "Manta": "manta", "Delly": "delly", "Lumpy": "lumpy",
    "GRIDSS": "gridss", "Wham": "wham",
}

EVAL_SUPPORT_THRESHOLD = 2
EVAL_MIN_SV_LEN = 50
EVAL_MAX_SV_LEN = 2_000_000
EVAL_VAR_SD = 125
EXPECTED_EVAL_SHA256 = "e63661f68ec91283c7d2e8c9dc15c4e26c1a9ef0fcfbbfaf49844ed5f2c12fb6"


def open_text(path: Path):
    return gzip.open(path, "rt", errors="replace") if str(path).endswith(".gz") else open(path, "r", errors="replace")


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def info_value(info: str, key: str):
    m = re.search(r"(?:^|;)" + re.escape(key) + r"=([^;]+)", info)
    return m.group(1) if m else None


def parse_int(value, default=0):
    if value is None:
        return default
    try:
        return int(float(str(value).split(",")[0]))
    except Exception:
        return default


def scalar_f1(p: float, r: float) -> float:
    return 2.0 * p * r / (p + r) if p + r > 0 else 0.0


def f1_array(p, r):
    den = p + r
    return np.divide(2.0 * p * r, den, out=np.zeros_like(den, dtype=float), where=den > 0)


def trunc_1dp_percent(num: int, den: int) -> float:
    return 0.0 if den <= 0 else math.floor((num / den) * 1000.0 + 1e-12) / 10.0


def read_master(path: Path) -> pd.DataFrame:
    df = pd.read_csv(path)
    required = {"Sample", "Framework", "Caller", "Configuration", "Parameter", "Parameter_value", "Config_order", "F1", "Baseline_F1", "Delta_F1"}
    missing = required - set(df.columns)
    if missing:
        raise RuntimeError(f"Master table missing columns: {sorted(missing)}")
    return df


def get_group(master, sample, framework, caller):
    x = master[(master["Sample"] == sample) & (master["Framework"] == framework) & (master["Caller"] == caller)].copy()
    if x.empty:
        raise RuntimeError(f"No master rows for {sample}/{framework}/{caller}")
    x = x.sort_values("Config_order").reset_index(drop=True)
    if (x["Configuration"] == "BASELINE").sum() != 1:
        raise RuntimeError(f"Expected exactly one BASELINE in {sample}/{framework}/{caller}")
    return x


def vcf_key(line: str):
    p = line.rstrip("\n").split("\t")
    if len(p) < 8:
        return None
    chrom, pos, vid, ref, alt = p[0], int(p[1]), p[2], p[3], p[4]
    info = p[7]
    svtype = info_value(info, "SVTYPE") or "NA"
    svlen = info_value(info, "SVLEN")
    end = info_value(info, "END")
    if svlen is not None:
        try:
            svlen = abs(int(str(svlen).split(",")[0]))
        except Exception:
            pass
    return (chrom, pos, vid, ref, alt, svtype, svlen, end)


def read_vcf_keys(path: Path):
    keys = []
    with open_text(path) as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            k = vcf_key(line)
            if k is not None:
                keys.append(k)
    return keys


def assert_unique(keys, context):
    c = Counter(keys)
    dup = [k for k, n in c.items() if n > 1]
    if dup:
        raise RuntimeError(f"{context}: {len(dup)} duplicate variant keys detected; example {dup[:2]}")


def make_partition(keys_tp, keys_neg, context):
    all_keys = list(keys_tp) + list(keys_neg)
    assert_unique(all_keys, context)
    status = {k: 1 for k in keys_tp}
    for k in keys_neg:
        if k in status:
            raise RuntimeError(f"{context}: variant appears in both classes: {k}")
        status[k] = 0
    return all_keys, status


def align_status_to_baseline(base_keys, cur_keys, cur_status, context):
    if set(base_keys) != set(cur_keys):
        b, c = set(base_keys), set(cur_keys)
        raise RuntimeError(f"{context}: universe differs from BASELINE (missing={len(b-c)}, extra={len(c-b)})")
    return np.array([cur_status[k] for k in base_keys], dtype=np.int8)


# ----------------------------- Truvari -------------------------------------

def load_truvari_config(root, sample, caller, config):
    c = CALLER_FILE[caller]
    d = root / "outputs" / sample / "truvari" / c / config
    tp_call, fp = d / "tp-call.vcf", d / "fp.vcf"
    tp_base, fn = d / "tp-base.vcf", d / "fn.vcf"
    for p in (tp_call, fp, tp_base, fn):
        if not p.is_file():
            raise FileNotFoundError(p)
    tc, fpk, tb, fnk = map(read_vcf_keys, (tp_call, fp, tp_base, fn))
    caller_keys, caller_status = make_partition(tc, fpk, f"Truvari caller {sample}/{caller}/{config}")
    truth_keys, truth_status = make_partition(tb, fnk, f"Truvari truth {sample}/{caller}/{config}")
    p = len(tc) / len(caller_keys) if caller_keys else 0.0
    r = len(tb) / len(truth_keys) if truth_keys else 0.0
    return {"caller_keys": caller_keys, "caller_status_map": caller_status, "truth_keys": truth_keys, "truth_status_map": truth_status, "P": p, "R": r, "F1": scalar_f1(p, r)}


# --------------------------- SVbenchmark -----------------------------------

def parse_svbenchmark_report_f1(path: Path):
    for line in path.read_text(errors="replace").splitlines():
        if line.strip().startswith("F1"):
            m = re.search(r":\s*([0-9.eE+-]+)\s*$", line)
            if m:
                return float(m.group(1))
    raise RuntimeError(f"Cannot parse F1 from {path}")


def load_svbenchmark_universes(root, sample, caller):
    c = CALLER_FILE[caller]
    cp = root / "inputs" / sample / "callers" / f"{c}.vcf.gz"
    tp = root / "inputs" / sample / "truth" / "truth.vcf.gz"
    ck, tk = read_vcf_keys(cp), read_vcf_keys(tp)
    assert_unique(ck, f"SVbenchmark caller input {sample}/{caller}")
    assert_unique(tk, f"SVbenchmark truth input {sample}/{caller}")
    return ck, tk


def load_svbenchmark_config(root, sample, caller, config, caller_keys, truth_keys):
    c = CALLER_FILE[caller]
    d = root / "outputs" / sample / "svbenchmark" / c / config
    fp_path = d / "benchmark.falsepositives.vcf"
    fn_path = d / "benchmark.falsenegatives.vcf"
    report = d / "benchmark.report"
    fp, fn = read_vcf_keys(fp_path), read_vcf_keys(fn_path)
    assert_unique(fp, f"SVbenchmark FP {sample}/{caller}/{config}")
    assert_unique(fn, f"SVbenchmark FN {sample}/{caller}/{config}")
    fps, fns = set(fp), set(fn)
    if fps - set(caller_keys):
        raise RuntimeError(f"SVbenchmark {sample}/{caller}/{config}: FP subset does not map to caller input")
    if fns - set(truth_keys):
        raise RuntimeError(f"SVbenchmark {sample}/{caller}/{config}: FN subset does not map to truth input")
    cs = np.array([0 if k in fps else 1 for k in caller_keys], dtype=np.int8)
    ts = np.array([0 if k in fns else 1 for k in truth_keys], dtype=np.int8)
    p, r = float(cs.mean()), float(ts.mean())
    f1 = scalar_f1(p, r)
    report_f1 = parse_svbenchmark_report_f1(report)
    if abs(f1 - report_f1) > 1e-10:
        raise RuntimeError(f"SVbenchmark {sample}/{caller}/{config}: reconstructed F1={f1:.12f}, report={report_f1:.12f}")
    return {"caller_status": cs, "truth_status": ts, "P": p, "R": r, "F1": f1}


# -------------------------- EvalSVcallers ----------------------------------

def parse_eval_report(path: Path):
    ref, metric, cur = {}, {"DEL": {}, "INS": {}}, None
    with open(path, "r", errors="replace") as fh:
        for raw in fh:
            s = raw.strip()
            m = re.match(r"Ref-(DEL|INS):\s*(\d+)", s)
            if m:
                ref[m.group(1)] = int(m.group(2)); continue
            if s.startswith("## DEL"): cur = "DEL"; continue
            if s.startswith("## INS"): cur = "INS"; continue
            if cur not in ("DEL", "INS"): continue
            m = re.match(r"Call\s+\(A\)\s+(.+)", s)
            if m:
                vals = re.findall(r"[-+]?\d+(?:\.\d+)?", m.group(1)); metric[cur]["call"] = int(float(vals[0])); continue
            m = re.match(r"Recall\s+\(A\)\s+(.+)", s)
            if m:
                vals = re.findall(r"[-+]?\d+(?:\.\d+)?", m.group(1)); metric[cur]["recall_pct"] = float(vals[0]); continue
            m = re.match(r"Precis\s+\(A\)\s+(.+)", s)
            if m:
                vals = re.findall(r"[-+]?\d+(?:\.\d+)?", m.group(1)); metric[cur]["precision_pct"] = float(vals[0]); continue
    for t in ("DEL", "INS"):
        if t not in ref or any(k not in metric[t] for k in ("call", "recall_pct", "precision_pct")):
            raise RuntimeError(f"Malformed Eval report {path} for {t}")
    return ref, metric


def parse_eval_tf(path: Path):
    records = []
    with open(path, "r", errors="replace") as fh:
        for raw in fh:
            p = raw.strip().split()
            if not p or p[0] not in ("TP", "FP") or len(p) < 9:
                continue
            info = p[8]
            svtype = info_value(info, "SVTYPE") or p[3]
            svlen = abs(parse_int(info_value(info, "SVLEN"), 0))
            reads = parse_int(info_value(info, "READS"), 0)
            key = (p[1], int(p[2]), p[4], p[5], p[6], svtype, svlen)
            records.append({"key": key, "status": p[0], "chrom": p[1], "pos": int(p[2]), "svtype": svtype, "svlen": svlen, "reads": reads})
    return records


def reconstruct_eval_caller(records):
    keys = [r["key"] for r in records]
    assert_unique(keys, "EvalSVcallers TF universe")
    call_den = np.zeros(len(records), dtype=np.int8)
    match_num = np.zeros(len(records), dtype=np.int8)
    pre_info = {}
    for i, r in enumerate(records):
        typ, chrom, pos, length, reads = r["svtype"], r["chrom"], r["pos"], r["svlen"], r["reads"]
        if typ not in ("DEL", "INS") or length < EVAL_MIN_SV_LEN or length > EVAL_MAX_SV_LEN:
            continue
        pre_chr, pre_pos, pre_size, pre_hit = pre_info.get(typ, ("", 0, 0, 0))
        overlap_branch = False
        should_next = False
        if typ == "INS" and pre_chr == chrom and pos - pre_pos < EVAL_VAR_SD:
            overlap_branch = True
            inner = ((length > 0 and pre_size > EVAL_VAR_SD * 0.5 and length > EVAL_VAR_SD * 0.5) or length == 0)
            if inner and pre_hit == 1:
                if pos + length > pre_pos + pre_size:
                    pre_info[typ] = (chrom, pos, length, 1)
                should_next = True
        elif typ != "INS" and pre_chr == chrom and (pre_pos + pre_size - pos > length * 0.8) and (pre_pos + pre_size - pos > pre_size * 0.8) and pre_size > EVAL_VAR_SD * 0.5 and length > EVAL_VAR_SD * 0.5:
            overlap_branch = True
            if pre_hit == 1:
                if pos + length > pre_pos + pre_size:
                    pre_info[typ] = (chrom, pos, length, 1)
                should_next = True
        if should_next:
            continue
        if not overlap_branch and reads >= EVAL_SUPPORT_THRESHOLD:
            call_den[i] = 1
        hit = 1 if r["status"] == "TP" else 0
        if hit and reads >= EVAL_SUPPORT_THRESHOLD:
            match_num[i] = 1
        pre_info[typ] = (chrom, pos, length, hit)
    return keys, call_den, match_num


def make_eval_audit_copy(original: Path, audit_copy: Path):
    actual = sha256(original)
    if actual != EXPECTED_EVAL_SHA256:
        raise RuntimeError(f"EvalSVcallers checksum mismatch. Expected {EXPECTED_EVAL_SHA256}; actual {actual}")
    src = original.read_text()
    if src.count("my %match_ref;\n") != 1:
        raise RuntimeError("Could not uniquely locate my %match_ref in Eval script")
    src = src.replace("my %match_ref;\n", "my %match_ref;\nmy %match_ref_bootstrap2;\n", 1)
    anchor = "    if ($flag >= 1){\n        foreach my $minread"
    if anchor not in src:
        raise RuntimeError("Could not locate matched-call anchor in Eval script")
    insert = (
        "    if ($flag >= 1){\n"
        "        # BOOTSTRAP AUDIT ONLY: record truth variants contributing to Recall(A) at support 2.\n"
        "        if (($reads >= 2) and (($type eq 'DEL') or ($type eq 'INS'))){\n"
        "            ${${$match_ref_bootstrap2{$type}}{$chr}}{$hit_bp} = 1;\n"
        "        }\n"
        "        foreach my $minread"
    )
    src = src.replace(anchor, insert, 1)
    pat = re.compile(r"close \(FILE\);\s*\n\s*my \$ref_prefix = basename \(\$ref_sv\);")
    if len(list(pat.finditer(src))) != 1:
        raise RuntimeError("Could not uniquely locate final Eval caller-loop close/report anchor")
    dump = """close (FILE);\n\n# BOOTSTRAP AUDIT ONLY -------------------------------------------------------\nif (defined $ENV{'EVAL_BOOT_TRUTH_OUT'} and $ENV{'EVAL_BOOT_TRUTH_OUT'} ne ''){\n    open (BOOTTRUTH, \"$ENV{'EVAL_BOOT_TRUTH_OUT'}\") or die \"Cannot write $ENV{'EVAL_BOOT_TRUTH_OUT'}\\n\";\n    print BOOTTRUTH \"SVTYPE\\tCHROM\\tPOS\\tSVLEN\\tSTATUS\\n\";\n    foreach my $boot_type ('DEL', 'INS'){\n        if (exists $ref{$boot_type}){\n            foreach my $boot_chr (sort keys %{$ref{$boot_type}}){\n                foreach my $boot_bp (sort {$a <=> $b} keys %{${$ref{$boot_type}}{$boot_chr}}){\n                    my $boot_len = ${${$ref{$boot_type}}{$boot_chr}}{$boot_bp};\n                    my $boot_status = 'FN';\n                    if (exists ${${$match_ref_bootstrap2{$boot_type}}{$boot_chr}}{$boot_bp}){ $boot_status = 'TP'; }\n                    print BOOTTRUTH \"$boot_type\\t$boot_chr\\t$boot_bp\\t$boot_len\\t$boot_status\\n\";\n                }\n            }\n        }\n    }\n    close (BOOTTRUTH);\n}\n# END BOOTSTRAP AUDIT -------------------------------------------------------\n\nmy $ref_prefix = basename ($ref_sv);"""
    src = pat.sub(dump, src, count=1)
    audit_copy.parent.mkdir(parents=True, exist_ok=True)
    audit_copy.write_text(src)
    audit_copy.chmod(0o755)


def parse_eval_truth_audit(path: Path):
    df = pd.read_csv(path, sep="\t")
    df = df[df["SVTYPE"].isin(["DEL", "INS"])].copy()
    keys = list(zip(df["SVTYPE"].astype(str), df["CHROM"].astype(str), df["POS"].astype(int), df["SVLEN"].astype(int)))
    assert_unique(keys, f"Eval truth audit {path}")
    status = (df["STATUS"].astype(str) == "TP").astype(np.int8).to_numpy()
    return keys, status


def prepare_eval_truth_audit(root, master, original_script, audit_copy, audit_root, force):
    make_eval_audit_copy(original_script, audit_copy)
    jobs = []
    for sample in SAMPLES:
        for caller in CALLERS:
            mg = get_group(master, sample, "EvalSVcallers", caller)
            c = CALLER_FILE[caller]
            for config in mg["Configuration"]:
                orig_dir = root / "outputs" / sample / "evalsvcallers" / c / config
                cmd_path = orig_dir / "command.txt"
                run_dir = audit_root / sample / c / config
                truth_out = run_dir / "truth_status_support2.tsv"
                log_out = run_dir / "audit_run.log"
                jobs.append((sample, caller, config, cmd_path, run_dir, truth_out, log_out))
    print(f"EvalSVcallers audit jobs: {len(jobs)}")
    for i, (sample, caller, config, cmd_path, run_dir, truth_out, log_out) in enumerate(jobs, 1):
        run_dir.mkdir(parents=True, exist_ok=True)
        if truth_out.is_file() and truth_out.stat().st_size > 0 and not force:
            print(f"  [{i:02d}/{len(jobs)}] reuse {sample}/{caller}/{config}")
            continue
        cmd = shlex.split(cmd_path.read_text().strip())
        if len(cmd) < 2:
            raise RuntimeError(f"Unexpected Eval command in {cmd_path}")
        cmd[1] = str(audit_copy)
        env = os.environ.copy()
        env["EVAL_BOOT_TRUTH_OUT"] = str(truth_out)
        print(f"  [{i:02d}/{len(jobs)}] run   {sample}/{caller}/{config}")
        with open(log_out, "w") as log:
            proc = subprocess.run(cmd, cwd=run_dir, env=env, stdout=log, stderr=subprocess.STDOUT, text=True)
        if proc.returncode != 0 or not truth_out.is_file() or truth_out.stat().st_size == 0:
            raise RuntimeError(f"Eval audit failed for {sample}/{caller}/{config}; see {log_out}")


def load_eval_config(root, audit_root, sample, caller, config):
    c = CALLER_FILE[caller]
    d = root / "outputs" / sample / "evalsvcallers" / c / config
    tf_path = d / f"{c}_converted.TF.vcf"
    report_path = d / "caller_overlap.vcf"
    truth_path = audit_root / sample / c / config / "truth_status_support2.tsv"
    records = parse_eval_tf(tf_path)
    caller_keys, call_den, match_num = reconstruct_eval_caller(records)
    truth_keys, truth_status = parse_eval_truth_audit(truth_path)
    ref_counts, report = parse_eval_report(report_path)
    rec_types = np.array([r["svtype"] for r in records], dtype=object)
    truth_types = np.array([k[0] for k in truth_keys], dtype=object)
    for typ in ("DEL", "INS"):
        cmask, tmask = rec_types == typ, truth_types == typ
        call_n = int(call_den[cmask].sum())
        match_call_n = int(match_num[cmask].sum())
        truth_tp_n = int(truth_status[tmask].sum())
        ref_n = int(tmask.sum())
        if ref_n != int(ref_counts[typ]):
            raise RuntimeError(f"Eval {sample}/{caller}/{config}/{typ}: truth total {ref_n} != report {ref_counts[typ]}")
        if call_n != int(report[typ]["call"]):
            raise RuntimeError(f"Eval {sample}/{caller}/{config}/{typ}: call total {call_n} != report {report[typ]['call']}")
        if match_call_n != truth_tp_n:
            raise RuntimeError(f"Eval {sample}/{caller}/{config}/{typ}: caller TP {match_call_n} != truth TP {truth_tp_n}")
        if trunc_1dp_percent(match_call_n, call_n) != float(report[typ]["precision_pct"]):
            raise RuntimeError(f"Eval {sample}/{caller}/{config}/{typ}: precision validation failed")
        if trunc_1dp_percent(truth_tp_n, ref_n) != float(report[typ]["recall_pct"]):
            raise RuntimeError(f"Eval {sample}/{caller}/{config}/{typ}: recall validation failed")
    p = int(match_num.sum()) / int(call_den.sum()) if int(call_den.sum()) else 0.0
    r = int(truth_status.sum()) / len(truth_status) if len(truth_status) else 0.0
    return {"caller_keys": caller_keys, "call_den": call_den, "caller_match": match_num, "truth_keys": truth_keys, "truth_status": truth_status, "P": p, "R": r, "F1": scalar_f1(p, r)}


# ----------------------- Group assembly ------------------------------------

def assemble_group(root, audit_root, mg):
    sample, framework, caller = mg.iloc[0]["Sample"], mg.iloc[0]["Framework"], mg.iloc[0]["Caller"]
    configs = mg["Configuration"].tolist()
    bidx = configs.index("BASELINE")

    if framework == "Truvari":
        objs = [load_truvari_config(root, sample, caller, cfg) for cfg in configs]
        base_caller, base_truth = objs[bidx]["caller_keys"], objs[bidx]["truth_keys"]
        caller_den_cols, caller_match_cols, truth_cols = [], [], []
        for cfg, o in zip(configs, objs):
            caller_match_cols.append(align_status_to_baseline(base_caller, o["caller_keys"], o["caller_status_map"], f"Truvari caller {sample}/{caller}/{cfg}"))
            truth_cols.append(align_status_to_baseline(base_truth, o["truth_keys"], o["truth_status_map"], f"Truvari truth {sample}/{caller}/{cfg}"))
            caller_den_cols.append(np.ones(len(base_caller), dtype=np.int8))

    elif framework == "SVbenchmark":
        base_caller, base_truth = load_svbenchmark_universes(root, sample, caller)
        objs = [load_svbenchmark_config(root, sample, caller, cfg, base_caller, base_truth) for cfg in configs]
        caller_den_cols = [np.ones(len(base_caller), dtype=np.int8) for _ in configs]
        caller_match_cols = [o["caller_status"] for o in objs]
        truth_cols = [o["truth_status"] for o in objs]

    else:
        objs = [load_eval_config(root, audit_root, sample, caller, cfg) for cfg in configs]
        base_caller, base_truth = objs[bidx]["caller_keys"], objs[bidx]["truth_keys"]
        caller_den_cols, caller_match_cols, truth_cols = [], [], []
        for cfg, o in zip(configs, objs):
            if o["caller_keys"] != base_caller:
                if set(o["caller_keys"]) != set(base_caller):
                    raise RuntimeError(f"Eval caller universe differs from baseline {sample}/{caller}/{cfg}")
                idx = {k: i for i, k in enumerate(o["caller_keys"])}
                order = np.array([idx[k] for k in base_caller], dtype=int)
                o["call_den"], o["caller_match"] = o["call_den"][order], o["caller_match"][order]
            if o["truth_keys"] != base_truth:
                if set(o["truth_keys"]) != set(base_truth):
                    raise RuntimeError(f"Eval truth universe differs from baseline {sample}/{caller}/{cfg}")
                idx = {k: i for i, k in enumerate(o["truth_keys"])}
                order = np.array([idx[k] for k in base_truth], dtype=int)
                o["truth_status"] = o["truth_status"][order]
            caller_den_cols.append(o["call_den"])
            caller_match_cols.append(o["caller_match"])
            truth_cols.append(o["truth_status"])

    caller_den = np.column_stack(caller_den_cols).astype(np.int8)
    caller_match = np.column_stack(caller_match_cols).astype(np.int8)
    truth_status = np.column_stack(truth_cols).astype(np.int8)
    call_total = caller_den.sum(axis=0).astype(float)
    caller_tp = caller_match.sum(axis=0).astype(float)
    truth_tp = truth_status.sum(axis=0).astype(float)
    p = np.divide(caller_tp, call_total, out=np.zeros_like(caller_tp), where=call_total > 0)
    r = truth_tp / truth_status.shape[0]
    f1 = f1_array(p, r)
    mi = mg.set_index("Configuration")
    point_rows = []
    for j, cfg in enumerate(configs):
        master_f1 = float(mi.loc[cfg, "F1"])
        diff = float(f1[j] - master_f1)
        if framework in ("Truvari", "SVbenchmark") and abs(diff) > 1e-9:
            raise RuntimeError(f"{sample}/{framework}/{caller}/{cfg}: exact F1 {f1[j]:.12f} != master {master_f1:.12f}")
        if framework == "EvalSVcallers" and abs(diff) > 0.002:
            raise RuntimeError(f"{sample}/EvalSVcallers/{caller}/{cfg}: exact-master F1 diff {diff:.6g} > 0.002")
        point_rows.append({"Sample": sample, "Framework": framework, "Caller": caller, "Configuration": cfg, "Exact_Precision": float(p[j]), "Exact_Recall": float(r[j]), "Exact_F1": float(f1[j]), "Master_F1": master_f1, "Exact_minus_Master_F1": diff, "Caller_TP": int(caller_tp[j]), "Caller_Denominator": int(call_total[j]), "Truth_TP": int(truth_tp[j]), "Truth_Denominator": int(truth_status.shape[0])})
    return {"sample": sample, "framework": framework, "caller": caller, "configs": configs, "baseline_idx": bidx, "caller_den": caller_den, "caller_match": caller_match, "truth_status": truth_status, "exact_f1": f1, "point_rows": point_rows}


def compress_patterns(matrix):
    return np.unique(matrix, axis=0, return_counts=True)


def bootstrap_group(group, mg, B, seed):
    configs, bidx = group["configs"], group["baseline_idx"]
    ncfg = len(configs)
    caller_patterns, caller_counts = compress_patterns(np.concatenate([group["caller_den"], group["caller_match"]], axis=1))
    truth_patterns, truth_counts = compress_patterns(group["truth_status"])
    caller_patterns = caller_patterns.astype(float); truth_patterns = truth_patterns.astype(float)
    n_call, n_truth = int(caller_counts.sum()), int(truth_counts.sum())
    rng = np.random.default_rng(seed)
    cw = rng.multinomial(n_call, caller_counts / caller_counts.sum(), size=B).astype(float)
    tw = rng.multinomial(n_truth, truth_counts / truth_counts.sum(), size=B).astype(float)
    boot_call_den = cw @ caller_patterns[:, :ncfg]
    boot_call_tp = cw @ caller_patterns[:, ncfg:]
    boot_truth_tp = tw @ truth_patterns
    bp = np.divide(boot_call_tp, boot_call_den, out=np.zeros_like(boot_call_tp), where=boot_call_den > 0)
    br = boot_truth_tp / float(n_truth)
    bf1 = f1_array(bp, br)
    base = bf1[:, bidx]
    mi = mg.set_index("Configuration")
    rows = []
    for j, cfg in enumerate(configs):
        if cfg == "BASELINE": continue
        delta = bf1[:, j] - base
        low, high = np.percentile(delta, [2.5, 97.5])
        exact_delta = float(group["exact_f1"][j] - group["exact_f1"][bidx])
        master_delta = float(mi.loc[cfg, "Delta_F1"])
        rows.append({"Sample": group["sample"], "Framework": group["framework"], "Caller": group["caller"], "Configuration": cfg, "Parameter": mi.loc[cfg, "Parameter"], "Parameter_value": mi.loc[cfg, "Parameter_value"], "N_bootstrap": B, "N_caller_variant_units": n_call, "N_truth_variant_units": n_truth, "Exact_baseline_F1": float(group["exact_f1"][bidx]), "Exact_alt_F1": float(group["exact_f1"][j]), "Exact_observed_Delta_F1": exact_delta, "Master_Delta_F1": master_delta, "Exact_minus_Master_Delta_F1": exact_delta - master_delta, "Bootstrap_Delta_F1_mean": float(delta.mean()), "Bootstrap_Delta_F1_median": float(np.median(delta)), "Bootstrap_Delta_F1_ci2.5": float(low), "Bootstrap_Delta_F1_ci97.5": float(high), "CI_excludes_zero": bool(low > 0 or high < 0), "Bootstrap_direction": "increase" if low > 0 else ("decrease" if high < 0 else "interval_includes_zero")})
    return rows, {"Sample": group["sample"], "Framework": group["framework"], "Caller": group["caller"], "N_configs": ncfg, "N_caller_variant_units": n_call, "N_truth_variant_units": n_truth, "N_caller_status_patterns": caller_patterns.shape[0], "N_truth_status_patterns": truth_patterns.shape[0], "Exact_baseline_F1": float(group["exact_f1"][bidx])}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", type=Path, required=True,
                    help="Analysis root containing inputs/, outputs/, and metric_tables/.")
    ap.add_argument("--master", type=Path, default=None,
                    help="Default: <root>/metric_tables/revision_sensitivity_master_long.csv")
    ap.add_argument("--eval-script", type=Path, required=True,
                    help="Exact evaluate_SV_callers.pl used in the study; SHA-256 is verified.")
    ap.add_argument("--B", type=int, default=5000)
    ap.add_argument("--seed", type=int, default=20260807)
    ap.add_argument("--output-dir", type=Path, default=None,
                    help="Default: <root>/variant_bootstrap")
    ap.add_argument("--force-eval-audit", action="store_true")
    args = ap.parse_args()

    root = args.root.expanduser().resolve()
    master_path = (args.master.expanduser().resolve()
                   if args.master is not None
                   else root / "metric_tables" / "revision_sensitivity_master_long.csv")
    eval_script = args.eval_script.expanduser().resolve()
    outdir = (args.output_dir.expanduser().resolve()
              if args.output_dir is not None
              else root / "variant_bootstrap")
    outdir.mkdir(parents=True, exist_ok=True)
    audit_root = outdir / "eval_truth_audit"
    audit_copy = outdir / "evaluate_SV_callers.bootstrap_audit.pl"
    master = read_master(master_path)

    print("============================================================")
    print("PHASE 1 — Prepare exact EvalSVcallers truth-side audit")
    print("============================================================")
    prepare_eval_truth_audit(root, master, eval_script, audit_copy, audit_root, args.force_eval_audit)

    print("\n============================================================")
    print("PHASE 2 — Exact point-estimate validation + bootstrap")
    print("============================================================")
    all_boot, all_points, group_rows, failures = [], [], [], []
    group_no = 0
    for sample in SAMPLES:
        for framework in FRAMEWORKS:
            for caller in CALLERS:
                group_no += 1
                print(f"[{group_no:02d}/30] {sample} | {framework} | {caller}")
                try:
                    mg = get_group(master, sample, framework, caller)
                    g = assemble_group(root, audit_root, mg)
                    all_points.extend(g["point_rows"])
                    rows, gv = bootstrap_group(g, mg, args.B, args.seed + group_no * 1009)
                    all_boot.extend(rows); group_rows.append(gv)
                    print(f"    validation PASS; alternatives={len(rows)}; CI excludes zero={sum(r['CI_excludes_zero'] for r in rows)}")
                except Exception as e:
                    failures.append({"Sample": sample, "Framework": framework, "Caller": caller, "Error": str(e)})
                    print(f"    ERROR: {e}")

    points, boot, groups, fail = pd.DataFrame(all_points), pd.DataFrame(all_boot), pd.DataFrame(group_rows), pd.DataFrame(failures)
    points_path = outdir / "exact_point_estimate_validation.csv"
    boot_path = outdir / "paired_variant_bootstrap_deltaF1.csv"
    groups_path = outdir / "paired_variant_bootstrap_group_validation.csv"
    fail_path = outdir / "paired_variant_bootstrap_failures.csv"
    points.to_csv(points_path, index=False); boot.to_csv(boot_path, index=False); groups.to_csv(groups_path, index=False); fail.to_csv(fail_path, index=False)

    if not boot.empty:
        fw = boot.groupby("Framework", as_index=False).agg(N_comparisons=("Configuration", "size"), N_CI_excludes_zero=("CI_excludes_zero", "sum"), Mean_abs_Delta_F1=("Exact_observed_Delta_F1", lambda s: float(np.mean(np.abs(s)))), Max_abs_Delta_F1=("Exact_observed_Delta_F1", lambda s: float(np.max(np.abs(s)))), Max_abs_exact_minus_master_delta=("Exact_minus_Master_Delta_F1", lambda s: float(np.max(np.abs(s)))))
        fw["Fraction_CI_excludes_zero"] = fw["N_CI_excludes_zero"] / fw["N_comparisons"]
    else:
        fw = pd.DataFrame()
    fw_path = outdir / "paired_variant_bootstrap_framework_summary.csv"; fw.to_csv(fw_path, index=False)

    val_path = outdir / "FINAL_BOOTSTRAP_VALIDATION.txt"
    with open(val_path, "w") as out:
        out.write("FINAL PAIRED VARIANT-LEVEL BOOTSTRAP VALIDATION\n===============================================\n\n")
        out.write(f"B={args.B}\nSeed={args.seed}\nCaller-side sampling=with replacement\nTruth-side sampling=with replacement\n")
        out.write("Pairing=same bootstrap draws applied to baseline and alternatives within each group\n\n")
        out.write(f"Successful groups: {len(groups)} / 30\nFailed groups: {len(fail)}\nObserved comparisons: {len(boot)} / 400 expected\n\n")
        if not fail.empty:
            out.write("FAILURES\n--------\n" + fail.to_string(index=False) + "\n\n")
        if not fw.empty:
            out.write("FRAMEWORK SUMMARY\n-----------------\n" + fw.to_string(index=False) + "\n\n")
        if not points.empty:
            out.write("MAX |EXACT F1 - MASTER F1| BY FRAMEWORK\n----------------------------------------\n")
            x = points.assign(ABS_DIFF=points["Exact_minus_Master_F1"].abs()).groupby("Framework")["ABS_DIFF"].max()
            out.write(x.to_string() + "\n")

    print("\n============================================================")
    print("FINAL BOOTSTRAP FINISHED")
    print("============================================================")
    print(f"Successful groups : {len(groups)} / 30")
    print(f"Failed groups     : {len(fail)}")
    print(f"Comparisons       : {len(boot)} / 400 expected")
    print("\nOutputs:")
    print(points_path); print(boot_path); print(fw_path); print(fail_path); print(val_path)
    if len(fail):
        print("\nIMPORTANT: validation failed. Do NOT interpret partial bootstrap results.")
        raise SystemExit(2)


if __name__ == "__main__":
    main()
