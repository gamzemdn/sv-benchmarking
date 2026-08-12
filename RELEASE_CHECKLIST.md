# Final Revision Repository Release Checklist

Use this checklist only after the manuscript analyses are frozen.

## A. Scientific configuration

- [ ] `configs/truvari_configs.tsv` contains 17 configurations and uses `pctseq`, never `pctsim`.
- [ ] Truvari baseline is `500 / 0.7 / 0.7 / 0.0`.
- [ ] `configs/svbenchmark_configs.tsv` contains 17 configurations.
- [ ] SVbenchmark baseline is `100000 / 1.0 / 1.0 / 1.0`, with `minsize=0`.
- [ ] `configs/evalsvcallers_configs.tsv` contains 9 configurations.
- [ ] EvalSVcallers varies only `min_ovl` and `min_ins`; `xlen=ref_xlen=2000000`.
- [ ] All five caller VCFs, including WHAM, pass OctopuSV.
- [ ] Truth VCFs do not pass OctopuSV.
- [ ] No DUP→INS relabeling is present in the final benchmarking pipeline unless explicitly reopened and documented.

## B. Critical truth-FILTER verification

Run:

```bash
bash scripts/preflight_repository.sh . data
```

- [ ] Raw HG002 truth `FILTER` distribution inspected.
- [ ] Raw NA12878 truth `FILTER` distribution inspected.
- [ ] If the raw truth has no PASS records, `01_preprocess_truth.sh -f PASS` has been corrected/reconciled before release.
- [ ] Final truth counts reproduce the manuscript counts after the actual study filters.

## C. Reproducibility / stale-code removal

Run:

```bash
bash scripts/preflight_repository.sh . static
```

- [ ] No `/home/gamze` path remains in executable scripts/configs.
- [ ] No stale `pctsim`.
- [ ] No old SVbenchmark `0.2` baseline.
- [ ] No old EvalSVcallers sensitivity design varying `xlen/ref_xlen`.
- [ ] Old 5-run / 10-alternative conference sensitivity scripts are excluded from the release or placed under a clearly named `archive/` directory.
- [ ] The final `06_sensitivity.sh` writes to `outputs/<sample>/<framework>/<caller>/<config>`.

## D. Preprocessing provenance / Supplementary Table S4

Run once with `SAMPLE=HG002`, then once with `SAMPLE=NA12878`:

```bash
bash scripts/analysis/01_collect_preprocessing_counts.sh
```

Then:

```bash
python3 scripts/analysis/02_make_supplementary_table_s4.py --root "$OUT_DIR"
```

- [ ] Table S4 reflects record counts before/after OctopuSV and each downstream filtering step.
- [ ] Manuscript wording says counts before/after standardization; do not infer one-to-one BND conversion counts unless they were explicitly mapped.

## E. Sensitivity and bootstrap

- [ ] Both samples have complete systematic sensitivity outputs.
- [ ] Metric master has 430 rows: Truvari 170, SVbenchmark 170, EvalSVcallers 90.
- [ ] Parameter-sensitivity figure regenerated from final master.
- [ ] Paired variant bootstrap run with `B=5000`, seed `20260807`.
- [ ] Bootstrap output contains 400 baseline–alternative comparisons.
- [ ] Manuscript-reported 323/400 bootstrap-supported comparisons reproduces.

## F. Error characterization

- [ ] Baseline TP/FP/FN characterization completed for 2 × 5 × 3 = 30 sample–caller–framework groups.
- [ ] Figure S1 and Figure S2 regenerated from final characterization tables.
- [ ] EvalSVcallers reconstruction uses exact/audited variant-level logic for this characterization.

## G. Cross-framework analysis

Run:

```bash
bash scripts/cross_framework/run_cross_framework_analysis.sh "$OUT_DIR"
```

- [ ] Unified universe reproduces 51,307 records total.
- [ ] Per-sample/caller archived universe sizes all validate.
- [ ] `variant_characteristics_nearest_truth.csv` contains 51,307 rows.
- [ ] Nearest same-type truth is described as a descriptive diagnostic, not the framework-selected match.
- [ ] `NO_TP` retained in the detailed table but excluded from primary TP-agreement heatmaps.
- [ ] n<10 strata retained but not distribution-interpreted.
- [ ] Table S5 regenerated.
- [ ] Table 1 regenerated and archived coordinates match:
  - Manta chr1:1598413 DEL 167
  - Manta chr19:4511539 DEL 198
  - Delly chr11:48734742 DEL 2182
  - GRIDSS chr13:77890840 INS 58
- [ ] Figures S9/S10 regenerated.

## H. Block resampling disclosure

- [ ] 5 Mb blocks, 200 iterations, 80% without replacement, seed 42 documented.
- [ ] README/manuscript does not claim exact identical boundary membership across frameworks if EvalSVcallers retained the historical POS-only subset implementation.
- [ ] Any rerun using harmonized interval-overlap semantics is explicitly identified as a rerun rather than silently substituted.

## I. Final validation

Run:

```bash
python3 scripts/validate_revision_outputs.py --root "$OUT_DIR"
```

- [ ] `TOTAL FAILURES: 0`.

Then inspect:

```bash
grep -RIn '/home/gamze\|pctsim' scripts configs
```

- [ ] No executable final-analysis hit.

## J. Release + Zenodo

- [ ] README_UPDATED.md merged into repository `README.md`.
- [ ] Repository tree matches the README.
- [ ] Environment files checked from a clean environment where practical.
- [ ] New immutable Git tag created (do not reuse old v1.0.1).
- [ ] GitHub release created from the frozen tag.
- [ ] Release archived to Zenodo.
- [ ] New Zenodo DOI recorded.
- [ ] Manuscript Code/Data Availability updated to the new tag/DOI.
- [ ] Old DOI/release references removed where they refer to pre-revision code.
- [ ] Release archive SHA-256 recorded.

Only after this checklist is complete should the final response to Reviewer 3
Major Comment 1 state that the complete revised workflow is publicly
reproducible.
