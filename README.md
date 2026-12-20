# Structural Variant Benchmarking Framework Analysis

This repository contains the reproducible workflow used to compare structural
variant (SV) benchmarking frameworks using five SV callers and two
well-characterized human genome samples.

SV callers: **Manta, Delly, Lumpy, GRIDSS, Wham**  
Benchmarking frameworks: **Truvari, EvalSVcallers, SVbenchmark**

The repository covers SV calling, representation standardization, common
preprocessing, default benchmarking, systematic parameter sensitivity,
genomic-block resampling, paired variant-level bootstrap analysis, baseline
TP/FP/FN characterization, cross-framework variant-level characterization, and
generation of revision figures/tables.

---

Corresponding article is:

Maden G, Baysan M, Aydın N (2026) Structural Variant benchmarking frameworks: Parameterization, matching logic, and evaluation assumptions presented through HG002 and NA12878. PLOS Computational Biology 22(9): e1014824. https://doi.org/10.1371/journal.pcbi.1014824

## Data and reference-build scope

- HG002 is analyzed on GRCh37/hg19 with its GIAB high-confidence benchmark BED.
- NA12878 is analyzed on GRCh38 using the HGSVC truth set without an equivalent
  sample-specific high-confidence BED.
- Therefore HG002 and NA12878 are not evaluated under identical genomic-region
  constraints. Cross-sample differences are descriptive and should not be
  interpreted as direct performance comparisons.

Raw WGS, references, and truth resources are not redistributed because of file
size. Their public source URLs and local paths should be recorded in
`scripts/00_config.sh`.

## Software versions used in the study

| Tool | Version / build |
|---|---|
| Manta | 1.6.0 |
| DELLY | 1.2.6 |
| LUMPY | 0.2.13 |
| SVTyper | 0.7.1 |
| GRIDSS | 2.13.2 |
| WHAM-GRAPHENING | v1.7.0-311-g4e8c-dirty |
| OctopuSV | 0.3.1 |
| Truvari | 3.0.0 |
| SVbenchmark / svanalyzer | 0.36 |
| EvalSVcallers | exact Perl scripts identified by SHA-256 |

EvalSVcallers checksums:

- `convert_SV_callers_vcf.pl`:
  `27ae83446c09414ab529ea3871f1612de0c97679174e55f1e77ae65d7435fe4b`
- `evaluate_SV_callers.pl`:
  `e63661f68ec91283c7d2e8c9dc15c4e26c1a9ef0fcfbbfaf49844ed5f2c12fb6`

## Repository structure

```text
sv-benchmarking/
├── README.md
├── LICENSE
├── configs/
│   ├── truvari_configs.tsv
│   ├── svbenchmark_configs.tsv
│   └── evalsvcallers_configs.tsv
├── envs/
├── scripts/
│   ├── 00_config.sh
│   ├── run_callers.sh
│   ├── 01_preprocess_truth.sh
│   ├── 02_preprocess_callers.sh
│   ├── 03_evaluate_truvari.sh
│   ├── 04_evaluate_evalsvcallers.sh
│   ├── 05_evaluate_svbenchmark.sh
│   ├── 06_sensitivity.sh
│   ├── run_pipeline.sh
│   ├── analysis/
│   │   ├── 00_prepare_analysis_inputs.sh
│   │   ├── 01_collect_preprocessing_counts.sh
│   │   └── 02_make_supplementary_table_s4.py
│   ├── sensitivity_metrics/
│   ├── variant_bootstrap/
│   ├── error_characterization/
│   ├── cross_framework/
│   ├── block_resampling/
│   ├── figures/
│   ├── preflight_repository.sh
│   ├── validate_revision_outputs.py
│   └── run_revision_postprocessing.sh
└── results/ or user-defined OUT_DIR
```

## Common preprocessing

All five caller VCFs, including WHAM, pass through the OctopuSV v0.3.1
standardization workflow. The truth VCFs do **not** pass through OctopuSV.

The downstream caller/truth analysis scope is:

- autosomes chr1–chr22;
- PASS records according to the study preprocessing rule;
- DEL and INS;
- `abs(SVLEN) >= 50 bp`;
- HG002 only: high-confidence benchmark BED restriction.

`01_collect_preprocessing_counts.sh` records caller-specific counts before and
after OctopuSV and after each filtering step for Supplementary Table S4.

### Important truth-FILTER release gate

Before freezing the release, run:

```bash
bash scripts/preflight_repository.sh . data
```

The command prints the raw truth `FILTER` distribution. If a raw truth VCF has
no `PASS` records while `01_preprocess_truth.sh` applies `bcftools view -f PASS`,
the preprocessing script and manuscript description must be reconciled before
release. This check is intentionally not silently bypassed.

## Default benchmarking

The same preprocessed caller VCF and the same externally prepared
sample-specific truth VCF are supplied to the three frameworks within each
sample. EvalSVcallers' embedded NA12878 truth resource is not used for the
empirical comparison.

Study baseline settings:

- Truvari: `refdist=500`, `pctsize=0.7`, `pctseq=0.7`, `pctovl=0.0`.
- SVbenchmark: `maxdist=100000`, `normshift=1.0`,
  `normsizediff=1.0`, `normdist=1.0`, `minsize=0`.
- EvalSVcallers: `min_ovl=0.5`, `min_ins=200`;
  `xlen=ref_xlen=2000000`.

## Systematic parameter sensitivity

The final sensitivity workflow uses one-factor-at-a-time (OFAT) changes.

Truvari has 17 configurations:
baseline + four alternatives each for `refdist`, `pctsize`, `pctseq`, `pctovl`.

SVbenchmark has 17 configurations:
baseline + four alternatives each for `maxdist`, `normshift`,
`normsizediff`, `normdist`.

EvalSVcallers has 9 configurations:
baseline + four `min_ovl` and four `min_ins` alternatives.
`xlen` and `ref_xlen` remain fixed at 2,000,000 bp because they define the
evaluation-domain size limits rather than the primary pairwise matching
thresholds varied in the final OFAT analysis.

Across 2 samples × 5 callers this yields **430
sample–caller–framework–configuration evaluations**.

Run each framework from its own environment:

```bash
bash scripts/06_sensitivity.sh truvari all ALL
bash scripts/06_sensitivity.sh svbenchmark all ALL
bash scripts/06_sensitivity.sh evalsvcallers all ALL
```

The final convention is:

```text
<OUT_DIR>/outputs/<SAMPLE>/<framework>/<caller>/<CONFIG_ID>/
```

After each sample has been preprocessed, stage the canonical post-processing
inputs:

```bash
bash scripts/analysis/00_prepare_analysis_inputs.sh
```

## Sensitivity metric collection

```bash
bash scripts/sensitivity_metrics/run_metric_collection.sh "$OUT_DIR"
```

For EvalSVcallers, aggregate sensitivity precision/recall values are
reconstructed from its one-decimal report percentages and DEL/INS counts, then
combined by variant-count weighting. These aggregate counts are therefore
estimated. The paired variant-level bootstrap is a separate analysis using
exact caller-side/truth-side variant contributions and an audited copy of the
exact EvalSVcallers evaluation script.

## Paired variant-level bootstrap

```bash
python3 scripts/variant_bootstrap/01_run_paired_variant_bootstrap.py \
    --root "$OUT_DIR" \
    --eval-script /path/to/evaluate_SV_callers.pl \
    --B 5000 \
    --seed 20260807
```

Within each bootstrap iteration caller-side and truth-side records are sampled
independently with replacement. The same caller draw and the same truth draw
are applied to baseline and alternative configurations, preserving the paired
comparison. The empirical 2.5th and 97.5th percentiles of ΔF1 form the reported
95% bootstrap interval.

## Baseline TP/FP/FN characterization

```bash
python3 scripts/error_characterization/01_characterize_default_tp_fp_fn.py \
    --root "$OUT_DIR"

python3 scripts/error_characterization/02_plot_fp_fn_characterization.py \
    --root "$OUT_DIR"
```

This produces caller-side TP/FP and truth-side TP/FN summaries by SVTYPE and
size. EvalSVcallers uses the same exact reconstruction/audit logic validated in
the paired-bootstrap script.

## Cross-framework unified variant universe

```bash
bash scripts/cross_framework/run_cross_framework_analysis.sh "$OUT_DIR"
```

For each sample–caller combination, the unified universe is the union of
query-side records returned by the three frameworks. Framework-specific
outcomes are retained as TP/FP; absence of an outcome is recorded as `NONE`.
`NONE` is a bookkeeping label, not a classification generated by the framework.

The historical identity key used for this empirical comparison is normalized
`(CHROM, POS, SVTYPE, abs(SVLEN))`.

For descriptive characterization, each query variant is compared with the
nearest truth variant of the same SVTYPE on the same chromosome by absolute
start-position distance. This nearest truth variant is **not** claimed to be the
truth record selected internally by any benchmarking framework.

Agreement groups:

- TP in all three frameworks;
- TP in exactly two frameworks;
- TP in exactly one framework;
- no TP (`NO_TP`, retained in the detailed table but excluded from the primary
  TP-agreement heatmaps).

DEL characterization: breakpoint displacement, size ratio, reciprocal overlap.  
INS characterization: breakpoint displacement, absolute size difference,
size ratio.

Groups with `n < 10` remain visible for completeness but are not used for
distribution-level interpretation.

The workflow also generates:

- Table S5: agreement-group size distributions over 50–99 bp, 100–499 bp,
  500–999 bp, 1–9.9 kb, and ≥10 kb;
- Table 1: four predefined representative agreement/disagreement patterns,
  selected by IQR-scaled distance to the group median characteristics;
- Figures S9 and S10.

## Genomic block resampling

The revision additionally uses 5 Mb non-overlapping autosomal blocks.
For each sample, 200 iterations select 80% of blocks without replacement
(seed 42), and each genomic subset is re-benchmarked at the default
configuration.

Important implementation note: the archived EvalSVcallers subset preparation
uses a POS-based subset rule, whereas the Truvari/SVbenchmark subset preparation
uses VCF interval-overlap semantics. For variants spanning a selected-block
boundary these rules need not define identical membership. Therefore the
block-resampling results should be interpreted according to the documented
framework-specific subset implementation rather than as proof of perfectly
identical boundary membership across all three frameworks.

## One-command revision post-processing

After sensitivity runs and canonical `inputs/` exist:

```bash
bash scripts/run_revision_postprocessing.sh \
    "$OUT_DIR" \
    /path/to/evaluate_SV_callers.pl
```

## Validation before release

Static repository checks:

```bash
bash scripts/preflight_repository.sh . static
```

Data-aware checks after configuring paths:

```bash
bash scripts/preflight_repository.sh . data
```

Reported-output validation:

```bash
python3 scripts/validate_revision_outputs.py --root "$OUT_DIR"
```

The archived manuscript cross-framework analysis should reproduce 51,307
unified query variants and the four representative Table 1 loci. The systematic
sensitivity master should contain 430 rows. The paired bootstrap should contain
400 baseline–alternative comparisons.

## Release

Do not cite an old repository release after revision analyses have changed.
After all validation checks pass:

1. remove/relocate obsolete scripts that encode superseded sensitivity designs;
2. tag a new immutable repository release;
3. archive that release in Zenodo;
4. update the manuscript Data Availability / Code Availability statement with
   the new release tag and DOI;
5. record checksums for the release archive and critical EvalSVcallers scripts.

## License

MIT License.
