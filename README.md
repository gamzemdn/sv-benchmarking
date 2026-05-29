# SV benchmarking frameworks analysis and evaluation

This repository contains the preprocessing and benchmarking pipeline used in our study comparing five structural variant (SV) callers — **Manta, Delly, Lumpy, GRIDSS, and Wham** — against validated truth sets for samples HG002 (GIAB) and NA12878 (HGSVC2).

Three independent evaluation frameworks are applied: **Truvari**, **EvalSVcallers**, and **SVbenchmark**.

---

## Repository Structure

```
sv-benchmarking/
├── README.md
├── envs/
│   ├── truvari_env.yml
│   ├── evalsvcallers_env.yml
│   └── svbenchmark_env.yml
├── scripts/
│   ├── 00_config.sh                  # paths and parameters
│   ├── 01_preprocess_truth.sh        # Truth set preprocessing
│   ├── 02_preprocess_callers.sh      # Caller VCF preprocessing
│   ├── 03_evaluate_truvari.sh        # Truvari bench
│   ├── 04_evaluate_evalsvcallers.sh  # EvalSVcallers
│   ├── 05_evaluate_svbenchmark.sh    # SVbenchmark (svanalyzer)
│   ├── 06_sensitivity.sh             # Parameter sensitivity sweeps
│   └── run_pipeline.sh               # Master script
└── results/
    └── figures/
```

---

## Data Availability

All data has been obtained from publicly available sources. Due to file sizes, the raw data is not included in this repository.

| Sample | Data | Source |
|--------|------|--------|
| HG002 | 50× WGS BAM | [GIAB NIST FTP](https://ftp-trace.ncbi.nlm.nih.gov/giab/ftp/data/AshkenazimTrio/HG002_NA24385_son/NIST_HiSeq_HG002_Homogeneity-10953946/HG002Run02-11611685/) |
| HG002 | SV Truth Set and BED v5.0q (GRCh37) | [GIAB Release FTP](https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/AshkenazimTrio/HG002_NA24385_son/v5.0q/) |
| NA12878 | WGS FASTQ (SRR17658585) | [NCBI SRA](https://www.ncbi.nlm.nih.gov/sra/?term=SRR17658585) |
| NA12878 | SV Truth Set (HGSVC2 v1.0, GRCh38) | [1000 Genomes EBI FTP](https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/HGSVC2/release/v1.0/integrated_callset/) |

> **Reference build note:** HG002 is analyzed on **GRCh37**; NA12878 is analyzed on **GRCh38**. Set `REF_FA` in `00_config.sh` to the build matching the selected `SAMPLE`.

> **BED note:** A high-confidence benchmark BED is available **only for HG002**. All BED-restriction steps are skipped automatically for NA12878 (`TRUTH_BED=""`). Consequently, the two samples are not evaluated under identical genomic-region constraints; cross-sample differences should be interpreted accordingly.

---

## Software Versions

Exact versions are pinned in the `envs/*.yml` files. Key tools:

| Framework / tool | Version | Environment |
|------------------|---------|-------------|
| Truvari | 3.0.0 | `truvari` |
| EvalSVcallers | (Perl scripts, see repo) | `evalsvcallers` |
| SVbenchmark (svanalyzer) | 0.36 | `svbenchmark` |
| bcftools / samtools | per env yml | all |
| OctopuSV | per env yml | preprocessing |

---

## Environment Setup

Each framework runs in its **own** conda environment:

```bash
# Truvari
conda env create -f envs/truvari_env.yml

# EvalSVcallers
conda env create -f envs/evalsvcallers_env.yml

# SVbenchmark (provides the `svanalyzer` command)
conda env create -f envs/svbenchmark_env.yml
```

---

## Pipeline Overview

```
BAM (HG002 / NA12878)
        │
        ▼
┌───────────────────┐
│  SV Callers       │  Manta · Delly · Lumpy · GRIDSS · Wham
└────────┬──────────┘
         │  raw VCF
         ▼
┌───────────────────────────────────────────────────────────┐
│  02_preprocess_callers.sh                                  │
│                                                            │
│  0. octopusv correct → svcf2vcf                            │
│  1. SVLEN filter (|SVLEN| ≥ 50 bp)                         │
│  2. PASS filter                                            │
│  3. Sort                                                   │
│  4. Restrict to high-confidence BED regions (HG002 only)   │
└────────┬───────────────────────────────────────────────────┘
         │  preprocessed VCF (.final.vcf.gz)
         │
         ├──────────────────┬──────────────────┐
         ▼                  ▼                  ▼
┌─────────────┐   ┌──────────────────┐   ┌────────────────────┐
│   Truvari   │   │  EvalSVcallers   │   │    SVbenchmark     │
│    bench    │   │ convert+overlap  │   │    (svanalyzer)    │
└─────────────┘   └──────────────────┘   └────────────────────┘
         │                  │                  │
         └──────────────────┴──────────────────┘
                            │
                            ▼
                  ${OUT_DIR}/evaluation/
                    ├── truvari/
                    ├── evalsvcallers/
                    └── svbenchmark/
```

---

## Step-by-Step Usage

### 1. Configuration

Edit `scripts/00_config.sh` to define paths according to your system:

```bash
SAMPLE="HG002"   # HG002 or NA12878
REF_FA="/path/to/ref.fa"                                      # GRCh37 for HG002, GRCh38 for NA12878
BAM="/path/to/HG002.bam"
TRUTH_VCF="/path/to/HG002_GRCh37_v5.0q_stvar.vcf.gz"
TRUTH_BED="/path/to/HG002_GRCh37_v5.0q_stvar.benchmark.bed"   # leave handling to script; empty for NA12878
CALLER_DIR="/path/to/caller_outputs"
OUT_DIR="/path/to/output"
```

### 2. Truth Set Preprocessing

```bash
conda activate svbenchmark        # any env with bcftools/tabix works
bash scripts/01_preprocess_truth.sh
```

### 3. Caller VCF Preprocessing

```bash
# Single caller:
bash scripts/02_preprocess_callers.sh manta

# All callers:
bash scripts/run_pipeline.sh callers
```

### 4. Evaluation (each in its own environment)

```bash
# Truvari
conda activate truvari
bash scripts/run_pipeline.sh truvari

# EvalSVcallers
conda activate evalsvcallers
bash scripts/run_pipeline.sh evalsv

# SVbenchmark
conda activate svbenchmark
bash scripts/run_pipeline.sh svbenchmark
```

### 5. Parameter Sensitivity Analysis

Re-runs each framework under the alternative configurations reported in the manuscript (Run 1 = default):

```bash
conda activate truvari       && bash scripts/06_sensitivity.sh truvari     all
conda activate evalsvcallers && bash scripts/06_sensitivity.sh evalsv      all
conda activate svbenchmark   && bash scripts/06_sensitivity.sh svbenchmark all
```

**Truvari** (`refdist`, `pctsize`, `pctseq`, `pctovl`)

| Run | refdist | pctsize | pctseq | pctovl |
|-----|---------|---------|--------|--------|
| 1 (default) | 500 | 0.7 | 0.7 | 0.0 |
| 2 | 100 | 0.7 | 0.7 | 0.0 |
| 3 | 1000 | 0.7 | 0.7 | 0.0 |
| 4 | 500 | 0.5 | 0.7 | 0.0 |
| 5 | 500 | 0.7 | 0.5 | 0.3 |

**EvalSVcallers** (`min_ovl`, `xlen`, `min_ins`)

| Run | min_ovl | xlen | min_ins |
|-----|---------|------|---------|
| 1 (default) | 0.5 | 2000000 | 200 |
| 2 | 0.3 | 2000000 | 200 |
| 3 | 0.7 | 2000000 | 200 |
| 4 | 0.5 | 50000 | 200 |
| 5 | 0.5 | 2000000 | 500 |

**SVbenchmark** (`maxdist`, `normshift`, `normsizediff`, `normdist`)

| Run | maxdist | normshift | normsizediff | normdist |
|-----|---------|-----------|--------------|----------|
| 1 (default) | 100000 | 0.2 | 0.2 | 0.2 |
| 2 | 1000 | 0.2 | 0.2 | 0.2 |
| 3 | 100000 | 0.1 | 0.2 | 0.2 |
| 4 | 100000 | 0.2 | 0.1 | 0.2 |
| 5 | 100000 | 0.2 | 0.2 | 0.1 |

> EvalSVcallers flag names vary by version; verify `-mo/-xl/-mins` against `evaluate_SV_callers.pl -h` for your installation.

### 6. Run the full default pipeline

```bash
# Assumes truvari, svanalyzer, and EvalSVcallers scripts are reachable;
# otherwise run each evaluation step in its own environment as above.
bash scripts/run_pipeline.sh all
```

---

## License

This project is licensed under the MIT License. See [LICENSE](LICENSE) for details.
