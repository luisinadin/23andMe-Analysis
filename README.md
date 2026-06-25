# 23andMe Analysis

A Python-based bioinformatics pipeline for analyzing raw 23andMe genotype data.

This project performs quality control (QC), clinical variant annotation using ClinVar, and pharmacogenomic analysis using PharmGKB. The workflow is available both as interactive Jupyter notebooks and as standalone Python scripts for automated report generation. It's also designed to run locally on the user's machine, allowing genomic data to remain private while generating comprehensive reports and summary statistics.

## Features

### Quality Control

* Missing genotype analysis
* Per-chromosome missingness
* Heterozygosity rate calculation
* Automated QC PDF report

### ClinVar Annotation

* Variant matching against ClinVar
* Clinical significance classification
* Pathogenic and likely pathogenic variant identification
* Summary metrics and PDF report generation

### PharmGKB Annotation

* Drug efficacy variants
* Drug toxicity variants
* Drug metabolism variants
* Drug dosage variants
* Pharmacogenomic PDF report

### Privacy

All analyses are performed locally. No genomic data is uploaded to external servers.

## Notebooks and Reproducible Workflows

This repository includes both standalone Python scripts and Jupyter notebooks.

The notebooks document the development of the pipeline and provide a step-by-step explanation of the analyses, making them useful for users interested in understanding the methodology or adapting the workflow to their own projects.

The standalone scripts are intended for users who simply want to run the analyses and generate reports without interacting with the underlying code.

Available notebooks:

* **01_QC.ipynb** – Data cleaning, quality control metrics, and QC report generation.
* **02_ClinVar_analysis.ipynb** – Clinical variant annotation using ClinVar.
* **03_PharmGKB_analysis.ipynb** – Pharmacogenomic annotation using PharmGKB.

Users can choose either approach depending on their needs:

* **Scripts** for automated report generation.
* **Notebooks** for transparency, reproducibility, and educational purposes.


## Repository Structure

```text
23andMe-Analysis/
│
├── data/
│   ├── raw/
│   ├── processed/
│   ├── clinvar/
│   └── pharmgkb/
│
├── notebooks/
│   ├── 01_QC.ipynb
│   ├── 02_ClinVar_analysis.ipynb
│   └── 03_PharmGKB_analysis.ipynb
│
├── scripts/
│   ├── run_QC.py
│   ├── run_ClinVar.py
│   └── run_PharmGKB.py
│
├── src/
│   ├── QC.py
│   ├── ClinVar.py
│   ├── pharmGKB.py
│   └── download_datasets.py
│
├── results/
├── requirements.txt
└── README.md
```

---

## Installation

Clone the repository:

```bash
git clone https://github.com/luisinadin/23andMe-Analysis.git
cd 23andMe-Analysis
```

Install dependencies:

```bash
pip install -r requirements.txt
```

---

## Input Data

The pipeline is designed for raw genotype files downloaded from 23andMe.

Example input format:

```text
rsid    chromosome    position    genotype
rs3094315    1    752566    AA
rs12562034   1    768448    GG
```

A small example dataset is provided for testing purposes.

---

## Running the Pipeline

### 1. Quality Control

```bash
python scripts/run_QC.py --input data/raw/example.txt
```

Outputs:

* QC metrics (.csv and .json)
* QC plots
* PDF QC report
* Cleaned parquet dataset

### 2. ClinVar Annotation

```bash
python scripts/run_ClinVar.py \
    --raw data/raw/example_23andme.txt \
    --clean data/processed/23andme_clean.parquet
```

Outputs:

* Annotated ClinVar variants
* Summary metrics
* PDF ClinVar report

### 3. PharmGKB Analysis

```bash
python scripts/run_PharmGKB.py \
    --raw data/raw/example_23andme.txt \
    --clean data/processed/23andme_clean.parquet
```

Outputs:

* Pharmacogenomic annotations
* Summary metrics
* PDF PharmGKB report

---

## Databases

This project uses publicly available resources:

* ClinVar for clinical variant interpretation
* PharmGKB for pharmacogenomic annotations

The required datasets are downloaded automatically when running the corresponding analysis modules.

---

## Limitations

* 23andMe data represents a genotyping array and does not provide whole-genome sequencing coverage.
* Absence of a variant in the results does not imply absence of the variant in the genome.
* Pharmacogenomic annotations are based on currently available evidence and should not be used for clinical decision-making.
* Clinical variant annotations are provided for educational and research purposes only.

---

## Disclaimer

This software is intended for educational and research purposes only and is not a medical device. Results should not be used for diagnosis, treatment decisions, or medical advice. Consult a qualified healthcare professional for any medical concerns.
