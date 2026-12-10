# Single-cell atlas of healthy and cirrhotic human liver (GSE136103)

**Author:** Mugambi Isaiah · MSc Bioinformatics and Genomic Medicine, Aston University

A reproducible re-analysis of the human liver single-cell RNA-seq data from Ramachandran et al. (2019, *Nature* 575:512–518), run with R, Seurat and Harmony as SLURM batch jobs on the Aston HPC cluster.

*Work in progress: results and figures are added step by step.*

## Data

GEO accession [GSE136103](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE136103): 20 human liver samples (5 healthy and 5 cirrhotic livers, CD45⁺ immune and CD45⁻ non-immune fractions), 10x Genomics 3′ v2. Blood and mouse samples are not used.

```bash
GEO=https://ftp.ncbi.nlm.nih.gov/geo/series/GSE136nnn/GSE136103/suppl
wget -c $GEO/GSE136103_RAW.tar -P data/
mkdir -p data/raw
tar -xf data/GSE136103_RAW.tar -C data/raw --wildcards 'GSM404115*' 'GSM404116*'
```

## Pipeline

| Step | Script | What it does |
|---|---|---|
| 1 | `scripts/01_load_qc.R` | Load 20 samples, label patient, condition and fraction, compute and plot QC metrics |

## How to run

```bash
conda env create -f environment.yml
mkdir -p logs
sbatch scripts/01_load_qc.slurm
```
