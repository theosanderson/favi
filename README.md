# Favipiravir SARS-CoV-2 Variant Analysis

**Work in Progress**

> **Note:** Any files in this project could have been written with AI assistance (Claude), but under human supervision.

Analysis of SARS-CoV-2 sequencing data from favipiravir-treated hamsters.

## Overview

This project downloads and analyzes Ion Torrent sequencing data from a study of favipiravir treatment effects on SARS-CoV-2 in a hamster model. The pipeline:

1. Downloads SRA data from NCBI S3 (13 samples) and converts to gzipped FASTQ using fasterq-dump
2. Maps reads to SARS-CoV-2 reference genome (NC_045512.2) using BWA MEM
3. Calculates base frequencies at each position using samtools mpileup
4. Identifies mutations present in samples (>2%) but not in the reference strain (<1%)

**Caveat:** This analysis does not currently include adapter or PCR primer trimming, which may affect results at read ends.

## Samples

| SRR ID | Sample Name | Description |
|--------|-------------|-------------|
| SRR12445037 | Strain | Reference strain |
| SRR12445029 | Hamster_114 | Treated hamster |
| SRR12445030 | Hamster_113 | Treated hamster |
| SRR12445031 | Hamster_100 | Treated hamster |
| SRR12445032 | Hamster_99 | Treated hamster |
| SRR12445033 | Hamster_98 | Treated hamster |
| SRR12445034 | Hamster_97 | Treated hamster |
| SRR12445035 | Hamster_96 | Treated hamster |
| SRR12445036 | Hamster_95 | Treated hamster |
| SRR12445038 | Hamster_116 | Treated hamster |
| SRR12445039 | Hamster_115 | Treated hamster |
| SRR12445040 | Hamster_94 | Treated hamster |
| SRR12445041 | Hamster_93 | Treated hamster |

## Usage

```bash
# Download data (requires SRA toolkit)
# Data is downloaded from S3: https://sra-pub-run-odp.s3.amazonaws.com/sra/SRRXXXXXXX/SRRXXXXXXX

# Run analysis
python analyze_variants.py
```

## Requirements

- Python 3
- pysam
- BWA
- samtools

## Output

- `results/*.bam` - Aligned reads
- `results/*_frequencies.tsv` - Base counts at each position
- `results/mutations.tsv` - Called mutations with frequencies
- `results/mutation_summary.txt` - Summary of mutations per sample

## Data Source

Driouich, J. S., et al. (2021). Favipiravir antiviral efficacy against SARS-CoV-2 in a hamster model. *Nature Communications*, 12, 1735.
https://doi.org/10.1038/s41467-021-21992-w

BioProject: [PRJNA648821](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA648821)
