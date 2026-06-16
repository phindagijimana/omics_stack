# Getting started

> The 30-minute on-ramp. Start here if you've never touched genomics data or shell tooling before.

The rest of the handbook assumes you have a working environment, can inspect a FASTQ file, and have run at least one variant call. This mini-section gets you there.

## Four pages, in order

1. **[Installing your environment](install.md)** — Python 3.12, conda / mamba, Apptainer / Docker, `bcftools` / `samtools` / `bwa`, `nf-core/tools`, VS Code remote.
2. **[Your first FASTQ](first-fastq.md)** — inspect, count, and QC raw reads in ~15 lines of shell and Python.
3. **[Your first variant call](first-variant.md)** — align reads with BWA-MEM2, call variants with DeepVariant or GATK on the bundled `sub-tiny` fixture.
4. **[Your first figure](first-figure.md)** — render a publication-style genome-browser / Manhattan / UMAP figure.

By the end of these four pages you'll have done a complete mini-pipeline from raw reads to a saved PNG. After that, [Reading paths](../paths/index.md) helps you choose where to go next.

## Prerequisites

- A Linux or macOS workstation (or WSL2 on Windows).
- Roughly 20 GB of free disk for the fixture data and reference subset.
- A modern Python (3.10+).
- ~30 minutes.

You do **not** need an HPC account, a cloud account, or a clinical-grade reference genome yet. A chr22-only subset of GRCh38 is enough to follow every example.

## A note on terminology

The genomics world uses a *lot* of jargon — FASTQ, BAM, VCF, MAF, h5ad, BWA, GATK, DeepVariant, gnomAD, ClinVar, ACMG, MOFA, scanpy, Seurat, MAGeCK, Cell Ranger. If a term appears in a getting-started page without being defined inline, it has a one-line entry in the [Glossary](../glossary.md). The Fundamentals section is where the long-form definitions live.
