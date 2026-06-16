# Tutorials

> Five end-to-end walkthroughs. Each takes you from raw inputs to a defensible result.

The chapters elsewhere in the handbook are organised by concept. The tutorials are organised by *workflow* — start to finish, with every command, every config, every figure.

## The five tutorials

1. **[End-to-end variant calling](variant-calling-walkthrough.md)** — FASTQ → BAM → VCF → annotated TSV → ClinVar-aware report for one trio (parent + parent + proband). Uses nf-core/sarek as the pipeline engine. The reference workflow for a clinical-grade germline call.
2. **[Bulk RNA-seq differential expression](rnaseq-de.md)** — FASTQ → counts (Salmon + tximport) → DESeq2 differential expression → GSEA → publication-style volcano + heatmap figure. The reference workflow for a wet-lab follow-up paper.
3. **[Single-cell clustering & annotation](scrnaseq.md)** — 10x Chromium FASTQs → Cell Ranger → filtered AnnData → QC + doublet detection → integration across samples with scVI → clustering → cell-type annotation against a reference atlas → marker discovery. The reference workflow for a single-cell paper.
4. **[Multi-omics integration](multi-omics-integration.md)** — combine bulk RNA + DNA methylation + proteomics from the same cohort using MOFA+ → discover latent factors → associate factors with clinical outcomes → report. The reference workflow for a multi-layer biomarker study.
5. **[Capstone — FASTQ to clinical report](capstone.md)** — the synthesis exercise. A single proband whole-exome FASTQ, processed end-to-end into a ClinVar-cross-referenced, ACMG/AMP-style draft variant report. Touches every section of the handbook.

## What every tutorial promises

- **A specific dataset.** No `# load your data here` — each tutorial uses a publicly available, sub-sampled fixture that runs on a laptop in minutes (or a workstation in an hour).
- **The exact commands.** Copy-pasteable. No hidden setup. Every external download is one line.
- **The expected outputs.** What the file looks like, what the figure looks like, how to tell if something went wrong.
- **The pitfalls.** The two or three things that always break for a first-time user, called out in an admonition.
- **Where the chapter would have explained more.** Every step links back to the concept chapter that covers it in depth.

## How long they take

| Tutorial | Wall-clock on a laptop | Wall-clock on an HPC node | Concepts covered |
|---|---|---|---|
| Variant calling | 30 min (chr22 subset) | 6 h (full WGS) | Fundamentals, Genomics, Data engineering |
| Bulk RNA-seq | 20 min | 1 h | Fundamentals, Transcriptomics |
| Single-cell | 45 min | 3 h | Fundamentals, Single-cell, AI/ML |
| Multi-omics | 30 min | 2 h | Multi-omics, AI/ML |
| Capstone | 2 h | 8 h | Everything |

## Recommended order

If you read [Reading paths](../paths/index.md), each path ends in one of these tutorials. If you're not following a path, start with **Variant calling** — it's the most concrete and touches the most fundamentals.
