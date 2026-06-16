# Fundamentals

> What an "omics dataset" actually is, and how it gets onto your disk.

```mermaid
flowchart LR
    A[Subject / sample] -->|library prep + sequencer| B[FASTQ]
    B -->|aligner / pseudoaligner| C[BAM / CRAM / counts]
    C -->|variant caller / quantifier| D[VCF / count matrix / AnnData]
    D -->|annotate, filter, integrate| E[Analysis-ready table]
    E --> F[Statistics / ML / Figure / Clinical report]
    style A fill:#fff,stroke:#888
    style F fill:#e0fff0,stroke:#444
```

*<small>The omics-data lifecycle these chapters cover. The same skeleton applies to genomics, transcriptomics, proteomics, and single-cell — only the boxes change.</small>*

If you've never touched omics data before, this is where to start. The section is in four layers:

## Layer 1 — What the data is

1. **[Central dogma & molecular biology](biology.md)** — DNA, RNA, protein, the central dogma, gene structure, regulation, mutation. The biology that every later file format encodes.
2. **[The omics layers](omics-layers.md)** — genomics, transcriptomics, proteomics, metabolomics, epigenomics, microbiomics, single-cell. What each layer measures and why no single layer is enough.
3. **[File formats](file-formats.md)** — FASTQ, BAM/CRAM, VCF/BCF, MAF, BED/GFF/GTF, h5ad / loom / mtx, FASTA, MGF / mzML, idXML. The exact files you'll meet and what's inside them.
4. **[Reference genomes & coordinates](reference-genomes.md)** — GRCh37 vs GRCh38 vs T2T-CHM13, contig names, 0-based vs 1-based, BED vs VCF coordinates, liftover, alt and decoy contigs.

## Layer 2 — How the data is made

5. **[Sequencing technologies](sequencing.md)** — Illumina short-read, PacBio HiFi, Oxford Nanopore, Element AVITI, single-cell (10x, Parse), spatial (Visium, Xenium, MERSCOPE). Read length, error profile, throughput, when to pick each.

## Layer 3 — The pre-analysis layer

6. **[Preprocessing overview](preprocessing.md)** — QC, adapter trimming, deduplication, alignment vs pseudoalignment, BQSR, normalisation. The steps almost every pipeline performs before the real analysis starts.

By the end of this section you'll be able to look at an omics folder you've never seen, identify what's inside, choose tools for it, and reason quantitatively about every step that produced it.

## Where this material lives in the bigger picture

The fundamentals section answers **what is the data and how do I think about it** questions. [Genomics](../genomics/index.md), [Transcriptomics](../transcriptomics/index.md), [Single-cell](../single-cell/index.md), and [Multi-omics](../multi-omics/index.md) are what you compute. [Data engineering](../data-engineering/index.md) is how to do it at scale. [AI / ML](../ai/index.md) is the modern modelling layer. Each later section assumes you've internalised the fundamentals.
