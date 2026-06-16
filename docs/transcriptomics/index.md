# Transcriptomics

> Measuring the transcriptome — which genes are expressed, at what level, in what isoforms, in which tissues.

If [Genomics](../genomics/index.md) is the *blueprint*, transcriptomics is the *running program*. The genome is (almost) the same in every cell of a person; the transcriptome differs between tissues, between cell types, between healthy and diseased states, and across time.

## Chapters

- **[Bulk RNA-seq](bulk-rnaseq.md)** — library preparation (polyA, ribo-depletion, total RNA), alignment (STAR, HISAT2) vs pseudoalignment (Salmon, kallisto), gene-level quantification with `tximport`, QC metrics.
- **[Differential expression](diff-expression.md)** — DESeq2, edgeR, limma-voom; the negative-binomial model; multiple-testing correction; fold-change vs significance; gene-set enrichment (GSEA, fgsea, GOAtools).
- **[Isoforms & alternative splicing](isoforms.md)** — transcript-level quantification, rMATS / SUPPA2 / LeafCutter for differential splicing, why isoform-level inference is genuinely hard from short reads.
- **[Long-read transcriptomics](long-read.md)** — PacBio Iso-Seq and Oxford Nanopore direct-RNA; full-length isoform discovery; SQANTI3 for transcript annotation; when long reads change the answer.

## Three things bulk RNA-seq is good at

1. **Differential expression between groups** — compare disease vs control, treatment vs vehicle, time-point A vs time-point B at the gene level.
2. **Bulk biomarker discovery** — find gene-expression signatures (e.g. immune deconvolution, tumour subtype panels, drug-response predictors).
3. **Reference building** — define expression baselines per tissue, e.g. GTEx, the Human Protein Atlas.

## Three things bulk RNA-seq is *not* good at

1. **Cell-type-specific signals in mixed tissue** — bulk averages across the cell composition. If a treatment activates 1% of cells strongly, the bulk signal washes out. See [Single-cell → scRNA-seq](../single-cell/scrnaseq.md).
2. **Low-expressed transcript discovery** — most short-read library prep undersamples low-abundance transcripts.
3. **Confident isoform-level inference** — you can quantify *known* isoforms; discovering new ones from short reads is unreliable. Long reads change this — see [Long-read transcriptomics](long-read.md).

## Where this material lives in the bigger picture

After bulk, the natural progressions are:

- **[Single-cell](../single-cell/index.md)** — same biology, one cell at a time.
- **[Multi-omics → Integration](../multi-omics/integration.md)** — combine RNA with DNA, protein, ATAC, metabolite.
- **[AI / ML → Foundation models](../ai/foundation-models.md)** — scGPT, Geneformer, Universal Cell Embedding, and the family of large pretrained models that are reshaping the field.
