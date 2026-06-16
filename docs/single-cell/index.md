# Single-cell

> One cell at a time. The modality that broke open the cellular diversity that bulk methods average over.

A bulk RNA-seq sample is a smoothie — gene expression is averaged across millions of cells. A single-cell experiment is a fruit salad — you can taste each cell separately. The consequence is that *rare* cell populations, *transient* states, and *cell-type-specific* responses become visible.

## Chapters

- **[Single-cell RNA-seq](scrnaseq.md)** — droplet (10x Chromium) vs plate-based (Smart-seq3) protocols, raw-counts → filtered AnnData, doublet detection, normalisation, dimensionality reduction, clustering, automated annotation with Scanpy / Seurat / scVI.
- **[Spatial transcriptomics](spatial.md)** — Visium (spot-level), Xenium / MERSCOPE / CosMx (in-situ single-cell), Slide-seq, Stereo-seq; deconvolution; cell–cell-contact analysis.
- **[Single-cell ATAC & multimodal](multiomics.md)** — scATAC-seq, CITE-seq (RNA + surface protein), 10x Multiome (RNA + ATAC from the same cell), totalVI / MultiVI integration.
- **[Trajectories & cell–cell communication](trajectories.md)** — pseudotime (Slingshot, Monocle 3, PAGA), RNA velocity (scVelo, dynamo), cell–cell signalling (CellChat, NicheNet, Squidpy).

## Why single-cell is its own section

The data shape is fundamentally different:

| Aspect | Bulk RNA-seq | Single-cell RNA-seq |
|---|---|---|
| Sample size | 10s – 100s | 1,000s – 1,000,000s |
| Counts per gene | 1,000s – 10,000s | 0 – 10s |
| Dropouts | ~0 | Most genes are 0 in most cells |
| Batch effect axis | Library, lane | Donor, sample, kit version, capture run, technology |
| Reference object | DataFrame (n × p) | AnnData (cells × genes + obs + var + obsm + obsp + uns) |
| Statistical model | NB GLM | NB / ZINB / Bernoulli + latent variables |

A senior bioinformatician should be fluent in both the bulk and the single-cell idioms — they answer different questions about the same biology.

## The standard scRNA-seq pipeline (10x Chromium)

```mermaid
flowchart LR
    A[Raw FASTQs<br/>R1: cell barcode + UMI<br/>R2: cDNA] -->|Cell Ranger<br/>STARsolo<br/>alevin-fry| B[Filtered<br/>cells × genes counts]
    B -->|scanpy / Seurat| C[QC + doublet removal]
    C -->|normalise + HVG + PCA| D[Embedding]
    D -->|neighbours + UMAP + Leiden| E[Clusters]
    E -->|marker genes + reference| F[Annotated cell types]
    F -->|DE + composition + trajectory| G[Biology]
    style A fill:#fff,stroke:#888
    style G fill:#e0fff0,stroke:#444
```

The chapters expand each step.
