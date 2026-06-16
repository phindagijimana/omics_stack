# Single-cell ATAC & multimodal

> When RNA isn't enough. scATAC-seq, CITE-seq, and 10x Multiome capture chromatin, surface protein, or both alongside the transcriptome in the same cell. The latent-variable models that integrate them are the most active corner of computational single-cell biology.

A single-modality scRNA-seq tells you *what genes a cell expresses*. A multimodal experiment tells you *what regulatory elements are open* (ATAC), *what proteins decorate the surface* (CITE-seq), *what isoforms are present* (long-read scRNA), or some combination. Each adds a complementary view of cell state — and each requires its own QC, integration, and analysis.

```mermaid
flowchart LR
    A[Single cell] --> R[RNA-seq<br/>genes × cells]
    A --> T[ATAC-seq<br/>open peaks × cells]
    A --> P[Surface protein<br/>antibody-barcode × cells]
    R -->|scVI / scanpy| RM[RNA latent]
    T -->|signac / snapATAC2 / ArchR| TM[ATAC latent]
    P -->|totalVI| PM[RNA+protein latent]
    RM --> J[Joint embedding]
    TM --> J
    PM --> J
    J -->|MultiVI / MOFA+ / GLUE| BIO[Multi-modal biology]
    style A fill:#fff,stroke:#888
    style BIO fill:#e0fff0,stroke:#444
```

## scATAC-seq — chromatin accessibility one cell at a time

ATAC-seq (Assay for Transposase-Accessible Chromatin) tags open chromatin by inserting sequencing adapters wherever Tn5 transposase can access DNA. The single-cell version adapts this to droplet (10x scATAC), combinatorial indexing (sciATAC, snATAC), or plate-based formats.

The data shape: **peaks × cells**, with binary-ish counts (0, 1, or rarely 2 per peak per cell, because each cell only has two copies of any locus). Sparser than scRNA-seq by ~10× — a single cell has 1–10k peaks accessible out of ~100k total peaks in the genome.

### Tools

| Tool | Language | Strength |
|---|---|---|
| **Signac**[^signac] | R, Seurat-compatible | Mature; integrates with Seurat v4/v5 ecosystem |
| **ArchR**[^archr] | R | Optimised for very large datasets (millions of cells); on-disk storage |
| **snapATAC2**[^snapatac2] | Python | Modern Python alternative; HDF5-backed; integrates with scanpy |
| **EpiScanpy** | Python | scanpy-style API for ATAC; lighter touch |

For a Python-first stack: **snapATAC2**. For an R-first stack: **Signac** for cohorts up to ~500k cells, **ArchR** beyond.

### The pipeline

1. **Per-sample QC.** TSS enrichment score (target > 4 for human), fraction of reads in peaks (FRiP, > 0.3), nucleosome banding pattern in fragment-length distribution, number of unique fragments per cell.
2. **Peak calling per cluster.** MACS2 on the aggregated reads of each preliminary cluster, then re-quantify per cell on the union peak set. **Do not** peak-call once on the whole dataset — you lose rare cell types whose peaks are diluted out.
3. **Latent-space embedding.** TF-IDF + LSI / SVD is the classical choice; cisTopic / topic-model approaches and snapATAC2's spectral embedding are modern alternatives.
4. **Batch correction.** Harmony works on the LSI embedding; for deeper integration use Peakvi / scVI on binarised peaks.
5. **Cluster + annotate** using the same Leiden + marker logic as scRNA-seq, but on accessibility patterns.

### Gene activity scoring

A cell-type call directly from peaks is hard because peaks are not as intuitive as genes. The standard trick is to compute a **gene activity score** per cell: sum the ATAC fragments in a window around each gene's TSS (often the gene body + 2 kb upstream). This gives a pseudo-expression matrix you can compare directly to scRNA-seq references.

In Signac:

```r
gene.activities <- GeneActivity(atac)
atac[["RNA"]] <- CreateAssayObject(counts = gene.activities)
DefaultAssay(atac) <- "RNA"
atac <- NormalizeData(atac)
```

Gene-activity scores are noisy proxies — distal enhancers don't contribute. But they're good enough for first-pass cell-type annotation and for label transfer from a matched scRNA reference.

### Motif analysis

Open chromatin is meaningful because it harbours TF binding sites. Per-cluster motif enrichment uses **chromVAR**[^chromvar] (chromVAR-style deviation scores per cell) or **HOMER** / **MEME** on the peak set.

```r
library(chromVAR)
library(JASPAR2024)
library(TFBSTools)

motifs <- getMatrixSet(JASPAR2024, opts = list(species = 9606))
atac <- AddMotifs(atac, genome = BSgenome.Hsapiens.UCSC.hg38, pfm = motifs)
atac <- RunChromVAR(atac, genome = BSgenome.Hsapiens.UCSC.hg38)

DefaultAssay(atac) <- "chromvar"
FeaturePlot(atac, features = c("MA0080.5"))   # SPI1 / PU.1 motif
```

The output per cell per TF motif is a deviation score — high score means that motif is over-represented in this cell's open peaks vs the population average. Differential motif accessibility between clusters identifies the transcription factors driving cell-state distinctions.

## CITE-seq — RNA plus surface protein

**CITE-seq**[^citeseq] (Cellular Indexing of Transcriptomes and Epitopes by Sequencing) co-stains cells with **oligo-tagged antibodies** before droplet capture. Each antibody carries a DNA barcode; reads of these barcodes are quantified alongside cDNA, producing two matrices per cell — RNA (~20k genes) and ADT / antibody-derived tag counts (typically 30–200 protein markers).

Key data characteristics:

- ADT counts are sparser per marker but more saturated per cell (most cells express most markers at *some* level — proteins persist, mRNA turns over).
- Background staining is meaningful (~1–10% of "expression" is non-specific binding).
- Isotype controls should be panelled in for background subtraction.

### Normalisation

CLR (centred log-ratio) per cell, or **DSB**[^dsb] (Denoising and Scaling for protein data; uses empty droplets to estimate background) for principled background subtraction. DSB is increasingly the standard for CITE-seq with > 50 markers.

### Integration — totalVI

**totalVI**[^totalvi] is the principled joint model: a VAE that takes RNA and ADT counts on the same cells, models each with their appropriate likelihood (NB for RNA, NB-mixture-with-background for protein), and produces a single latent embedding plus denoised expression for both modalities.

```python
import scvi
scvi.model.TOTALVI.setup_anndata(adata, batch_key="sample",
                                  protein_expression_obsm_key="protein_counts")
model = scvi.model.TOTALVI(adata, n_latent=20)
model.train(max_epochs=300, early_stopping=True)

adata.obsm["X_totalVI"] = model.get_latent_representation()
adata.obsm["denoised_protein"] = model.get_normalized_expression()[1]
```

The denoised protein output is calibrated for downstream differential abundance and dotplot visualisation, without the noise of raw CLR.

### Why CITE-seq matters

For immune profiling, antibody panels (CD3, CD4, CD8, CD19, CD56, CD11c, etc.) give you canonical cell-type calls *immediately* — no marker gene gymnastics. CITE-seq + scRNA combined identifies cell states the RNA alone misses (e.g. functional T-cell exhaustion signatures with surface markers PD-1, TIM-3, LAG-3 confirm protein-level state, not just transcript).

## 10x Multiome — RNA and ATAC from the same cell

10x Multiome captures nuclei, partitions them into droplets, and emits **both** RNA-seq and ATAC-seq libraries from the same nucleus — so for each cell you have a transcriptome and a chromatin-accessibility profile. The cell-barcode is shared between the two libraries.

This is the cleanest version of multi-omics: no integration ambiguity, no donor-level mismatch. You can directly ask *"is this gene's promoter open in cells expressing this gene?"*.

### Tools

| Tool | Approach |
|---|---|
| **MultiVI**[^multivi] | Joint VAE on RNA + ATAC; principled, in scvi-tools |
| **WNN (Weighted Nearest Neighbour, Seurat v4/v5)** | Compute modality-specific neighbour graphs, weight them per cell, build joint graph |
| **Cobolt** | Variational autoencoder, scales well |
| **GLUE**[^glue] | Graph-linked unified embedding; uses prior gene-peak associations |
| **scAI** | NMF-based joint factorisation |

```python
import scvi
scvi.model.MULTIVI.setup_anndata(adata_mvi, batch_key="modality")
model = scvi.model.MULTIVI(adata_mvi,
                            n_genes=(adata_mvi.var["modality"] == "Gene").sum(),
                            n_regions=(adata_mvi.var["modality"] == "Peak").sum())
model.train(max_epochs=500, early_stopping=True)
adata_mvi.obsm["X_MultiVI"] = model.get_latent_representation()
```

### Peak-to-gene linking

With matched RNA and ATAC, you can identify *which peak likely regulates which gene* by correlating per-cell accessibility of nearby peaks with expression of the gene. Signac's `LinkPeaks`, ArchR's `addPeak2GeneLinks`, and SCENIC+ all implement this. The result is a candidate enhancer–gene map that's directly testable with CRISPR or eQTL data.

```r
DefaultAssay(multi) <- "peaks"
multi <- LinkPeaks(multi, peak.assay = "peaks", expression.assay = "RNA",
                   genes.use = c("MYC", "TP53"))
```

Peak-to-gene linking is the closest single-cell gets to inferring **regulatory networks**. SCENIC+[^scenicplus] couples enhancer–gene links with TF motif enrichment to produce TF → enhancer → gene cascades, with cell-type specificity.

## MOFA+ — the panel-agnostic Bayesian factor model

**MOFA+**[^mofa] is the generalist of multimodal integration: a Bayesian group factor analysis that works with any set of modalities (RNA, ATAC, protein, methylation, etc.) and any combination of samples and groups. The output is a small number of factors (latent dimensions), each loaded across modalities, that explain the joint variance.

Use MOFA+ when:

- You have 3+ modalities and want a unified factorisation.
- You have multiple cohorts / groups and want to disentangle shared vs group-specific variation.
- You want explainable factors rather than a black-box embedding.

```python
from mofapy2.run.entry_point import entry_point
ent = entry_point()
ent.set_data_options(scale_groups=False, scale_views=False)
ent.set_data_matrix(data, views_names=["RNA", "ATAC"],
                    groups_names=["donor1", "donor2"])
ent.set_model_options(factors=15, spikeslab_weights=True, ard_weights=True)
ent.set_train_options(iter=1000, convergence_mode="medium")
ent.build(); ent.run()
ent.save("mofa_model.hdf5")
```

The interpretability is the point — each factor's loadings tell you which genes and which peaks define it, and you can causally connect a factor to a covariate (disease status, treatment) via a simple regression.

## Choosing the right multimodal tool

| You have | Tool of choice |
|---|---|
| CITE-seq (RNA + protein) | **totalVI** for integration; **DSB** for normalisation |
| 10x Multiome (RNA + ATAC, same cell) | **MultiVI** or **WNN** (Seurat); **SCENIC+** for regulatory networks |
| scRNA + scATAC, different cells, same tissue | **GLUE** or **scJoint**; matching by anchor genes |
| 3+ modalities, multiple groups | **MOFA+** |
| Very large ATAC alone | **ArchR**; **snapATAC2** |
| First-pass ATAC alone in R | **Signac** |
| First-pass ATAC alone in Python | **snapATAC2** |

## Pitfalls

- **Joint clustering when the modalities disagree.** RNA-defined and ATAC-defined clusters routinely differ. The biology lives in *which* modality is more informative for *which* cell-type axis. Don't force a single clustering on a tissue where the modalities are telling you different things.
- **Peak-set drift.** Peaks called on dataset A and used to count dataset B introduce bias. Re-call peaks per cluster on the combined data, or use a fixed reference peak set (e.g. ENCODE cCREs).
- **CITE-seq background contamination.** Even with isotype controls and DSB, some markers stick non-specifically. Cells that show strong staining for *all* markers are usually dying or doublets.
- **ATAC dropout vs biology.** A cell with zero counts at a peak doesn't mean the peak is closed — it may just mean Tn5 didn't sample there in this cell. Treat ATAC counts as observational, not absolute.
- **Reading peak2gene as causation.** A peak's accessibility correlating with a gene's expression *across cells* is suggestive, not causal. Validate with perturbation (CRISPRi enhancer screens) or independent QTL data.
- **Donor confounding.** Multi-modal panels are expensive; common practice is 1–2 donors per condition. Donor effects can swamp condition effects in any modality. Replicate.
- **Multiome RNA quality.** Nuclei prep for Multiome reduces RNA depth ~2× vs whole-cell scRNA. Expect fewer genes detected per cell.

## References

1. **Stuart T, Srivastava A, Madad S, Lareau CA, Satija R.** Single-cell chromatin state analysis with Signac. *Nat Methods.* 2021;18:1333-1341. [doi:10.1038/s41592-021-01282-5](https://doi.org/10.1038/s41592-021-01282-5) [^signac]
2. **Granja JM, Corces MR, Pierce SE, et al.** ArchR is a scalable software package for integrative single-cell chromatin accessibility analysis. *Nat Genet.* 2021;53:403-411. [doi:10.1038/s41588-021-00790-6](https://doi.org/10.1038/s41588-021-00790-6) [^archr]
3. **Zhang K, Zemke NR, Armand EJ, Ren B.** A fast, scalable and versatile tool for analysis of single-cell omics data. *Nat Methods.* 2024;21:217-227. [doi:10.1038/s41592-023-02139-9](https://doi.org/10.1038/s41592-023-02139-9) [^snapatac2]
4. **Stoeckius M, Hafemeister C, Stephenson W, et al.** Simultaneous epitope and transcriptome measurement in single cells. *Nat Methods.* 2017;14:865-868. [doi:10.1038/nmeth.4380](https://doi.org/10.1038/nmeth.4380) [^citeseq]
5. **Mulè MP, Martins AJ, Tsang JS.** Normalizing and denoising protein expression data from droplet-based single cell profiling. *Nat Commun.* 2022;13:2099. [doi:10.1038/s41467-022-29356-8](https://doi.org/10.1038/s41467-022-29356-8) [^dsb]
6. **Gayoso A, Steier Z, Lopez R, et al.** Joint probabilistic modeling of single-cell multi-omic data with totalVI. *Nat Methods.* 2021;18:272-282. [doi:10.1038/s41592-020-01050-x](https://doi.org/10.1038/s41592-020-01050-x) [^totalvi]
7. **Ashuach T, Gabitto MI, Koodli RV, et al.** MultiVI: deep generative model for the integration of multimodal data. *Nat Methods.* 2023;20:1222-1231. [doi:10.1038/s41592-023-01909-9](https://doi.org/10.1038/s41592-023-01909-9) [^multivi]
8. **Argelaguet R, Arnol D, Bredikhin D, et al.** MOFA+: a statistical framework for comprehensive integration of multi-modal single-cell data. *Genome Biol.* 2020;21:111. [doi:10.1186/s13059-020-02015-1](https://doi.org/10.1186/s13059-020-02015-1) [^mofa]
9. **Schep AN, Wu B, Buenrostro JD, Greenleaf WJ.** chromVAR: inferring transcription-factor-associated accessibility from single-cell epigenomic data. *Nat Methods.* 2017;14:975-978. [doi:10.1038/nmeth.4401](https://doi.org/10.1038/nmeth.4401) [^chromvar]
10. **Cao ZJ, Gao G.** Multi-omics single-cell data integration and regulatory inference with graph-linked embedding. *Nat Biotechnol.* 2022;40:1458-1466. [doi:10.1038/s41587-022-01284-4](https://doi.org/10.1038/s41587-022-01284-4) [^glue]
11. **Bravo González-Blas C, De Winter S, Hulselmans G, et al.** SCENIC+: single-cell multiomic inference of enhancers and gene regulatory networks. *Nat Methods.* 2023;20:1355-1367. [doi:10.1038/s41592-023-01938-4](https://doi.org/10.1038/s41592-023-01938-4) [^scenicplus]
12. **Buenrostro JD, Wu B, Litzenburger UM, et al.** Single-cell chromatin accessibility reveals principles of regulatory variation. *Nature.* 2015;523:486-490. [doi:10.1038/nature14590](https://doi.org/10.1038/nature14590)
13. **Cusanovich DA, Daza R, Adey A, et al.** Multiplex single-cell profiling of chromatin accessibility by combinatorial cellular indexing. *Science.* 2015;348:910-914. [doi:10.1126/science.aab1601](https://doi.org/10.1126/science.aab1601)
14. **Domcke S, Hill AJ, Daza RM, et al.** A human cell atlas of fetal chromatin accessibility. *Science.* 2020;370:eaba7612. [doi:10.1126/science.aba7612](https://doi.org/10.1126/science.aba7612)

## Where to next

[Trajectories & cell-cell communication](trajectories.md) — once cells are typed and integrated, how do they relate over pseudotime and signal to one another?
