# Spatial transcriptomics

> Single-cell transcriptomics with X-Y coordinates. The modality that puts cell types back into their tissue context — and forces a whole new layer of methods on the existing scRNA-seq stack.

A spatial experiment measures gene expression *and* the location it came from. The platforms split cleanly into two families: **sequencing-based** (Visium, Slide-seq, Stereo-seq) that capture transcripts on a spatial array and sequence them, and **imaging-based** (Xenium, MERSCOPE, CosMx) that hybridise fluorescent probes for a pre-selected gene panel and image the tissue at high resolution.

```mermaid
flowchart TB
    SP["Spatial transcriptomics"]
    SP --> SEQ["Sequencing-based<br/>(unbiased transcriptome)"]
    SP --> IMG["Imaging-based<br/>(panel of 100–1000 genes)"]
    SEQ --> V["Visium<br/>~100 µm spots"]
    SEQ --> VHD["Visium HD<br/>2-8 µm bins"]
    SEQ --> SS["Slide-seq / Slide-seqV2<br/>~10 µm beads"]
    SEQ --> ST["Stereo-seq<br/>sub-micron DNB"]
    IMG --> X["Xenium<br/>~300 genes"]
    IMG --> M["MERSCOPE<br/>~500 genes"]
    IMG --> CN["CosMx<br/>~1000 genes (RNA)<br/>~6000 in 2024+ panels"]
    style SP fill:#fff,stroke:#888
    style SEQ fill:#e0e0ff,stroke:#444
    style IMG fill:#ffe0e0,stroke:#444
```

## The platforms — what each measures

| Platform | Resolution | Capture mode | Genes measured | Practical reality |
|---|---|---|---|---|
| **10x Visium** | 55 µm spot, 100 µm centre-centre | Capture spots on slide; sequencing | Whole transcriptome | ~5,000 spots per capture area; **multiple cells per spot** in most tissue — needs deconvolution |
| **Visium HD**[^visiumhd] | 2 µm bin (binned to 8 / 16 µm) | Continuous capture grid; sequencing | Whole transcriptome | Near single-cell in dense tissue; the modern 10x default |
| **Slide-seq / Slide-seqV2**[^slideseq] | ~10 µm beads | Bead-bound barcodes; sequencing | Whole transcriptome | Beadpacks on a slide; resolution between Visium and Stereo-seq |
| **Stereo-seq**[^stereoseq] | ~500 nm DNB | DNB array on slide; sequencing | Whole transcriptome | Sub-cellular resolution at very large field of view; data volume is the challenge |
| **10x Xenium**[^xenium] | Sub-cellular (~200 nm) | Padlock-probe in-situ hybridisation + imaging | ~300–500 (designed panel) | True single-cell, segmented in image space |
| **Vizgen MERSCOPE**[^merfish] | Sub-cellular (~100 nm) | Combinatorial smFISH (MERFISH) | ~500 | Lower throughput than Xenium; very accurate quantification |
| **NanoString CosMx**[^cosmx] | Sub-cellular | Padlock probes; imaging | 1,000+ (RNA), 6,000+ in newer panels; can multiplex with protein | High plex; established protein panels |

The single most important practical distinction is **spot-level vs single-cell**.

- **Visium** is *spot-level*. Each spot covers ~5–30 cells in human tissue. You cannot directly call cell types per spot — you have to *deconvolve* a mixture.
- **Xenium / MERSCOPE / CosMx / Visium HD** are *cell-level* (after segmentation). You get per-cell counts, the same shape as scRNA-seq data, plus an x-y coordinate.

This drives the methods: Visium needs deconvolution; the imaging platforms need cell segmentation. The downstream spatial-statistics layer (neighbourhood analysis, niche calling) is shared.

## The Visium deconvolution problem

A Visium spot contains a mixture of cells. The observed gene-expression vector is approximately a weighted sum of cell-type-specific expression profiles, weighted by cell-type proportions in that spot. The deconvolution problem is to estimate those proportions per spot, given:

1. The spot's transcriptome (observed).
2. A reference scRNA-seq atlas with known cell-type-specific expression (external).

This is a constrained matrix factorisation. The credible toolbox:

| Tool | Model | Strength |
|---|---|---|
| **cell2location**[^cell2location] | Bayesian hierarchical NB; estimates absolute cell counts per spot | Atlas-scale; uncertainty estimates; the current standard |
| **RCTD**[^rctd] | Maximum-likelihood NB with platform-effect correction | Robust to platform differences; fast |
| **Stereoscope**[^stereoscope] | Variational autoencoder on NB likelihood | Tight integration with scVI ecosystem |
| **Tangram**[^tangram] | Maps single cells onto spots via optimisation of cosine similarity | Useful when reference and spatial come from the same tissue; less probabilistic |
| **SpatialDWLS, SPOTlight** | NMF / dampened weighted least squares | Older but simple |

For a 2026 production pipeline: **cell2location** if you have a deep, well-annotated reference; **RCTD** as the fast first pass. Run both, sanity-check on agreement.

```python
import cell2location
import scanpy as sc

ref = sc.read_h5ad("reference_atlas.h5ad")          # well-annotated scRNA-seq
adata = sc.read_visium("spaceranger_out/sample/outs/")

# Estimate cell-type signatures from reference
cell2location.models.RegressionModel.setup_anndata(ref, batch_key="donor",
                                                   labels_key="cell_type")
ref_model = cell2location.models.RegressionModel(ref)
ref_model.train(max_epochs=300)
inf_aver = ref_model.export_posterior(ref)

# Deconvolve Visium spots
cell2location.models.Cell2location.setup_anndata(adata, batch_key="sample")
mod = cell2location.models.Cell2location(adata, cell_state_df=inf_aver,
                                          N_cells_per_location=20,
                                          detection_alpha=20)
mod.train(max_epochs=30000, batch_size=None)
adata.obsm["q05_cell_abundance_w_sf"] = \
    mod.export_posterior(adata)["q05_cell_abundance_w_sf"]
```

The `N_cells_per_location` prior is the most consequential hyperparameter — it pins the model on how many cells a typical spot covers. Estimate from a histology image (DAPI-stained nuclei count per spot region) or use the published per-tissue defaults from the cell2location paper.

## Imaging-based platforms — segmentation is the hard step

For Xenium, MERSCOPE, CosMx, and Visium HD, the data arrive as per-transcript x-y coordinates *plus* a registered image (DAPI, multi-channel IF, or H&E). Turning transcripts into per-cell counts requires **cell segmentation**: drawing the cell boundary for each cell from the image.

| Tool | Strategy |
|---|---|
| **Cellpose**[^cellpose] | Pre-trained CNN; the de facto default for fluorescent nuclear/membrane channels |
| **StarDist**[^stardist] | Star-convex shape prior; nuclear segmentation; very robust |
| **Baysor**[^baysor] | Bayesian segmentation using transcript point clouds (no image required) |
| **DeepCell / Mesmer**[^mesmer] | Multi-channel IF segmentation; pre-trained |
| **Nuclei expansion** (vendor default) | Segment nuclei → expand N µm | Simple but crude |

The vendor stacks (Xenium Onboard Analysis, MERSCOPE Vizualizer, CosMx AtoMx) ship a default segmentation that is usable but rarely optimal. For publication-grade work, segment yourself with Cellpose or Baysor and assign transcripts to cells. Baysor in particular is the right choice when nuclei imaging is poor but transcripts are clean.

## A scanpy / squidpy workflow

`squidpy`[^squidpy] is the spatial extension of scanpy. It accepts the standard `AnnData` with `adata.obsm["spatial"]` containing x-y coordinates and runs spatial-statistics on top of the usual single-cell pipeline.

```python
import scanpy as sc
import squidpy as sq

adata = sc.read_visium("spaceranger_out/sample/outs/")
adata.var_names_make_unique()
sc.pp.calculate_qc_metrics(adata, inplace=True)
sc.pp.normalize_total(adata); sc.pp.log1p(adata)
sc.pp.highly_variable_genes(adata, n_top_genes=2000)
sc.pp.scale(adata)
sc.tl.pca(adata); sc.pp.neighbors(adata); sc.tl.umap(adata); sc.tl.leiden(adata)

# Spatial-graph–level analyses
sq.gr.spatial_neighbors(adata, coord_type="generic", n_neighs=6)

# Spatial autocorrelation per gene (Moran's I)
sq.gr.spatial_autocorr(adata, genes=adata.var_names[:1000], mode="moran")

# Neighbourhood enrichment between clusters
sq.gr.nhood_enrichment(adata, cluster_key="leiden")
sq.pl.nhood_enrichment(adata, cluster_key="leiden")

# Co-occurrence across radii
sq.gr.co_occurrence(adata, cluster_key="leiden")

sq.pl.spatial_scatter(adata, color=["leiden", "TP53"])
```

The three squidpy primitives worth knowing:

1. **`spatial_neighbors`** — builds the cell × cell adjacency graph (k-NN or Delaunay).
2. **`spatial_autocorr`** — Moran's I per gene; identifies genes whose expression is spatially structured.
3. **`nhood_enrichment`** — for each pair of clusters, is the observed adjacency more or less than random?

For interactive exploration of large spatial datasets, **Giotto**[^giotto] (R) and the **OME-Zarr → Vitessce**[^vitessce] stack (web-based) are the production-grade visualisation layers.

## Spatial domain detection

Beyond clusters-in-expression-space, you want **clusters-in-space** — regions of the tissue that are transcriptionally coherent. The dedicated tools:

| Tool | Approach |
|---|---|
| **BayesSpace**[^bayesspace] | Bayesian model with spatial prior; especially good for Visium |
| **STAGATE** | Graph attention autoencoder on spatial neighbours |
| **GraphST** | Self-supervised contrastive graph learning |
| **SpaGCN** | Graph convolutional network with histology integration |

For Visium-scale data with histology, BayesSpace is a robust default; for newer high-resolution platforms, the GNN-based methods scale better.

## Integrating across slides and modalities

A typical project has multiple tissue sections, multiple donors, possibly mixed platforms. Use the same integration tools as in single-cell (Harmony, scVI, scANVI on the gene-expression dimension), then bring spatial information back in for niche-level analyses. **PASTE**[^paste] handles section-to-section alignment when you need a common coordinate frame across serial sections.

For Xenium + matched scRNA-seq, **scVI** with the spatial data as a separate batch works; for principled joint modelling, **MEFISTO** (multi-omics factor analysis with structured spatial priors) and **STAlign** are emerging options.

## OME-Zarr and Vitessce — modern infrastructure

The data volumes for Visium HD or Stereo-seq are large — millions of cells, gigabytes of registered images. The community is converging on **OME-Zarr**[^omezarr] (chunked, multi-resolution, cloud-native arrays) as the format for spatial data, and **Vitessce** as the browser-based visualiser. The SpatialData[^spatialdata] Python library bridges scanpy / squidpy and OME-Zarr; it stores images, points, shapes, and tables in one self-consistent object.

```python
from spatialdata_io import xenium

sdata = xenium("xenium_output/")
# sdata is a SpatialData object with images, transcripts, cells, nuclei
sdata.write("sample.zarr")
```

The win is composability: one `SpatialData` object can hold a Visium spot grid, a Xenium nucleus segmentation, a registered H&E image, and matched scRNA-seq, all sharing the same coordinate frame.

## Pitfalls

- **Treating Visium spots as single cells.** A Visium spot is a mixture; deconvolution or direct interpretation depends on what you actually want.
- **Vendor segmentation in imaging panels.** Default nuclei-expansion segmentation under-assigns cytoplasmic transcripts and over-assigns boundary transcripts. Re-segment.
- **Probe selection bias.** Xenium / MERSCOPE / CosMx panels are *designed*. The genes you didn't include don't exist in your data. Choose the panel deliberately — and report it.
- **Negative-control probes.** Imaging platforms emit blank/negative-control probe counts per cell — use them to estimate background and cells with elevated blanks are usually misassignments.
- **Cell-type labels from a reference atlas.** Whole-organ scRNA-seq atlases may not contain the tissue-specific cell states present in your slide. Validate label transfer against canonical markers.
- **One section as "the spatial answer".** Two adjacent sections from the same block can show structurally different niches due to natural tissue heterogeneity. Replicate.
- **Mixing Visium and Visium HD in one analysis.** The spot-level data and bin-level data have systematically different sparsity; treat as separate batches.

## When you don't actually need spatial

If your biological question is "is gene X up in condition A vs B in cell type Y?", scRNA-seq alone is often the answer. Spatial transcriptomics earns its cost when:

- **Tissue architecture matters** (tumour-stroma interactions, anatomical zonation, layered tissues like cortex).
- **Cell-cell signalling depends on physical proximity** (see [Trajectories → cell-cell communication](trajectories.md)).
- **Rare cells are spatially defined** (e.g. stem-cell niches, tertiary lymphoid structures).

For "what cell types are here", you may not need it.

## References

1. **Ståhl PL, Salmén F, Vickovic S, et al.** Visualization and analysis of gene expression in tissue sections by spatial transcriptomics. *Science.* 2016;353:78-82. [doi:10.1126/science.aaf2403](https://doi.org/10.1126/science.aaf2403)
2. **Oliveira MF, Romero JP, Chung M, et al.** Characterization of immune cell populations in the tumor microenvironment of colorectal cancer using high definition spatial profiling. *bioRxiv.* 2024. [doi:10.1101/2024.06.04.597233](https://doi.org/10.1101/2024.06.04.597233) [^visiumhd]
3. **Rodriques SG, Stickels RR, Goeva A, et al.** Slide-seq: A scalable technology for measuring genome-wide expression at high spatial resolution. *Science.* 2019;363:1463-1467. [doi:10.1126/science.aaw1219](https://doi.org/10.1126/science.aaw1219) [^slideseq]
4. **Chen A, Liao S, Cheng M, et al.** Spatiotemporal transcriptomic atlas of mouse organogenesis using DNA nanoball-patterned arrays. *Cell.* 2022;185(10):1777-1792.e21. [doi:10.1016/j.cell.2022.04.003](https://doi.org/10.1016/j.cell.2022.04.003) [^stereoseq]
5. **Janesick A, Shelansky R, Gottscho AD, et al.** High resolution mapping of the tumor microenvironment using integrated single-cell, spatial and in situ analysis. *Nat Commun.* 2023;14:8353. [doi:10.1038/s41467-023-43458-x](https://doi.org/10.1038/s41467-023-43458-x) [^xenium]
6. **Chen KH, Boettiger AN, Moffitt JR, Wang S, Zhuang X.** Spatially resolved, highly multiplexed RNA profiling in single cells. *Science.* 2015;348:aaa6090. [doi:10.1126/science.aaa6090](https://doi.org/10.1126/science.aaa6090) [^merfish]
7. **He S, Bhatt R, Brown C, et al.** High-plex imaging of RNA and proteins at subcellular resolution in fixed tissue by spatial molecular imaging. *Nat Biotechnol.* 2022;40:1794-1806. [doi:10.1038/s41587-022-01483-z](https://doi.org/10.1038/s41587-022-01483-z) [^cosmx]
8. **Kleshchevnikov V, Shmatko A, Dann E, et al.** Cell2location maps fine-grained cell types in spatial transcriptomics. *Nat Biotechnol.* 2022;40:661-671. [doi:10.1038/s41587-021-01139-4](https://doi.org/10.1038/s41587-021-01139-4) [^cell2location]
9. **Cable DM, Murray E, Zou LS, et al.** Robust decomposition of cell type mixtures in spatial transcriptomics. *Nat Biotechnol.* 2022;40:517-526. [doi:10.1038/s41587-021-00830-w](https://doi.org/10.1038/s41587-021-00830-w) [^rctd]
10. **Andersson A, Bergenstråhle J, Asp M, et al.** Single-cell and spatial transcriptomics enables the joint analysis of two diseases. *Nat Commun.* 2020;11:6386. (Stereoscope) [doi:10.1038/s41467-020-19999-w](https://doi.org/10.1038/s41467-020-19999-w) [^stereoscope]
11. **Biancalani T, Scalia G, Buffoni L, et al.** Deep learning and alignment of spatially resolved single-cell transcriptomes with Tangram. *Nat Methods.* 2021;18:1352-1362. [doi:10.1038/s41592-021-01264-7](https://doi.org/10.1038/s41592-021-01264-7) [^tangram]
12. **Palla G, Spitzer H, Klein M, et al.** Squidpy: a scalable framework for spatial omics analysis. *Nat Methods.* 2022;19:171-178. [doi:10.1038/s41592-021-01358-2](https://doi.org/10.1038/s41592-021-01358-2) [^squidpy]
13. **Dries R, Zhu Q, Dong R, et al.** Giotto: a toolbox for integrative analysis and visualization of spatial expression data. *Genome Biol.* 2021;22:78. [doi:10.1186/s13059-021-02286-2](https://doi.org/10.1186/s13059-021-02286-2) [^giotto]
14. **Stringer C, Wang T, Michaelos M, Pachitariu M.** Cellpose: a generalist algorithm for cellular segmentation. *Nat Methods.* 2021;18:100-106. [doi:10.1038/s41592-020-01018-x](https://doi.org/10.1038/s41592-020-01018-x) [^cellpose]
15. **Schmidt U, Weigert M, Broaddus C, Myers G.** Cell detection with star-convex polygons. *MICCAI.* 2018. [doi:10.1007/978-3-030-00934-2_30](https://doi.org/10.1007/978-3-030-00934-2_30) [^stardist]
16. **Petukhov V, Xu RJ, Soldatov RA, et al.** Cell segmentation in imaging-based spatial transcriptomics. *Nat Biotechnol.* 2022;40:345-354. [doi:10.1038/s41587-021-01044-w](https://doi.org/10.1038/s41587-021-01044-w) [^baysor]
17. **Greenwald NF, Miller G, Moen E, et al.** Whole-cell segmentation of tissue images with human-level performance using large-scale data annotation and deep learning. *Nat Biotechnol.* 2022;40:555-565. [doi:10.1038/s41587-021-01094-0](https://doi.org/10.1038/s41587-021-01094-0) [^mesmer]
18. **Zhao E, Stone MR, Ren X, et al.** Spatial transcriptomics at subspot resolution with BayesSpace. *Nat Biotechnol.* 2021;39:1375-1384. [doi:10.1038/s41587-021-00935-2](https://doi.org/10.1038/s41587-021-00935-2) [^bayesspace]
19. **Zeira R, Land M, Strzalkowski A, Raphael BJ.** Alignment and integration of spatial transcriptomics data. *Nat Methods.* 2022;19:567-575. [doi:10.1038/s41592-022-01459-6](https://doi.org/10.1038/s41592-022-01459-6) [^paste]
20. **Marconato L, Palla G, Yamauchi KA, et al.** SpatialData: an open and universal data framework for spatial omics. *Nat Methods.* 2024. [doi:10.1038/s41592-024-02212-x](https://doi.org/10.1038/s41592-024-02212-x) [^spatialdata]
21. **Moore J, Allan C, Besson S, et al.** OME-NGFF: a next-generation file format for expanding bioimaging data-access strategies. *Nat Methods.* 2021;18:1496-1498. [doi:10.1038/s41592-021-01326-w](https://doi.org/10.1038/s41592-021-01326-w) [^omezarr]
22. **Keller MS, Gold I, McCallum C, et al.** Vitessce: a framework for integrative visualization of multi-modal and spatially-resolved single-cell data. *OSF Preprints.* 2021. [doi:10.31219/osf.io/y8thv](https://doi.org/10.31219/osf.io/y8thv) [^vitessce]

## Where to next

[Single-cell ATAC & multimodal](multiomics.md) — when chromatin accessibility or surface protein joins the transcriptome on the same cell.
