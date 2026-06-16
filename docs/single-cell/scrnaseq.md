# Single-cell RNA-seq

> Sequencing the transcriptome one cell at a time. The modality that broke open cellular heterogeneity and rebuilt computational biology around `AnnData` and `Seurat` objects.

A scRNA-seq experiment turns ~10,000 cells into a sparse count matrix with millions of entries, then asks: how many cell types are there, what marker genes define them, and how do they differ between conditions? Each step — from barcode parsing to cell-type label — has methodological choices that change the biology you read out.

```mermaid
flowchart LR
    A[Cell suspension<br/>10x Chromium or<br/>Smart-seq3 plates] -->|library prep<br/>+ sequencing| B[Raw FASTQ<br/>R1: CB + UMI<br/>R2: cDNA]
    B -->|Cell Ranger / STARsolo<br/>alevin-fry / kb-python| C[Raw counts<br/>droplets x genes]
    C -->|EmptyDrops / CellBender| D[Real cells<br/>cells x genes]
    D -->|QC + doublet removal<br/>Scrublet / DoubletFinder| E[Filtered AnnData]
    E -->|normalise + HVG + PCA<br/>integrate Harmony / scVI| F[Latent embedding]
    F -->|neighbours + UMAP + Leiden| G[Clusters]
    G -->|marker scoring + CellTypist<br/>reference mapping| H[Annotated cell types]
    H -->|DE + composition + trajectory| I[Biology]
    style A fill:#fff,stroke:#888
    style I fill:#e0fff0,stroke:#444
```

## The two protocol families

| Family | Cells per run | Reads per cell | UMI? | Full-length? | When to use |
|---|---|---|---|---|---|
| **Droplet (10x Chromium, Drop-seq, sci-RNA-seq)** | 1,000 – 1,000,000 | 1k – 50k | Yes | No (3′ or 5′) | The default; cell-type discovery, large atlases |
| **Plate-based (Smart-seq3, Smart-seq2)** | 96 – 1,536 | 100k – 1M | Yes (SS3) / No (SS2) | Yes | Isoform analysis, rare populations sorted by FACS |
| **Combinatorial indexing (sci-RNA-seq3, SPLiT-seq, Parse Evercode)** | 10,000 – 1M+ | 1k – 10k | Yes | No | Massive throughput without microfluidics |

10x Chromium 3′ v3.1 / GEM-X is the modern workhorse: ~10k cells per channel, ~50k reads/cell, ~6k genes detected per cell in tissue. Smart-seq3[^smartseq3] gives you full-length transcript coverage and isoform-level information at the cost of throughput. Choose plate-based when biological depth per cell matters more than census; choose droplet for everything else.

## Raw counts — the four quantifiers

| Tool | Notes |
|---|---|
| **Cell Ranger** | 10x's reference pipeline; STAR-based; opinionated; produces `filtered_feature_bc_matrix.h5` |
| **STARsolo**[^starsolo] | Cell Ranger–equivalent results, open source, faster, easier to scale |
| **alevin-fry**[^alevin] | Salmon-based pseudoalignment; fastest, lowest memory; works with USA-mode (spliced + unspliced) for velocity |
| **kallisto \| bustools**[^kbpython] | Original pseudoalignment-for-scRNA stack; lightweight |

For a production pipeline: **STARsolo for compatibility with the 10x ecosystem, alevin-fry for everything else.** alevin-fry's `USA mode` produces spliced + unspliced + ambiguous counts in one pass, which RNA-velocity downstream tools (see [Trajectories](trajectories.md)) consume directly.

```bash
# alevin-fry USA mode for 10x 3' v3 chemistry
salmon alevin \
    -l ISR \
    -1 sample_R1.fastq.gz \
    -2 sample_R2.fastq.gz \
    -i salmon_index_usa \
    --chromiumV3 \
    -p 16 \
    --sketch \
    --tgMap t2g.tsv \
    -o alevin_out

alevin-fry generate-permit-list -d fw -i alevin_out -o quant_out --expected-ori fw -k
alevin-fry collate -i quant_out -r alevin_out -t 16
alevin-fry quant -i quant_out -r cr-like-em -m t2g.tsv -t 16 -o quant_out/final
```

## The AnnData object — single-cell's lingua franca

`AnnData`[^anndata] is the Python data structure underneath scanpy, scVI, and most modern tools. Its R counterpart is the Seurat object; both contain the same conceptual slots.

```text
AnnData
├── X              cells × genes counts (sparse by default)
├── obs            DataFrame: cell-level metadata (sample, total_counts, %mito, leiden, cell_type)
├── var            DataFrame: gene-level metadata (gene_symbol, highly_variable, mean_counts)
├── obsm           cell-level matrices (X_pca, X_umap, X_scVI)
├── varm           gene-level matrices (PCs)
├── obsp           cell × cell graphs (connectivities, distances)
├── varp           gene × gene graphs (rare)
├── layers         alternative count matrices (raw, spliced, unspliced, scaled)
└── uns            unstructured (cluster colours, pca params, etc.)
```

The fact that **`.X` is conventionally either raw counts or log-normalised** depending on convention is the single most common source of bugs. Standardise: `.X` = log-normalised, `.layers["counts"]` = raw, `.layers["scaled"]` = z-scored on HVGs. Document it in every notebook.

## Empty-droplet removal and ambient RNA

Before you get to "real cells", you have to throw out the noise.

| Tool | What it does | When |
|---|---|---|
| **EmptyDrops**[^emptydrops] (in DropletUtils) | Statistical test of each barcode against the ambient profile | The default for 10x; runs inside Cell Ranger v7+ |
| **CellBender**[^cellbender] | Variational autoencoder that decomposes counts into ambient + true cell components | When ambient contamination is heavy (lysed cells, low-viability dissociation) |
| **SoupX** | Ambient-RNA correction by estimating contamination fraction per cluster | Lighter touch than CellBender; R-native |
| **DecontX** | Bayesian decontamination per cell | Alternative to SoupX |

Heuristic: if your `pct_counts_in_top_50_genes` is > 50% across most cells, or if your "empty drops" show strong tissue-specific genes, run CellBender. Otherwise EmptyDrops (default in Cell Ranger) is fine.

## QC — the three knobs everyone tunes

```python
import scanpy as sc

adata = sc.read_10x_h5("filtered_feature_bc_matrix.h5")
adata.var_names_make_unique()

# Annotate mitochondrial and ribosomal genes
adata.var["mt"]   = adata.var_names.str.startswith("MT-")
adata.var["ribo"] = adata.var_names.str.startswith(("RPS", "RPL"))
adata.var["hb"]   = adata.var_names.str.contains("^HB[^P]")

sc.pp.calculate_qc_metrics(adata, qc_vars=["mt", "ribo", "hb"],
                           percent_top=[20], log1p=False, inplace=True)

# QC violin and scatter
sc.pl.violin(adata, ["n_genes_by_counts", "total_counts", "pct_counts_mt"],
             jitter=0.4, multi_panel=True)
sc.pl.scatter(adata, x="total_counts", y="pct_counts_mt")
sc.pl.scatter(adata, x="total_counts", y="n_genes_by_counts")
```

Typical filtering thresholds (sanity-check, don't blindly apply):

| Metric | Healthy single nuclei | Healthy whole-cell | Action threshold |
|---|---|---|---|
| `n_genes_by_counts` | > 500 | > 1,000 | Drop < threshold (likely empty / low quality) |
| `total_counts` | > 1,000 | > 2,500 | Drop < threshold |
| `pct_counts_mt` | < 5% (nuclei) | < 15–25% (cells, tissue-dependent) | Drop > threshold |
| `pct_counts_hb` | < 1% (typically) | < 1–5% | High = blood contamination |
| `pct_counts_ribo` | Tissue-dependent | Tissue-dependent | Investigate outliers |

The mitochondrial threshold is the most consequential single number. It is **tissue-specific**: cardiomyocytes legitimately have 20–30% mito; lymphocytes have ~5%. A universal 10% cutoff will discard healthy heart cells. Make the choice per tissue with documentation.

## Doublet detection

Droplet-based protocols capture two cells in one droplet at a rate proportional to the loaded concentration — ~0.8% per 1,000 loaded cells for 10x. In a 10k-cell run you expect ~800 doublets. Doublets cluster as "intermediate cell types" and routinely produce spurious biology.

| Tool | Strategy |
|---|---|
| **Scrublet**[^scrublet] | Simulate doublets, compute per-cell doublet score, threshold |
| **DoubletFinder**[^doubletfinder] | Similar simulation in R / Seurat |
| **scDblFinder** | Bioconductor implementation; integrates with `SingleCellExperiment` |
| **vaeda / solo** | Variational-autoencoder–based; sometimes more accurate on complex tissue |

```python
import scrublet as scr
scrub = scr.Scrublet(adata.X)
adata.obs["doublet_score"], adata.obs["predicted_doublet"] = scrub.scrub_doublets()
adata = adata[~adata.obs["predicted_doublet"]].copy()
```

Run doublet detection **per sample**, not on a merged dataset. Doublets are sample-specific (different droplet runs).

## Normalisation — three contenders

| Method | Idea | Best for |
|---|---|---|
| **Log-normalise (CPM-like)** | Scale to 10,000 counts per cell, take `log1p` | The default; well-behaved; what most downstream tools assume |
| **scTransform**[^sctransform] | Pearson residuals from a regularised NB regression on `total_counts` | More principled variance stabilisation; the Seurat default |
| **Pearson residuals (analytic)**[^pearson] | Closed-form approximation to scTransform; very fast | Modern recommendation when you don't need the latent-space tools |
| **scran pooling**[^scran] | Pool cells, deconvolve size factors | Older; well-validated; popular in Bioconductor |

For 90% of cases, **log-normalise → HVG → PCA → integrate** is fine. Pearson residuals or scTransform measurably improve HVG selection for sparse tissue (low UMI counts), at the cost of an extra step.

```python
sc.pp.normalize_total(adata, target_sum=1e4)
sc.pp.log1p(adata)
sc.pp.highly_variable_genes(adata, n_top_genes=3000, flavor="seurat_v3",
                            batch_key="sample")
sc.pp.scale(adata, max_value=10)
sc.tl.pca(adata, n_comps=50)
```

`flavor="seurat_v3"` operates on counts (set it *before* `normalize_total`); other flavours work on log-normalised data. The `batch_key` argument computes HVGs per batch and intersects, which prevents batch-specific genes from dominating.

## Batch integration — pick one based on what you need

| Method | Type | Strength |
|---|---|---|
| **Harmony**[^harmony] | Iterative correction in PCA space | Fast, well-behaved, the default first try |
| **BBKNN**[^bbknn] | k-NN graph corrected for batch | Very fast at scale; integrates with scanpy's UMAP / Leiden |
| **scVI**[^scvi] | Conditional VAE; latent z is batch-corrected | Best for many batches, complex covariates, generative scoring |
| **scANVI**[^scanvi] | scVI + cell-type prior | When you have partial labels (semi-supervised) |
| **scGen**[^scgen] | Predicts perturbation responses across cell types | Counterfactual / perturbation modelling |
| **Seurat v3 / v5 CCA + MNN** | Canonical-correlation alignment | Mature; the R-side default |
| **scIB benchmark** | Not a method, the benchmark[^scib]. Use it to choose. | Honest comparison across methods |

In 2026 the practical answer is: **Harmony for fast iteration**, **scVI for atlas-scale or when generative modelling matters**, **scANVI when you have a labelled reference**. The Heumos et al. best-practices review[^heumos] is the current consensus reading.

```python
import scvi

scvi.model.SCVI.setup_anndata(adata, layer="counts", batch_key="sample",
                              categorical_covariate_keys=["donor", "kit"],
                              continuous_covariate_keys=["pct_counts_mt"])
model = scvi.model.SCVI(adata, n_latent=30, n_layers=2, gene_likelihood="nb")
model.train(max_epochs=400, early_stopping=True)
adata.obsm["X_scVI"] = model.get_latent_representation()

sc.pp.neighbors(adata, use_rep="X_scVI")
sc.tl.umap(adata)
sc.tl.leiden(adata, resolution=0.8)
```

## Clustering — Leiden, with a defensible resolution

`leiden` (the Traag et al. improvement on Louvain[^leiden]) is the de facto default. The non-obvious choice is **resolution**: higher resolution = more clusters. There is no universally correct value; cluster at multiple resolutions, look at marker stability with `sc.tl.dendrogram` and `clustree`, and pick the level where biologically meaningful clusters appear without trivial sub-splits.

A senior heuristic: **the right resolution is when sub-clustering one cluster produces transcriptionally similar sub-types** (e.g. two T-cell sub-states), not chimeric mixtures.

## Annotation — three approaches

| Approach | Tools | When |
|---|---|---|
| **Manual marker-gene scoring** | `sc.tl.score_genes`, dotplots, expert eyeballing | Tissue you understand well; small number of clusters |
| **Automated label transfer** | scANVI, Symphony[^symphony], scArches[^scarches] | When a labelled reference exists for your tissue |
| **Pre-trained classifiers** | CellTypist[^celltypist], Azimuth (Seurat) | Cross-study cell-type calls without fine-tuning |
| **Reference mapping at scale** | CZ CELLxGENE Census, scTab[^sctab] | Hundreds of references at once |

```python
import celltypist
predictions = celltypist.annotate(adata, model="Immune_All_Low.pkl",
                                  majority_voting=True)
adata = predictions.to_adata()
sc.pl.umap(adata, color=["majority_voting", "leiden"])
```

For a 2026 atlas-scale workflow: map your data to the **CZ CELLxGENE Census** for cross-reference, run CellTypist for tissue-specific labels, manually curate the leftovers. Then sanity-check with `sc.tl.score_genes` on canonical markers.

## End-to-end scanpy recipe

```python
import scanpy as sc
import scvi
import scrublet as scr

# 1. Load + per-sample QC + doublets
samples = ["sampleA", "sampleB", "sampleC"]
adatas = []
for s in samples:
    a = sc.read_10x_h5(f"{s}/filtered_feature_bc_matrix.h5")
    a.var_names_make_unique()
    a.obs["sample"] = s
    a.var["mt"] = a.var_names.str.startswith("MT-")
    sc.pp.calculate_qc_metrics(a, qc_vars=["mt"], inplace=True)
    a = a[(a.obs.n_genes_by_counts > 500) &
          (a.obs.pct_counts_mt < 15)].copy()
    scrub = scr.Scrublet(a.X)
    _, a.obs["pred_doublet"] = scrub.scrub_doublets()
    a = a[~a.obs["pred_doublet"]].copy()
    adatas.append(a)

adata = sc.concat(adatas, label="sample", index_unique="-")
adata.layers["counts"] = adata.X.copy()

# 2. Normalise, HVG, PCA
sc.pp.normalize_total(adata, target_sum=1e4); sc.pp.log1p(adata)
sc.pp.highly_variable_genes(adata, n_top_genes=3000, flavor="seurat_v3",
                            layer="counts", batch_key="sample")
sc.pp.scale(adata, max_value=10)
sc.tl.pca(adata, n_comps=50)

# 3. Integrate with scVI on raw counts
scvi.model.SCVI.setup_anndata(adata, layer="counts", batch_key="sample")
model = scvi.model.SCVI(adata, n_latent=30, gene_likelihood="nb")
model.train(early_stopping=True)
adata.obsm["X_scVI"] = model.get_latent_representation()

# 4. Neighbours, UMAP, Leiden
sc.pp.neighbors(adata, use_rep="X_scVI", n_neighbors=15)
sc.tl.umap(adata); sc.tl.leiden(adata, resolution=0.8)

# 5. Annotate with CellTypist
import celltypist
pred = celltypist.annotate(adata, model="Immune_All_Low.pkl",
                           majority_voting=True)
adata.obs["cell_type"] = pred.predicted_labels.majority_voting

# 6. Marker genes per cluster
sc.tl.rank_genes_groups(adata, groupby="leiden", method="wilcoxon",
                        n_genes=25)
sc.pl.rank_genes_groups_dotplot(adata, n_genes=5)

adata.write_h5ad("processed.h5ad")
```

## Pitfalls

- **Filtering before integrating, integrating before filtering, integrating without filtering.** Order matters; the cleanest pipeline is per-sample QC → per-sample doublet → merge → integrate.
- **Using log-normalised data for HVG selection with `seurat_v3`.** That flavour expects counts; check `layer="counts"`.
- **Clustering at one resolution and stopping.** Always run a sweep (`resolution=[0.3, 0.5, 0.8, 1.2, 1.6]`) and inspect a clustree or stability plot.
- **Marker-gene "discovery" by `rank_genes_groups`.** The Wilcoxon test is *not* calibrated for nested resampling; gene rankings are fine for visualisation, p-values are not publishable as DE.
- **Pseudobulk vs single-cell DE.** Single-cell DE between conditions should be done on **pseudobulk** (sum counts per donor per cell type, then DESeq2) — see Squair 2021[^squair]. Per-cell tests inflate false positives by ignoring donor-level variation.
- **Treating UMAP distances as biology.** UMAP preserves topology, not metric distance. "Closer on UMAP" ≠ "more similar".
- **Re-using a UMAP across studies as ground truth.** UMAP is non-deterministic and parameter-sensitive. Anchor cell-type calls on markers, not coordinates.
- **Reading "cluster" as "cell type".** A cluster is a partition of the embedding; a cell type is a biological claim. The distinction matters in writing.

## References

1. **Wolf FA, Angerer P, Theis FJ.** SCANPY: large-scale single-cell gene expression data analysis. *Genome Biol.* 2018;19:15. [doi:10.1186/s13059-017-1382-0](https://doi.org/10.1186/s13059-017-1382-0)
2. **Stuart T, Butler A, Hoffman P, et al.** Comprehensive integration of single-cell data. *Cell.* 2019;177(7):1888-1902.e21. [doi:10.1016/j.cell.2019.05.031](https://doi.org/10.1016/j.cell.2019.05.031)
3. **Hao Y, Stuart T, Kowalski MH, et al.** Dictionary learning for integrative, multimodal and scalable single-cell analysis. *Nat Biotechnol.* 2024;42:293-304. [doi:10.1038/s41587-023-01767-y](https://doi.org/10.1038/s41587-023-01767-y)
4. **Lopez R, Regier J, Cole MB, Jordan MI, Yosef N.** Deep generative modeling for single-cell transcriptomics. *Nat Methods.* 2018;15:1053-1058. [doi:10.1038/s41592-018-0229-2](https://doi.org/10.1038/s41592-018-0229-2) [^scvi]
5. **Gayoso A, Lopez R, Xing G, et al.** A Python library for probabilistic analysis of single-cell omics data. *Nat Biotechnol.* 2024;42:163-166. [doi:10.1038/s41587-021-01206-w](https://doi.org/10.1038/s41587-021-01206-w)
6. **Korsunsky I, Millard N, Fan J, et al.** Fast, sensitive and accurate integration of single-cell data with Harmony. *Nat Methods.* 2019;16:1289-1296. [doi:10.1038/s41592-019-0619-0](https://doi.org/10.1038/s41592-019-0619-0) [^harmony]
7. **Polański K, Young MD, Miao Z, et al.** BBKNN: fast batch alignment of single cell transcriptomes. *Bioinformatics.* 2020;36(3):964-965. [doi:10.1093/bioinformatics/btz625](https://doi.org/10.1093/bioinformatics/btz625) [^bbknn]
8. **Heumos L, Schaar AC, Lance C, et al.** Best practices for single-cell analysis across modalities. *Nat Rev Genet.* 2023;24:550-572. [doi:10.1038/s41576-023-00586-w](https://doi.org/10.1038/s41576-023-00586-w) [^heumos]
9. **Hafemeister C, Satija R.** Normalization and variance stabilization of single-cell RNA-seq data using regularized negative binomial regression. *Genome Biol.* 2019;20:296. [doi:10.1186/s13059-019-1874-1](https://doi.org/10.1186/s13059-019-1874-1) [^sctransform]
10. **Lun ATL, Riesenfeld S, Andrews T, et al.** EmptyDrops: distinguishing cells from empty droplets in droplet-based single-cell RNA sequencing data. *Genome Biol.* 2019;20:63. [doi:10.1186/s13059-019-1662-y](https://doi.org/10.1186/s13059-019-1662-y) [^emptydrops]
11. **Fleming SJ, Chaffin MD, Arduini A, et al.** Unsupervised removal of systematic background noise from droplet-based single-cell experiments using CellBender. *Nat Methods.* 2023;20:1323-1335. [doi:10.1038/s41592-023-01943-7](https://doi.org/10.1038/s41592-023-01943-7) [^cellbender]
12. **Wolock SL, Lopez R, Klein AM.** Scrublet: computational identification of cell doublets in single-cell transcriptomic data. *Cell Syst.* 2019;8(4):281-291.e9. [doi:10.1016/j.cels.2018.11.005](https://doi.org/10.1016/j.cels.2018.11.005) [^scrublet]
13. **McGinnis CS, Murrow LM, Gartner ZJ.** DoubletFinder: Doublet detection in single-cell RNA sequencing data using artificial nearest neighbors. *Cell Syst.* 2019;8(4):329-337.e4. [doi:10.1016/j.cels.2019.03.003](https://doi.org/10.1016/j.cels.2019.03.003) [^doubletfinder]
14. **Lopez R, Tagasovska N, Boyeau P, et al.** Decision-making with auto-encoding variational Bayes for single-cell data. *bioRxiv.* 2024. (scvi-tools 2.0) [^scgen]
15. **Hagai T, Chen X, Miragaia RJ, et al.** Gene expression variability across cells and species shapes innate immunity. *Nature.* 2018;563:197-202. [doi:10.1038/s41586-018-0657-2](https://doi.org/10.1038/s41586-018-0657-2)
16. **Hagemann-Jensen M, Ziegenhain C, Chen P, et al.** Single-cell RNA counting at allele and isoform resolution using Smart-seq3. *Nat Biotechnol.* 2020;38:708-714. [doi:10.1038/s41587-020-0497-0](https://doi.org/10.1038/s41587-020-0497-0) [^smartseq3]
17. **Kaminow B, Yunusov D, Dobin A.** STARsolo: accurate, fast and versatile mapping/quantification of single-cell and single-nucleus RNA-seq data. *bioRxiv.* 2021. [doi:10.1101/2021.05.05.442755](https://doi.org/10.1101/2021.05.05.442755) [^starsolo]
18. **He D, Zakeri M, Sarkar H, et al.** Alevin-fry unlocks rapid, accurate and memory-frugal quantification of single-cell RNA-seq data. *Nat Methods.* 2022;19:316-322. [doi:10.1038/s41592-022-01408-3](https://doi.org/10.1038/s41592-022-01408-3) [^alevin]
19. **Melsted P, Booeshaghi AS, Liu L, et al.** Modular, efficient and constant-memory single-cell RNA-seq preprocessing. *Nat Biotechnol.* 2021;39:813-818. [doi:10.1038/s41587-021-00870-2](https://doi.org/10.1038/s41587-021-00870-2) [^kbpython]
20. **Traag VA, Waltman L, van Eck NJ.** From Louvain to Leiden: guaranteeing well-connected communities. *Sci Rep.* 2019;9:5233. [doi:10.1038/s41598-019-41695-z](https://doi.org/10.1038/s41598-019-41695-z) [^leiden]
21. **Domínguez Conde C, Xu C, Jarvis LB, et al.** Cross-tissue immune cell analysis reveals tissue-specific features in humans. *Science.* 2022;376:eabl5197. [doi:10.1126/science.abl5197](https://doi.org/10.1126/science.abl5197) [^celltypist]
22. **Kang JB, Nathan A, Weinand K, et al.** Efficient and precise single-cell reference atlas mapping with Symphony. *Nat Commun.* 2021;12:5890. [doi:10.1038/s41467-021-25957-x](https://doi.org/10.1038/s41467-021-25957-x) [^symphony]
23. **Lotfollahi M, Naghipourfar M, Luecken MD, et al.** Mapping single-cell data to reference atlases by transfer learning. *Nat Biotechnol.* 2022;40:121-130. [doi:10.1038/s41587-021-01001-7](https://doi.org/10.1038/s41587-021-01001-7) [^scarches]
24. **Luecken MD, Büttner M, Chaichoompu K, et al.** Benchmarking atlas-level data integration in single-cell genomics. *Nat Methods.* 2022;19:41-50. [doi:10.1038/s41592-021-01336-8](https://doi.org/10.1038/s41592-021-01336-8) [^scib]
25. **Xu C, Lopez R, Mehlman E, et al.** Probabilistic harmonization and annotation of single-cell transcriptomics data with deep generative models. *Mol Syst Biol.* 2021;17:e9620. [doi:10.15252/msb.20209620](https://doi.org/10.15252/msb.20209620) [^scanvi]
26. **Fischer F, Fischer DS, Mukhin R, et al.** scTab: Scaling cross-tissue single-cell annotation models. *Nat Commun.* 2024;15:6611. [doi:10.1038/s41467-024-51059-5](https://doi.org/10.1038/s41467-024-51059-5) [^sctab]
27. **Virshup I, Rybakov S, Theis FJ, Angerer P, Wolf FA.** anndata: Annotated data. *bioRxiv.* 2021. [doi:10.1101/2021.12.16.473007](https://doi.org/10.1101/2021.12.16.473007) [^anndata]
28. **Lun ATL, Bach K, Marioni JC.** Pooling across cells to normalize single-cell RNA sequencing data with many zero counts. *Genome Biol.* 2016;17:75. [doi:10.1186/s13059-016-0947-7](https://doi.org/10.1186/s13059-016-0947-7) [^scran]
29. **Lause J, Berens P, Kobak D.** Analytic Pearson residuals for normalization of single-cell RNA-seq UMI data. *Genome Biol.* 2021;22:258. [doi:10.1186/s13059-021-02451-7](https://doi.org/10.1186/s13059-021-02451-7) [^pearson]
30. **Squair JW, Gautier M, Kathe C, et al.** Confronting false discoveries in single-cell differential expression. *Nat Commun.* 2021;12:5692. [doi:10.1038/s41467-021-25960-2](https://doi.org/10.1038/s41467-021-25960-2) [^squair]

## Where to next

[Spatial transcriptomics](spatial.md) — when "which cell" matters as much as "what cell".
