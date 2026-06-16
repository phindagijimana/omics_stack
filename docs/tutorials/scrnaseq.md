# Single-cell clustering & annotation

> 10x Chromium FASTQs → AnnData → scVI integration across samples → Leiden clusters → CellTypist annotation → cluster-DE. The reference scRNA-seq tutorial.

This tutorial uses the 10x PBMC 3k dataset — small enough to finish on a laptop in ~45 minutes (~3 hours with full scVI training on CPU; ~5 minutes on a GPU).

## What we'll do

```mermaid
flowchart LR
    F[10x FASTQs] -->|Cell Ranger or alevin-fry| C[Filtered cells × genes]
    C -->|scanpy QC + scrublet| Q[Cleaned AnnData]
    Q -->|scVI integration| L[Latent embedding]
    L -->|Leiden + UMAP| K[Clusters]
    K -->|CellTypist| A[Annotated cells]
    A -->|rank_genes_groups + DE| M[Markers + DE table]
    style F fill:#fff,stroke:#888
    style M fill:#e0fff0,stroke:#444
```

## Dataset — 10x PBMC

```bash
mkdir -p ~/pbmc_demo && cd ~/pbmc_demo

# Pre-processed Cell Ranger filtered matrix (~6 MB)
wget https://cf.10xgenomics.com/samples/cell-exp/1.1.0/pbmc3k/pbmc3k_filtered_gene_bc_matrices.tar.gz
tar xzvf pbmc3k_filtered_gene_bc_matrices.tar.gz

# Optional: a second sample for "integration across samples" demonstration
wget https://cf.10xgenomics.com/samples/cell-exp/1.1.0/pbmc6k/pbmc6k_filtered_gene_bc_matrices.tar.gz
tar xzvf pbmc6k_filtered_gene_bc_matrices.tar.gz
```

## Load and QC

```python
import scanpy as sc
import scrublet as scr
import numpy as np
import anndata as ad

sc.settings.verbosity = 2
sc.settings.set_figure_params(dpi=100, figsize=(5, 4))

# 1. Load both samples
ad1 = sc.read_10x_mtx("filtered_gene_bc_matrices/hg19", var_names="gene_symbols")
ad2 = sc.read_10x_mtx("filtered_gene_bc_matrices_pbmc6k/hg19", var_names="gene_symbols")
ad1.obs["sample"] = "pbmc3k"
ad2.obs["sample"] = "pbmc6k"
adata = ad.concat([ad1, ad2], merge="same", index_unique="-")
adata.var_names_make_unique()
print(adata)

# 2. QC metrics
adata.var["mt"] = adata.var_names.str.startswith("MT-")
sc.pp.calculate_qc_metrics(adata, qc_vars=["mt"], inplace=True, log1p=False)

sc.pl.violin(adata, ["n_genes_by_counts", "total_counts", "pct_counts_mt"],
             groupby="sample", jitter=0.4, multi_panel=True, save="_qc.png")

# 3. Filter
adata = adata[adata.obs.n_genes_by_counts > 500, :]
adata = adata[adata.obs.n_genes_by_counts < 6000, :]
adata = adata[adata.obs.pct_counts_mt < 15, :]
print(adata.shape)

# 4. Doublet detection
def add_doublet_scores(a):
    scrub = scr.Scrublet(a.X)
    a.obs["doublet_score"], a.obs["predicted_doublet"] = scrub.scrub_doublets(verbose=False)
    return a

for s in adata.obs["sample"].unique():
    a = adata[adata.obs["sample"] == s].copy()
    a = add_doublet_scores(a)
    adata.obs.loc[a.obs.index, "doublet_score"] = a.obs["doublet_score"].values
    adata.obs.loc[a.obs.index, "predicted_doublet"] = a.obs["predicted_doublet"].values

adata = adata[~adata.obs["predicted_doublet"]]
print(f"Kept {adata.n_obs} cells after doublet removal")

# 5. Save raw counts for scVI before normalising
adata.layers["counts"] = adata.X.copy()
```

## Integrate with scVI

scVI[^scvi] learns a batch-corrected latent embedding directly from raw counts.

```python
import scvi

# HVG selection on raw counts
sc.pp.highly_variable_genes(adata, n_top_genes=3000, flavor="seurat_v3",
                            layer="counts", batch_key="sample", subset=True)

scvi.model.SCVI.setup_anndata(adata, layer="counts", batch_key="sample")
model = scvi.model.SCVI(adata, n_layers=2, n_latent=30, gene_likelihood="zinb")
model.train(max_epochs=200, accelerator="auto")

adata.obsm["X_scVI"] = model.get_latent_representation()

# Downstream uses the scVI latent as the neighbour graph
sc.pp.neighbors(adata, use_rep="X_scVI", n_neighbors=15)
sc.tl.umap(adata)
sc.tl.leiden(adata, resolution=0.5)

sc.pl.umap(adata, color=["sample", "leiden"], save="_scvi.png")
```

The UMAP should show overlapping `pbmc3k` and `pbmc6k` cells per cluster — that's the integration working. If clusters split by sample, increase `n_layers` or `max_epochs`.

## Annotate with CellTypist

[CellTypist](https://www.celltypist.org/)[^celltypist] is a logistic-regression annotator trained on curated reference atlases. The PBMC-specific model annotates 32 immune cell types.

```python
import celltypist
from celltypist import models

# Use the immune atlas
model = models.Model.load("Immune_All_Low.pkl")

predictions = celltypist.annotate(
    adata, model=model,
    majority_voting=True,  # smooth labels within local neighbourhood
)
adata = predictions.to_adata()

sc.pl.umap(adata, color=["predicted_labels", "majority_voting"], save="_celltypist.png")
```

## Marker genes per cluster

```python
sc.tl.rank_genes_groups(adata, "leiden", method="wilcoxon")
sc.pl.rank_genes_groups_dotplot(adata, n_genes=5, save="_markers.png")

# Top markers per cluster as a DataFrame
import pandas as pd
result = adata.uns["rank_genes_groups"]
markers = pd.DataFrame(
    {f"{g}_top": [n[g] for n in result["names"][:10]]
     for g in result["names"].dtype.names}
)
markers.to_csv("cluster_markers.csv", index=False)
```

## Differential expression between conditions

If you have a condition column (e.g. healthy vs disease), the modern recommendation is a pseudobulk-based test that aggregates counts per sample × cell-type and then runs DESeq2:

```python
import decoupler as dc

# Aggregate to pseudobulk per sample × cell-type
pdata = dc.get_pseudobulk(
    adata, sample_col="sample", groups_col="majority_voting",
    layer="counts", mode="sum", min_cells=10, min_counts=1000,
)

# Then export to R and run DESeq2 (Squair et al. 2021 — gold standard for sc-DE)
pdata.write_h5ad("pseudobulk.h5ad")
```

For per-cell tests, `decoupler`'s `rank_sources` or `scanpy.tl.rank_genes_groups` with covariates work, but pseudobulk + DESeq2 is the modern recommended default[^squair].

## Pitfalls

- **Skipping doublet detection.** A 2-cell droplet shows mixed transcriptomes and creates spurious "intermediate" clusters. Always run Scrublet (or DoubletFinder in R).
- **Normalising before HVG selection.** Modern scanpy expects raw counts in `layers["counts"]` for `seurat_v3` HVG and for scVI. Don't `pp.normalize_total` before HVG.
- **Per-cell DE with naive Wilcoxon.** Inflates p-values because cells are not independent. Use pseudobulk.
- **CellTypist on unseen tissues.** Models are tissue-specific. Don't use the PBMC model on liver.
- **High resolution Leiden.** `resolution=2.0` will over-cluster a 10k-cell dataset. Start at 0.5; raise only with biological justification.

## Reproducibility

Pin: `scanpy 1.10.5`, `anndata 0.10.9`, `scvi-tools 1.2.0`, `scrublet 0.2.3`, `celltypist 1.6.3`. Set seeds:

```python
import numpy as np, torch, random
SEED = 0
np.random.seed(SEED); torch.manual_seed(SEED); random.seed(SEED)
scvi.settings.seed = SEED
```

scVI training is fundamentally stochastic; the seed lets you reproduce the same embedding but not the same hyperparameter scan.

## What you just did

- Loaded 10x output into AnnData; filtered cells; flagged doublets.
- Integrated samples with scVI.
- Clustered with Leiden; annotated with CellTypist.
- Identified marker genes per cluster.
- Set up pseudobulk DE for condition comparison.

You could re-use this exact pipeline on any 10x scRNA-seq dataset. Swap `Immune_All_Low.pkl` for a tissue-appropriate CellTypist model; swap the metadata; everything else is the same.

## References

[^scvi]: Lopez R, Regier J, Cole MB, Jordan MI, Yosef N. Deep generative modeling for single-cell transcriptomics. *Nat Methods*. 2018;15:1053-1058. [doi:10.1038/s41592-018-0229-2](https://doi.org/10.1038/s41592-018-0229-2)
[^celltypist]: Domínguez Conde C, Xu C, Jarvis LB, et al. Cross-tissue immune cell analysis reveals tissue-specific features in humans. *Science*. 2022;376:eabl5197. [doi:10.1126/science.abl5197](https://doi.org/10.1126/science.abl5197)
[^squair]: Squair JW, Gautier M, Kathe C, et al. Confronting false discoveries in single-cell differential expression. *Nat Commun.* 2021;12:5692. [doi:10.1038/s41467-021-25960-2](https://doi.org/10.1038/s41467-021-25960-2)

1. **Wolf FA, Angerer P, Theis FJ.** SCANPY: large-scale single-cell gene expression data analysis. *Genome Biol.* 2018;19:15. [doi:10.1186/s13059-017-1382-0](https://doi.org/10.1186/s13059-017-1382-0)
2. **Stuart T, Butler A, Hoffman P, et al.** Comprehensive integration of single-cell data. *Cell*. 2019;177:1888-1902. [doi:10.1016/j.cell.2019.05.031](https://doi.org/10.1016/j.cell.2019.05.031)
3. **Heumos L, Schaar AC, Lance C, et al.** Best practices for single-cell analysis across modalities. *Nat Rev Genet.* 2023;24:550-572. [doi:10.1038/s41576-023-00586-w](https://doi.org/10.1038/s41576-023-00586-w)

## Where to next

[Multi-omics integration](multi-omics-integration.md) — the next step when you have RNA + protein + DNA + methylation from the same cohort.
