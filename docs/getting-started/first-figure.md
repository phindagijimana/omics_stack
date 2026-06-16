# Your first figure

> Render a publication-style figure from the variants you just called. Three small recipes that cover the figures you'll redraw a hundred times.

This page walks through three of the most common omics figures: a **genome-browser track**, a **Manhattan plot**, and a **UMAP / PCA** scatter. The same toolkit (matplotlib + pandas + a few specialised libraries) draws them all.

## Recipe 1 — A coverage + variant browser track

Goal: a short genomic region with read-depth on top and called variants as ticks at the bottom.

```python
import pysam
import matplotlib.pyplot as plt
import numpy as np

REGION = ("chr22", 16_050_000, 16_060_000)
BAM = "sub-tiny.bam"
VCF = "sub-tiny.vcf.gz"

# Coverage
with pysam.AlignmentFile(BAM, "rb") as bam:
    cov = bam.count_coverage(*REGION)  # tuple of 4 arrays (A, C, G, T)
depth = np.sum(cov, axis=0)

# Variants
positions = []
with pysam.VariantFile(VCF) as vcf:
    for rec in vcf.fetch(*REGION):
        if rec.filter.keys() == ["PASS"] or not rec.filter.keys():
            positions.append(rec.pos)

# Plot
fig, (ax1, ax2) = plt.subplots(
    2, 1, figsize=(10, 4), sharex=True,
    gridspec_kw=dict(height_ratios=[3, 1]),
)

xs = np.arange(REGION[1], REGION[2])
ax1.fill_between(xs, 0, depth, color="#4a7", alpha=0.5)
ax1.set_ylabel("Read depth")
ax1.set_title(f"{REGION[0]}:{REGION[1]:,}-{REGION[2]:,}")

ax2.vlines(positions, 0, 1, color="firebrick", lw=1)
ax2.set_yticks([])
ax2.set_xlabel("Genomic position")
ax2.set_ylabel("Variants")

plt.tight_layout()
plt.savefig("browser_track.png", dpi=150)
```

For interactive exploration: [IGV](https://igv.org), [JBrowse 2](https://jbrowse.org), or [pygenometracks](https://github.com/deeptools/pyGenomeTracks) (publication-style).

## Recipe 2 — A Manhattan plot

For a GWAS or per-variant statistic across the genome.

```python
import pandas as pd
import matplotlib.pyplot as plt
import numpy as np

# Imagine a per-variant p-value table from PLINK or REGENIE
df = pd.read_csv("gwas_results.tsv", sep="\t")
# columns: CHR, BP, P
df["-log10P"] = -np.log10(df["P"])
df = df.sort_values(["CHR", "BP"])

# Compute cumulative x-axis so chromosomes are placed side by side
chr_starts = df.groupby("CHR")["BP"].max().cumsum().shift(fill_value=0)
df["X"] = df.apply(lambda r: r["BP"] + chr_starts[r["CHR"]], axis=1)

fig, ax = plt.subplots(figsize=(12, 4))
colors = ["#1f77b4", "#ff7f0e"]
for i, (chrom, sub) in enumerate(df.groupby("CHR")):
    ax.scatter(sub["X"], sub["-log10P"], s=2, color=colors[i % 2])
ax.axhline(-np.log10(5e-8), color="red", ls="--", lw=1)  # genome-wide significance
ax.set_xlabel("Chromosome")
ax.set_ylabel(r"$-\log_{10}(P)$")
ax.set_xticks([
    chr_starts[c] + df[df.CHR == c]["BP"].max() / 2
    for c in df.CHR.unique()
])
ax.set_xticklabels(df.CHR.unique())
plt.tight_layout()
plt.savefig("manhattan.png", dpi=200)
```

The red dashed line at `5e-8` is the conventional Bonferroni-corrected genome-wide significance threshold (~1M independent tests).

## Recipe 3 — A scRNA-seq UMAP

For single-cell or any high-dimensional embedding.

```python
import scanpy as sc

adata = sc.read_h5ad("pbmc3k.h5ad")  # any AnnData object

sc.pp.normalize_total(adata, target_sum=1e4)
sc.pp.log1p(adata)
sc.pp.highly_variable_genes(adata, n_top_genes=2000, flavor="seurat_v3")
sc.pp.pca(adata, n_comps=50, use_highly_variable=True)
sc.pp.neighbors(adata, n_neighbors=15)
sc.tl.umap(adata)
sc.tl.leiden(adata, resolution=0.5)

sc.pl.umap(adata, color=["leiden", "MS4A1", "CD3D"], save="_pbmc.png")
```

That writes `figures/umap_pbmc.png`. Scanpy is the modern Python default for single-cell; Seurat is the R equivalent ([Single-cell → scRNA-seq](../single-cell/scrnaseq.md) covers both).

## What every good figure has

Whatever the modality, the same three rules apply:

1. **Tell the reader the units.** Read depth, p-values, log-fold-change, log-counts — label them.
2. **Show the threshold of biological interest** (the dashed red line at 5e-8; the FDR-corrected log-FC cutoff). A figure without a reference line is harder to interpret.
3. **Keep one comparison per figure.** A plot trying to communicate three different things communicates none.

For the long-form figure-design discussion (colour-blind palettes, accessibility, raster vs vector, font sizes for publication), see [Computing → Reproducibility](../computing/reproducibility.md#figure-design-checklist).

## Where to next

You've installed the toolchain, inspected a FASTQ, called variants, and rendered a figure. From here:

- **[Reading paths](../paths/index.md)** — pick the path that matches your background.
- **[Tutorials → End-to-end variant calling](../tutorials/variant-calling-walkthrough.md)** — the same pipeline on a real-sized dataset with annotation.
- **[Fundamentals → Central dogma](../fundamentals/biology.md)** — the molecular-biology layer behind every file format you just used.
