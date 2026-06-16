# Python + R scientific stack

> The packages every omics project ends up importing — on both sides of the language divide — and the package managers that will not fight you.

Genomics lives in two scientific cultures: a **Python-first** one (single-cell, deep learning, infrastructure, foundation models) and an **R-first** one (Bioconductor, DESeq2 / edgeR / limma, GenomicRanges, Seurat). A senior engineer reads both fluently and reaches for the one that fits the task, not the one they learned first.

## The unavoidable Python core

- **`numpy`** — every n-dimensional array.
- **`scipy`** — interpolation, optimisation, sparse linear algebra, statistics.
- **`pandas`** — the default DataFrame; still the lingua franca.
- **[`polars`](https://pola.rs/)** — the modern columnar DataFrame. Arrow-native, multi-threaded, lazy. For any table > 1 GB, drop pandas.
- **[`pyarrow`](https://arrow.apache.org/docs/python/)** — Parquet, Feather, IPC. The interchange substrate with R.
- **[`duckdb`](https://duckdb.org/)** — SQL on Parquet / Arrow / pandas without a server. Reaches for itself when an analysis turns into "I need a group by".
- **`scikit-learn`** — classical ML; still the right answer for most tabular omics ML.
- **`matplotlib`** + **`seaborn`** — plots.

## Omics-specific Python

- **[`pysam`](https://pysam.readthedocs.io)** — BAM, CRAM, SAM, BCF, VCF, FASTA / FASTQ; the htslib bindings.
- **[`cyvcf2`](https://github.com/brentp/cyvcf2)** — fast VCF / BCF iteration. The right choice for any "iterate over 100 M variants" loop.
- **[`pyranges`](https://github.com/pyranges/pyranges)** — pandas-shaped interval operations. The PyGenomicRanges.
- **[`biopython`](https://biopython.org/)** — sequence I/O, BLAST, Entrez, plus a long tail of utilities.
- **[`gffutils`](https://daler.github.io/gffutils/)** — query GFF3 / GTF as a SQLite-backed database.
- **[`scanpy`](https://scanpy.readthedocs.io/)** — single-cell preprocessing, clustering, plotting; the AnnData-native workhorse.
- **[`anndata`](https://anndata.readthedocs.io/)** + **[`mudata`](https://mudata.readthedocs.io/)** — the data containers under scanpy / scvi-tools.
- **[`scvi-tools`](https://scvi-tools.org/)** — probabilistic models for single-cell (scVI, scANVI, totalVI, MultiVI, peakVI). GPU-accelerated.
- **[`squidpy`](https://squidpy.readthedocs.io/)** — spatial transcriptomics analysis built on AnnData.
- **[`spatialdata`](https://spatialdata.scverse.org/)** — multi-modal spatial container; OME-Zarr-backed.
- **[`tiledb-bio`](https://github.com/TileDB-Inc/TileDB-SOMA)** / **SOMA** — the CZI / TileDB cohort-scale single-cell store; CELLxGENE Discover uses it.
- **[`gtfparse`](https://github.com/openvax/gtfparse)** — quick `.gtf` → pandas.
- **[`pyensembl`](https://github.com/openvax/pyensembl)** — Ensembl annotations from Python.
- **[`hail`](https://hail.is/)** — Spark-backed cohort genomics; UKB / gnomAD / AoU substrate.

## Deep learning specifics

- **`torch`** — the default training framework; PyTorch 2.x with `torch.compile`.
- **`lightning`** — disciplined training loops; multi-GPU without writing the boilerplate.
- **`jax`** + **`flax`** — AlphaFold-2/3, ESM-3, ProteinMPNN, Boltz-1. Pick JAX if you need TPUs or want functional purity.
- **`transformers`** + **`peft`** — DNA / protein / single-cell foundation models.
- **`accelerate`**, **`deepspeed`**, **`bitsandbytes`** — multi-GPU, ZeRO sharding, 4-/8-bit quantisation.
- **`triton`** — custom CUDA kernels in Python (the Mamba-style world).

## R — the Bioconductor universe

R is not a legacy concession in omics; for bulk RNA-seq differential expression, methylation, and any analysis that lives on top of `GenomicRanges`, it is the right tool.

- **[Bioconductor](https://bioconductor.org/)** — the curated R distribution for genomics. Treat it as a single dependency.
- **`SummarizedExperiment` / `SingleCellExperiment`** — the typed container that Bioconductor analysis functions consume.
- **`GenomicRanges` / `GenomicAlignments` / `Rsamtools`** — interval algebra and BAM access.
- **`DESeq2`** [^love2014], **`edgeR`** [^robinson2010], **`limma-voom`** [^law2014] — the three bulk-RNA-seq differential-expression workhorses. Use DESeq2 by default; edgeR for huge designs; limma-voom for microarray-feeling data.
- **`Seurat`** + **`Signac`** [^stuart2021] — single-cell + ATAC. The R counterpart of scanpy + scVI.
- **`SingleCellExperiment`** — Bioconductor's single-cell container.
- **`tximeta` / `tximport`** — Salmon / kallisto / RSEM → DESeq2 / edgeR.
- **`fgsea` / `clusterProfiler`** — enrichment.
- **`GSVA`** — single-sample gene set scoring.
- **`ComplexHeatmap`** — the heatmap library that publication figures are made from.
- **`gviz`, `karyoploteR`, `ggbio`** — genome browsers in R.
- **`MOFA2` / `MOFA+`** [^argelaguet2018] — multi-omics factor analysis.

## Bridging the two languages

The single most useful skill in a polyglot omics shop is moving an object cheaply between Python and R. Three patterns:

| Pattern | Tool | When |
| --- | --- | --- |
| Shared file | Parquet / Arrow Feather / TSV | Default. Both languages read it; no in-process bridge needed. |
| Live conversion | `anndata2ri` + `reticulate` | AnnData ↔ SingleCellExperiment in one process |
| Cross-call | `reticulate` / `rpy2` | Calling R from Python (or vice versa) inside one script |

### Parquet as the cheap common denominator

```python
# Python writes
import polars as pl
df = pl.read_csv("variants.tsv", separator="\t")
df.write_parquet("variants.parquet", compression="zstd")
```

```r
# R reads
library(arrow)
variants <- read_parquet("variants.parquet")
# ... DESeq2 / GenomicRanges from here ...
```

This is boring and almost always the right answer. Any time you reach for `rpy2`, ask first whether a Parquet file would do.

### AnnData ↔ SingleCellExperiment

```python
import scanpy as sc
adata = sc.read_h5ad("pbmc.h5ad")
adata.write_h5ad("pbmc.h5ad", compression="gzip")
```

```r
library(zellkonverter)              # AnnData reader in R, Bioconductor
sce <- readH5AD("pbmc.h5ad")
# now run scran / scater / Seurat::as.Seurat(sce)
```

`zellkonverter` is the modern, in-process, format-aware bridge. `anndata2ri` does the same job in the other direction.

### Reticulate / rpy2 — when you must

```r
library(reticulate)
sc <- import("scanpy")
ad <- sc$read_h5ad("pbmc.h5ad")
ad$obs$leiden
```

```python
import rpy2.robjects as ro
from rpy2.robjects.packages import importr
deseq2 = importr("DESeq2")
# ... pass an Arrow Table via R's `arrow` package ...
```

Useful in a notebook for an exploratory roundtrip; almost never the right answer in a pipeline. The serialisation cost and the version-pinning surface (Python vs R vs the bridge) are real.

## When to pick which

A working set of rules:

| Task | Default |
| --- | --- |
| Bulk RNA-seq DE | R (DESeq2 / edgeR / limma) |
| Single-cell QC + clustering | Python (scanpy) |
| Single-cell deep generative models | Python (scVI / scANVI) |
| Trajectory / RNA velocity | Python (scVelo) or R (slingshot, monocle3) — both work |
| Variant table munging | Python (polars + cyvcf2) or DuckDB |
| Variant-level statistical genetics | Python (Hail) for cohorts; PLINK / R for cohort-of-cohorts |
| Methylation | R (minfi, bsseq, methylKit) |
| ChIP / ATAC peak calling | Python (MACS2/3); R (DiffBind for DA peaks) |
| Multi-omics integration | Python (MOFA-FLEX, MultiVI, totalVI) or R (MOFA2) |
| Publication figures | ggplot2 in R, matplotlib + seaborn in Python; both produce clean PDF |
| Genome browser strips | R (gviz, karyoploteR) |
| Foundation model fine-tuning | Python only |

Use the tool the *literature* in your subfield uses. Re-implementing DESeq2 in Python is not heroism; it is rework.

## Package managers

| Tool | When |
| --- | --- |
| **`pip`** + `venv` | Pure-Python projects with no native bindings |
| **`uv`** | New, fast, pip-compatible. Default for greenfield Python in 2026. |
| **`mamba`** (libmamba) + **`bioconda`** | When you need binary CLIs (samtools, bcftools, BWA, BCFtools, GATK, VEP) |
| **`pixi`** | conda-flavoured but reproducible by default; growing in genomics |
| **`conda-lock`** | Lockfiles for conda envs |
| **`renv`** (R) | Reproducible R envs; commit `renv.lock` |
| **`BiocManager::install`** | Bioconductor; pin to a Bioc release (`BiocManager::install(version='3.20')`) |

The rule that survives:

- **`mamba` + `bioconda`** for the CLI bioinformatics layer (BWA, samtools, GATK, VEP, snakemake-wrappers).
- **`uv`** for the Python application layer on top.
- **`renv`** for any R analysis that you will ever want to rerun.
- **Always commit a lockfile** (`uv.lock`, `conda-lock.yml`, `renv.lock`, `pixi.lock`).
- **Containerise** the final environment for any pipeline that is shared ([Containers](containers.md)).

## A minimal `pyproject.toml` for a genomics project

```toml
[project]
name = "my_omics_project"
version = "0.1.0"
requires-python = ">=3.11"
dependencies = [
    "numpy>=1.26",
    "scipy>=1.13",
    "pandas>=2.2",
    "polars>=1.0",
    "pyarrow>=16",
    "duckdb>=1.0",
    "pysam>=0.22",
    "cyvcf2>=0.30",
    "pyranges>=0.0.130",
    "biopython>=1.83",
    "scanpy>=1.10",
    "anndata>=0.10",
    "matplotlib>=3.8",
    "seaborn>=0.13",
]

[project.optional-dependencies]
dl  = ["torch>=2.4", "lightning>=2.3", "scvi-tools>=1.1", "transformers>=4.44"]
hail = ["hail>=0.2.130"]
dev = ["pytest>=8.0", "ruff>=0.5", "mypy>=1.10"]
```

A minimal `environment.yml` for the CLI layer:

```yaml
name: omics-cli
channels: [conda-forge, bioconda]
dependencies:
  - mamba
  - python=3.11
  - samtools=1.20
  - bcftools=1.20
  - bwa-mem2=2.2.1
  - bowtie2=2.5.4
  - star=2.7.11b
  - salmon=1.10.3
  - hisat2=2.2.1
  - fastp=0.23.4
  - multiqc=1.23
  - vep=112
  - snakemake=8.16
  - nextflow=24.04.4
```

Pin major versions. Bump intentionally, on a schedule, with the test suite as the safety net.

## Notebook hygiene

Most omics work happens in notebooks. The discipline that keeps notebooks reproducible:

- **Restart-and-run-all before sharing.** A notebook that only runs in the order you executed cells is not reproducible.
- **No hand-tuned cell ordering.** If a cell at the bottom mutates a variable used at the top, fix it or split the notebook.
- **One notebook per figure.** Exploratory chaos belongs in `scratch/`. Publication-ready notebooks load from a checkpointed `.h5ad` or `.parquet` and produce a single figure / table.
- **Pin everything at the top.**
  ```python
  import scanpy as sc, sys, platform
  print(sys.version, scanpy=sc.__version__)
  ```
  Better: emit a `notebook_env.json` at the bottom with all key versions.
- **Use [Jupytext](https://jupytext.readthedocs.io/) or [Quarto](https://quarto.org/)** to keep notebooks as text in git. The `.ipynb` format does not diff cleanly.
- **Move code into modules early.** Anything you write twice belongs in `src/my_project/`. The notebook imports it.

## Where to next

[Containers](containers.md) — for everything that is not pure Python or pure R.

## References

1. Love, M. I., Huber, W. & Anders, S. (2014). *Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2*. Genome Biology 15, 550. <https://doi.org/10.1186/s13059-014-0550-8> [^love2014]
2. Robinson, M. D., McCarthy, D. J. & Smyth, G. K. (2010). *edgeR: a Bioconductor package for differential expression analysis of digital gene expression data*. Bioinformatics 26(1), 139–140. <https://doi.org/10.1093/bioinformatics/btp616> [^robinson2010]
3. Law, C. W., Chen, Y., Shi, W. & Smyth, G. K. (2014). *voom: precision weights unlock linear model analysis tools for RNA-seq read counts*. Genome Biology 15, R29. <https://doi.org/10.1186/gb-2014-15-2-r29> [^law2014]
4. Wolf, F. A., Angerer, P. & Theis, F. J. (2018). *SCANPY: large-scale single-cell gene expression data analysis*. Genome Biology 19, 15. <https://doi.org/10.1186/s13059-017-1382-0>
5. Gayoso, A. et al. (2022). *A Python library for probabilistic analysis of single-cell omics data*. Nature Biotechnology 40, 163–166. <https://doi.org/10.1038/s41587-021-01206-w>
6. Stuart, T. et al. (2021). *Single-cell chromatin state analysis with Signac*. Nature Methods 18, 1333–1341. <https://doi.org/10.1038/s41592-021-01282-5> [^stuart2021]
7. Argelaguet, R. et al. (2018). *Multi-Omics Factor Analysis—a framework for unsupervised integration of multi-omics data sets*. Molecular Systems Biology 14, e8124. <https://doi.org/10.15252/msb.20178124> [^argelaguet2018]
8. Huber, W. et al. (2015). *Orchestrating high-throughput genomic analysis with Bioconductor*. Nature Methods 12, 115–121. <https://doi.org/10.1038/nmeth.3252>
