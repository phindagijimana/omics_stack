# Storage formats

> Parquet for tables, Zarr for tensors, AnnData for single-cell, Hail VDS for cohort VCF, CRAM for reads. The format you pick is half of the cost and most of the future pain.

A storage format is a choice about three things at once: **how the bytes are laid out on disk**, **what queries are cheap**, and **what tooling can read it**. Almost every cost spike or "this analysis takes a week" complaint in genomics traces back to picking the wrong one. This chapter is a tour of the formats that actually matter in 2026, with opinions about when to use each.

## 3.1 The formats that matter

| Format | Shape | Compression | Random access | Use it for |
| --- | --- | --- | --- | --- |
| **Parquet** [^parquet] | Columnar table | Snappy / Zstd | Yes (row groups + page index) | Variant tables, expression matrices, manifests, QC summaries |
| **Arrow / Feather** [^arrow] | Columnar table (in-memory) | LZ4 / Zstd | Yes | Interchange between Python / R / Rust; zero-copy IPC |
| **Zarr** [^zarr] / **OME-Zarr** | Chunked n-d array | Blosc / Zstd | Yes (per-chunk) | Spatial transcriptomics, large dense matrices, microscopy |
| **HDF5** | Hierarchical n-d array | gzip / szip | Yes | Legacy single-cell, MEG/EEG; being replaced by Zarr |
| **AnnData (.h5ad)** [^anndata] | Annotated matrix | gzip / lzf | Mostly no (rewrite to read subset) | Scanpy / scVI single-cell pipelines |
| **MuData (.h5mu)** | Multi-modal AnnData | gzip / lzf | Mostly no | Multi-modal single-cell (RNA + ATAC + protein) |
| **Hail VDS / MatrixTable** [^hail] | Sparse cohort matrix | block-compressed | Yes | UK Biobank / gnomAD / AoU-scale joint VCF |
| **BCF + bgzip + Tabix** | Binary VCF, region-indexed | gzip blocks | Yes (by genomic region) | Per-sample to small-cohort VCF |
| **CRAM** [^cram] | Reference-compressed BAM | reference + Huffman | Yes (with .crai) | Long-term storage of aligned reads |
| **BAM / SAM** | Aligned reads | gzip / none | Yes (with .bai) | Working format; archive as CRAM |
| **FASTQ.gz / ORA** | Reads | gzip / proprietary | No | Raw reads; ORA from Illumina is ~5× smaller |
| **GFF3 / GTF** | Gene model annotation | bgzip + tabix | Yes | Reference annotations |

Two formats deserve emphasis because of how much pain they cause when chosen wrong: **Parquet** and **Hail VDS**.

## 3.2 Parquet — the columnar default

[Parquet](https://parquet.apache.org/) is the columnar table format used by every modern data platform — DuckDB, Spark, Trino, Polars, pandas, R `arrow`, BigQuery, Snowflake, Athena. It is the right default for any genomics table that is read more than once.

Why columnar wins for genomics tables:

- **Selective column reads.** A 30 GB variant table read for `(CHROM, POS, INFO/AF)` only touches three columns. CSV reads all 60.
- **Compression.** Variant tables are highly redundant per column (e.g. `CHROM` is 24 distinct values across billions of rows). Snappy / Zstd compresses them 10–30×.
- **Predicate pushdown.** `df.filter(pl.col("AF") > 0.01)` is evaluated at the row-group level; row groups whose `AF` max < 0.01 are skipped on disk.
- **Partitioning.** `path/chrom=1/`, `path/chrom=2/`, … lets a query for `WHERE chrom = 7` skip 95% of the file system.

A typical variant-table schema:

```python
import polars as pl

schema = pl.Schema({
    "chrom":      pl.Categorical,        # 24 categories; cheap
    "pos":        pl.Int32,
    "ref":        pl.Utf8,
    "alt":        pl.Utf8,
    "rsid":       pl.Utf8,
    "qual":       pl.Float32,
    "filter":     pl.Categorical,
    "ac":         pl.Int32,
    "an":         pl.Int32,
    "af":         pl.Float32,
    "gene":       pl.Categorical,
    "consequence": pl.Categorical,
    "clinvar":    pl.Utf8,
    "gnomad_af":  pl.Float32,
})

# Write partitioned
df.write_parquet(
    "variants/",
    use_pyarrow=True,
    pyarrow_options={"partition_cols": ["chrom"]},
    compression="zstd",
    compression_level=3,
)

# Read with predicate + projection pushdown
common = (
    pl.scan_parquet("variants/")
      .filter((pl.col("chrom") == "chr7") & (pl.col("gnomad_af") > 0.01))
      .select(["pos", "ref", "alt", "gene", "consequence"])
      .collect(streaming=True)
)
```

That snippet illustrates the operational point: a 200 GB partitioned Parquet variant table can be queried with a 4 GB laptop. The same query on a VCF would OOM or take 40 minutes.

## 3.3 Zarr — chunked tensors

[Zarr](https://zarr.dev/) is what Parquet is to tables, but for n-dimensional dense arrays. It stores arrays as a directory of compressed chunks, addressable by `(i_0, i_1, …)` indices. Each chunk is independently decompressed, so a small slice reads only the chunks it touches.

Where Zarr is the right choice:

- **Spatial transcriptomics.** Visium HD, Xenium, MERFISH, CosMx. The OME-Zarr [^omezarr] specification is the community standard for pyramidal images + cell-level expression.
- **Large dense single-cell.** When `.h5ad` files exceed ~50 GB, rewrite to Zarr — concurrent readers, parallel writes, no global lock.
- **Foundation-model embeddings.** scGPT / Geneformer / Nucleotide-Transformer embeddings of millions of cells fit naturally as a chunked `(N_cells, D)` array.
- **Multi-resolution images.** Pyramidal OME-Zarr lets a UI request only the resolution it can display.

```python
import zarr
import numpy as np

z = zarr.open(
    "embeddings.zarr",
    mode="w",
    shape=(10_000_000, 1024),
    chunks=(8192, 1024),
    dtype="float16",
    compressor=zarr.Blosc(cname="zstd", clevel=3, shuffle=zarr.Blosc.SHUFFLE),
)

# Streaming write
for i, batch in enumerate(batches_of(8192)):
    z[i*8192:(i+1)*8192] = batch
```

OME-Zarr is the standard endpoint for any new spatial dataset; the [NGFF spec](https://ngff.openmicroscopy.org/) is what Vizgen / 10x / nanostring import/export targets.

## 3.4 AnnData and MuData — the single-cell standard

[AnnData](https://anndata.readthedocs.io/) is the in-memory + on-disk container for single-cell data in the Python ecosystem. The disk form is HDF5 (`.h5ad`) or Zarr (`.zarr`). The data model is opinionated and very useful:

```text
AnnData (n_obs × n_var)
├── X         (sparse or dense expression)
├── obs       (per-cell metadata DataFrame)
├── var       (per-gene metadata DataFrame)
├── obsm      (per-cell embeddings: PCA, UMAP, scVI latent)
├── varm      (per-gene loadings)
├── obsp      (cell-cell graphs: neighbours, similarity)
├── varp      (gene-gene graphs)
├── layers    (alternative expression matrices: raw, counts, log1p)
└── uns       (unstructured everything-else)
```

MuData extends the same shape to multi-modal data — one `AnnData` per modality, joined by cell barcode.

When to leave AnnData:

- **Cohort-scale joint analysis** (millions of cells, many studies). Rewrite to Zarr-backed shards or AnnData-on-Zarr lazy mode.
- **R-first workflows.** Use `anndata2ri` / `zellkonverter` to round-trip between AnnData and SingleCellExperiment / SummarizedExperiment.

## 3.5 Hail VDS — the cohort-scale VCF format

Plain VCF stops being viable around N=10⁴. At N=10⁵ (UK Biobank), at N=10⁶ (All of Us), at the planned scales of the Million Veteran Program and MVP+, you need a sparse, distributed, columnar representation of genotypes.

[Hail](https://hail.is/) provides three relevant abstractions:

- **MatrixTable** — a (variant × sample) typed matrix with per-variant and per-sample annotations; backed by parquet-ish files on HDFS / GCS / S3.
- **VDS (Variant Dataset)** [^hail] — a sparse, reference-block-encoded MatrixTable specifically designed for joint-called cohorts. Stores reference blocks (long runs of homozygous reference) symbolically rather than per-variant.
- **VCF combiner** — the tool that ingests millions of per-sample GVCFs into a VDS without ever materialising the full N × M matrix.

UK Biobank's 500k genome release ships as a Hail VDS; gnomAD v4 is a Hail MatrixTable; All of Us exposes a Hail-backed cohort builder. If your cohort is >10⁴ samples and growing, Hail VDS is the format the field has converged on. There is no realistic competitor at that scale.

```python
import hail as hl

hl.init(default_reference="GRCh38", spark_conf={"spark.executor.memory": "32g"})

vds = hl.vds.read_vds("s3://aou-public/vds/aou-v8.vds")

# Filter to common, PASS, exonic variants on chr17
filt = vds.filter_variants(
    (vds.variant_data.locus.contig == "chr17") &
    (hl.len(vds.variant_data.alleles) == 2) &
    (vds.variant_data.filters.size() == 0)
)

# Compute per-gene allele counts
gene_counts = filt.variant_data.aggregate_rows(
    hl.agg.group_by(filt.variant_data.gene, hl.agg.sum(filt.variant_data.AC))
)
```

That code runs on tens of thousands of compute hours of joint-called genotypes without ever materialising a single dense matrix.

## 3.6 CRAM, BCF, bgzip + Tabix — the long-tail formats

- **CRAM** [^cram] — reference-compressed BAM. Stores reads as deltas against the reference. 30–60% smaller than BAM for short-read data. The archival standard at EGA / ENA / Sentieon shops. Cost: requires the *exact* reference to decompress; pin the MD5 (`UR=` / `M5=` in `@SQ` headers).
- **BCF** — binary VCF. 5–10× smaller than `.vcf.gz`, 3–5× faster to parse, indexable by Tabix. Use it for any VCF > 100 MB.
- **bgzip + Tabix** [^tabix] — the genomic-region index. Any genome-sorted file (VCF, BED, GFF3, MAF, custom TSV) can be `bgzip`'d and indexed with `tabix -p vcf` or `tabix -p bed`. Region queries become O(log n).

CRAM is non-negotiable for storing reads at scale. A 30× whole-genome BAM is ~80 GB; the equivalent CRAM is ~30 GB; over a 100,000-sample cohort that is 5 PB of avoidable storage cost.

## 3.7 The cost / performance comparison

A rough back-of-envelope for storing **one** 30× whole-genome sample, all derivatives included:

| Layer | Format | Size | Cold S3 / month | Re-derivable? |
| --- | --- | --- | --- | --- |
| Raw reads | FASTQ.gz | 90 GB | $0.36 (Glacier Deep Archive) | No |
| Raw reads | ORA | 18 GB | $0.07 | No |
| Aligned reads | BAM | 80 GB | $1.84 (S3 Standard) | Yes, ~6 CPU-h |
| Aligned reads | CRAM | 30 GB | $0.69 | Yes |
| Per-sample VCF | bgzipped VCF | 1.2 GB | $0.028 | Yes, ~30 min |
| Per-sample VCF | BCF | 0.4 GB | $0.009 | Yes |
| Cohort joint VCF | VCF.gz | $\propto N^2$ | huge | Yes |
| Cohort joint VCF | Hail VDS | $\propto N$ | manageable | Yes |
| Variant table | Parquet | ~5% of VCF | cheapest | Yes |

The pattern: **store the cheapest re-derivable form, archive the irreducible source, and partition everything that you will query.** Anything else is a budget leak waiting to be discovered when accounting reads the AWS bill.

## 3.8 Schema design

A common rookie mistake: shoving the cohort genotype matrix into a single wide Parquet with one column per sample. At N=10⁵ samples and 10⁸ variants that is 10⁵ columns × 10⁸ rows = a table no engine can ingest, let alone query.

The two correct shapes:

- **Long form** (Parquet) — `(variant_id, sample_id, gt, ad, dp, gq)` rows. Partition by `chrom` and `sample_id`. Cheap appends; expensive cross-sample joins.
- **Sparse matrix form** (Hail VDS / GLnexus BCF) — variants × samples with reference-block compression. Cheap cross-sample queries; specialised tooling.

Pick by access pattern:

- "Per-variant, across all samples" (GWAS, burden tests) → Hail VDS.
- "Per-sample, across all variants" (clinical reporting) → long-form Parquet partitioned by sample.
- "Both" → both, generated from the same source of truth.

The same rule applies to single-cell. Storing a (cells × genes) matrix as one row per cell with a JSON column of gene expression is a disaster at million-cell scale. Use AnnData on Zarr, or a sparse CSR Parquet (`row, col, value`) partitioned by `row_block`.

## 3.9 Why Excel and Google Sheets are not storage formats

Every senior engineer has lived this. A clinician emails an `.xlsx` of "definitive sample metadata". A row gets re-sorted by date and the sample IDs no longer match the genotypes. A gene symbol (`MARCH1`, `SEPT2`) is auto-converted to a date — a documented and *still* prevalent failure mode [^ziemann2016]. A study with N=2000 silently becomes N=1996 because someone hid four rows.

Rules:

- **Excel and Sheets are UIs, not stores.** Treat the workbook as a render of a Parquet / CSV that lives in version control.
- **Validate metadata at ingest.** Pydantic, Cerberus, `frictionless-py`, or a JSON Schema. Reject the spreadsheet before anyone runs anything.
- **Disable gene-symbol auto-coercion.** Or use HGNC IDs and let the symbol be a label.
- **Track changes in git.** A `samplesheet.csv` is a real artefact; `samples_final_v3_REAL_USE_THIS.xlsx` is not.

This is operational hygiene, not snobbery. The Ziemann et al. 2016 paper found that ~20% of published genomics papers had gene-symbol corruption from spreadsheet round-tripping. HGNC re-named ~30 genes in 2020 specifically to defuse the autoconvert problem.

## 3.10 The format-choice flowchart

```mermaid
flowchart TD
    Q[What are you storing?] --> T{Tabular?}
    T -- yes --> P{Many writers / queries?}
    P -- yes --> Parquet[Parquet, partitioned, Zstd]
    P -- no --> CSV[CSV / TSV — but plan to migrate]

    T -- no --> A{N-d array?}
    A -- yes --> Big{Larger than RAM, chunked access?}
    Big -- yes --> Zarr[Zarr / OME-Zarr]
    Big -- no --> NPZ[npz / pickle for in-memory only]

    Q --> R{Reads / Alignments?}
    R -- archival --> CRAM
    R -- working --> BAM

    Q --> V{VCF / genotypes?}
    V -- small cohort --> BCF[BCF + Tabix]
    V -- huge cohort --> VDS[Hail VDS / MatrixTable]

    Q --> S{Single-cell?}
    S -- one modality --> AnnData[.h5ad or .zarr]
    S -- multi-modal --> MuData[.h5mu]
```

When the answer is on this flowchart, take it. When it is not, write a `manifest.json` describing the format you invented and put the inventor's name in it.

## References

1. The Apache Parquet Project (2013–). *Apache Parquet*. <https://parquet.apache.org/> [^parquet]
2. The Apache Arrow Project (2016–). *Apache Arrow*. <https://arrow.apache.org/> [^arrow]
3. Miles, A. et al. (2020–). *Zarr — Chunked, compressed, N-dimensional arrays for Python*. <https://doi.org/10.5281/zenodo.3773450> [^zarr]
4. Moore, J. et al. (2021). *OME-NGFF: a next-generation file format for expanding bioimaging data-access strategies*. Nature Methods 18, 1496–1498. <https://doi.org/10.1038/s41592-021-01326-w> [^omezarr]
5. Virshup, I. et al. (2024). *anndata: Access and store annotated data matrices*. Journal of Open Source Software 9(101), 4371. <https://doi.org/10.21105/joss.04371> [^anndata]
6. Hail Team (2017–). *Hail: scalable genomic data analysis*. <https://hail.is/> [^hail]
7. Hsi-Yang Fritz, M. et al. (2011). *Efficient storage of high throughput DNA sequencing data using reference-based compression*. Genome Research 21(5), 734–740. <https://doi.org/10.1101/gr.114819.110> [^cram]
8. Li, H. (2011). *Tabix: fast retrieval of sequence features from generic TAB-delimited files*. Bioinformatics 27(5), 718–719. <https://doi.org/10.1093/bioinformatics/btq671> [^tabix]
9. Ziemann, M., Eren, Y. & El-Osta, A. (2016). *Gene name errors are widespread in the scientific literature*. Genome Biology 17, 177. <https://doi.org/10.1186/s13059-016-1044-7> [^ziemann2016]

## Where to next

[Reliability and observability](reliability.md) — the engineering discipline that turns a research pipeline into a clinical one.
