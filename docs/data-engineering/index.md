# Data engineering for omics

> Building pipelines that run, run reproducibly, and run at scale.

This section assumes you can read Python and shell, and have followed at least one bioinformatics tutorial end-to-end. It is opinionated; it favours the tools and patterns that hold up when a project moves from "one researcher and a laptop" to "a clinical lab processing thousands of samples per month".

## Chapters

- **[Workflow languages](workflows.md)** — Nextflow, Snakemake, WDL / Cromwell, Galaxy, Make. What each was designed for, how the syntax differs, when to pick one over the others, why a clinical pipeline today is almost certainly Nextflow + nf-core.
- **[The pipeline mental model](pipelines.md)** — DAGs, idempotency, content-addressable caching, intermediates, manifests, dataset versioning (DataLad, dvc), the channel / promise pattern.
- **[Storage formats](storage.md)** — Parquet for variant tables, Zarr for huge tensor blobs, AnnData / MuData for single-cell, OME-Zarr for spatial, BCF for VCF at scale. When to denormalise. Why Excel is not a storage format.
- **[Reliability & observability](reliability.md)** — health checks, retries, partial failure, idempotent re-runs, structured logs, run manifests, audit trails. The boring engineering that turns a research pipeline into a clinical-grade one.
- **[Performance & scale](scale.md)** — fan-out across a million samples, GPU-accelerated callers (Parabricks, Clara), distributed joint genotyping, columnar VCF formats (Hail VDS, GLnexus), the per-sample-cost trap.

## Three claims this section makes up-front

1. **The interesting problem is moving from N=10 to N=10⁵, not from N=10⁵ to N=10⁹.** Most omics pipelines fail their first scaling test long before they hit "big data" volumes. The pain is heterogeneous data, schema drift, and partial failures — not bytes per second.
2. **Caching is mandatory, not optional.** A pipeline that re-runs every step on every restart is a research tool, not an engineering tool. Content-addressable caches (Nextflow's `-resume`, Snakemake's `--rerun-incomplete`) are how teams ship.
3. **Provenance is the product.** A genomic finding without a complete trail back to its raw reads — pipeline version, container digest, reference build, parameter hash, input checksums — cannot be defended, repeated, or filed with a regulator. Pipelines that don't emit a manifest are technical debt.

## Where this material lives in the bigger picture

This section is the *operations* layer. [Genomics](../genomics/index.md), [Transcriptomics](../transcriptomics/index.md), and the rest are *what* the pipelines compute. [Computing](../computing/index.md) is *where* they run. [Landmark → Major pipelines](../landmark/pipelines.md) is a catalogue of the production pipelines you'll reach for before writing your own.
