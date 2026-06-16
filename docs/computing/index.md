# Computing

> The environment underneath every analysis. Languages, containers, HPC, cloud, GPUs, and the reproducibility checklist that keeps your future self sane.

The omics community spans two scientific cultures: a **Python-first** one (single-cell, deep learning, infrastructure) and an **R-first** one (DESeq2, edgeR, limma, Bioconductor). A working senior engineer should be fluent enough in both to read the code and run it.

## Chapters

- **[Python + R scientific stack](python-r-stack.md)** — NumPy / pandas / SciPy / Polars / Scanpy / scVI / PyTorch on the Python side; Bioconductor / DESeq2 / edgeR / Seurat / Signac / GenomicRanges on the R side; how to mix them via Arrow, anndata2ri, and reticulate.
- **[Containers (Docker, Apptainer)](containers.md)** — image vs container, layered filesystems, registries, BioContainers, why HPC requires Apptainer, multi-arch builds, digests, the "pull-once-run-many" pattern.
- **[HPC and Slurm](hpc-slurm.md)** — job arrays for fan-out, GRES for GPU, fair-share, dependency chains, scratch vs project storage, the move from "submit-and-pray" to Nextflow-on-Slurm.
- **[Cloud (AWS, GCP, Azure, Terra)](cloud.md)** — S3 / GCS / Azure Blob for sample storage, EC2 / GCE / Azure VM for compute, Terra and DNAnexus as managed pipeline platforms, spot / preemptible economics, egress as a budget killer.
- **[GPUs for omics](gpus.md)** — where they help (DeepVariant, Parabricks, AlphaFold, scVI, single-cell foundation models) and where they don't (most VCF manipulation, most rearrangement-aware aligners); A100 vs H100 vs L40S vs consumer cards; mixed precision.
- **[Reproducibility checklist](reproducibility.md)** — pinned versions, container digests, reference-genome accessions, random seeds, environment manifests, the figure-design checklist.

## Three opinions

1. **Use conda / mamba for tools, `pip + uv` for libraries.** CLI bioinformatics tooling is shipped through bioconda; deep-learning libraries are shipped through PyPI. Mixing them works fine; pretending one channel covers both does not.
2. **A "works on my laptop" pipeline is a draft, not a deliverable.** Containerise it before you hand it to anyone else, including your future self.
3. **Budget egress, not just compute.** Pulling a 30× whole-genome BAM out of S3 to a workstation can cost more than running the analysis. Plan storage colocation up front.

## Where this material lives in the bigger picture

[Data engineering](../data-engineering/index.md) tells you *what* to build. This section tells you *where it runs*. [Landmark → Reference datasets](../landmark/datasets.md) tells you which of those datasets are already where, and at what cost.
