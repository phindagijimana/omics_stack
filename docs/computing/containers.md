# Containers (Docker, Apptainer)

> Every modern omics pipeline ships as a container. Knowing how to use them is not optional any more.

Bioinformatics tools have famously ugly dependencies: specific Python versions, specific glibc, specific htslib, specific Java for GATK, specific HDF5 for h5py, a JBLAS vs OpenBLAS choice for STAR. Installing them by hand wastes days; installing them on every node of a cluster wastes weeks. **Containers** ship a frozen filesystem + binaries + libraries that runs identically everywhere — laptop, SLURM, AWS Batch, Terra, the cluster down the hall.

## Why containers won (briefly)

Three independent forces converged around 2017–2019:

- **Docker** made the image / container split a developer-friendly UX.
- **The OCI spec** standardised the image format so registries became interchangeable.
- **Apptainer (then Singularity)** made the model work on HPC, where Docker's root daemon is a non-starter.

The result: by 2026, every credible bioinformatics tool publishes either a Docker image or a Bioconda package (which gets auto-built into a BioContainer). The only tools that do not are old enough to be EOL.

## The mental model

```mermaid
flowchart LR
    src[Dockerfile + code] --> build[docker build]
    build --> img[image - layered filesystem]
    img --> reg[registry: Docker Hub / Quay / GHCR / GCR / ECR]
    reg --> pull[docker pull / apptainer pull]
    pull --> run[container = running image + RW layer + namespaces]
    img --> sif[apptainer build → .sif]
    sif --> hpc[Apptainer on SLURM / LSF / PBS]
```

- An **image** is an immutable, content-addressed bundle of layers.
- A **layer** is a tar of filesystem changes from the previous layer; cached and shared between images.
- A **registry** is an object store of images, addressable by `repo/name:tag` or `repo/name@sha256:digest`.
- A **container** is a running process with the image's filesystem mounted, plus namespaces (PID, network, mount) for isolation.
- A **SIF** (Singularity Image Format) is the single-file Apptainer flavour — copy once, point SLURM at it.

## Docker on a laptop

```bash
# Pull a pipeline tool
docker pull quay.io/biocontainers/bwa-mem2:2.2.1--he513fc3_5

# Run it
docker run --rm \
    -v $PWD/data:/data:ro \
    -v $PWD/out:/out \
    -u $(id -u):$(id -g) \
    quay.io/biocontainers/bwa-mem2:2.2.1--he513fc3_5 \
    bwa-mem2 mem -t 8 /data/genome /data/r1.fq.gz /data/r2.fq.gz > /out/aln.sam
```

- `-v host:container:ro` mounts a host path into the container.
- `--rm` deletes the container after exit; the image remains.
- `-u $(id -u):$(id -g)` makes the output files owned by you, not by root. Forgetting this is the #1 newbie pain.

## Apptainer on HPC

HPC sites refuse to run Docker (its daemon runs as root). **Apptainer** [^apptainer] is the rootless alternative; it runs as your unprivileged user, reads the same OCI images, and is what every academic cluster actually supports.

```bash
# Build a .sif from a Docker image (one-time)
apptainer build deepvariant_1.6.1.sif docker://google/deepvariant:1.6.1

# Run it
apptainer exec --cleanenv \
    --bind $PWD/data:/data \
    --bind $PWD/out:/out \
    --bind /scratch:/scratch \
    --nv \
    deepvariant_1.6.1.sif \
    /opt/deepvariant/bin/run_deepvariant \
        --model_type=WGS \
        --ref=/data/GRCh38.fa \
        --reads=/data/sample.bam \
        --output_vcf=/out/sample.vcf.gz \
        --num_shards=$SLURM_CPUS_PER_TASK
```

- `--cleanenv` strips the host environment — defends against accidental `$PYTHONPATH` leakage.
- `--bind host:container` mounts a path; `host:container:ro` makes it read-only.
- `--nv` exposes NVIDIA GPUs to the container.
- A `.sif` is a single file; `scp` it to the cluster once, point SLURM at it forever (or until you re-pin).

## BioContainers — the community substrate

[BioContainers](https://biocontainers.pro/) is the auto-built container repository behind almost every published bioinformatics tool. Every Bioconda recipe auto-generates a corresponding container at `quay.io/biocontainers/<tool>:<version>--<build>`. This is what nf-core processes pull from, and what almost every Snakemake `container:` field points at.

The naming convention is uniform:

```text
quay.io/biocontainers/samtools:1.20--h50ea8bc_0
quay.io/biocontainers/bwa-mem2:2.2.1--he513fc3_5
quay.io/biocontainers/deepvariant:1.6.1--py310hdfd78af_0
```

The `--<hash>_<n>` suffix encodes the build environment; pin it.

A useful shortcut for ad-hoc work:

```bash
docker run --rm quay.io/biocontainers/multiqc:1.23--pyhdfd78af_0 multiqc .
```

## Tags vs digests — pin the digest

A tag is a mutable label (`:latest`, `:24.04.4`, `:main`). The maintainer can move it. A digest (`@sha256:…`) is the cryptographic identity of the exact bytes. For anything you intend to reproduce — clinical, regulatory, published — pin the digest.

```bash
# Get the digest of a pulled image
docker inspect --format='{{index .RepoDigests 0}}' nipreps/fmriprep:24.0.0

# Use it
docker pull nipreps/fmriprep@sha256:4c3b7e…
```

In Nextflow:

```groovy
process DEEPVARIANT {
    container 'google/deepvariant@sha256:c0aa9d1c79e8…'
    // ...
}
```

In Snakemake:

```python
rule deepvariant:
    container: "docker://google/deepvariant@sha256:c0aa9d1c79e8…"
```

The discipline is uniform: tag-pin during development; digest-pin before publication; record the digest in the manifest ([Data engineering → pipelines](../data-engineering/pipelines.md#25-manifests--the-audit-you-didnt-know-you-needed)).

## Multi-arch builds

Apple Silicon laptops are arm64; most HPC nodes are x86_64; AWS Graviton is arm64; H100 nodes are x86_64. A single image that runs on all of them is built with `docker buildx`:

```bash
docker buildx create --use --name multiarch
docker buildx build \
    --platform linux/amd64,linux/arm64 \
    -t ghcr.io/me/my-tool:0.1.0 \
    --push .
```

The registry stores a manifest list; the right architecture is pulled automatically. For most bioinformatics tools (which still ship x86_64-only binaries from upstream) this is academic; for pure-Python or pure-Rust tools, it just works.

## The "container per module" pattern

nf-core pipelines pin one container per process, by digest. The reasons:

- **Smaller blast radius.** A CVE in BWA's image does not touch the GATK image.
- **Independent upgrades.** Bumping `bcftools` is a one-line PR; no need to rebuild a monolithic 8 GB image.
- **Smaller pulls.** Each node pulls only what it needs.
- **Clear provenance.** The manifest enumerates one container per step.

The opposite pattern — one monolithic image with every tool — is tempting because it is one `pull` command. It is a maintenance disaster at the third version bump.

## Wave — just-in-time containers

[Wave](https://www.nextflow.io/docs/latest/wave.html) is Seqera Labs' just-in-time container builder. Instead of pulling a pre-built BioContainer, Wave constructs a minimal container *on the fly* from a Conda spec, caches it in a registry, and serves it. Useful when:

- You need a tool combination no single BioContainer provides.
- You want guaranteed-fresh CVE-patched base images.
- You are running on a registry-less environment (Wave streams the image).

Enable it in `nextflow.config`:

```groovy
wave { enabled = true }
fusion { enabled = true }   // optional: in-cloud file system overlay
```

## Profiling container overhead

Containers add overhead in three places:

- **Pull time.** First pull is slow; cache it. `apptainer pull --dir $SHARED_CACHE/sif/` gives the cluster a shared SIF cache.
- **Storage layer.** Apptainer reads from the SIF directly; Docker overlayfs adds a small per-IO overhead (~1–5%). For most genomics IO (sequential FASTQ / BAM reads) it is negligible.
- **GPU passthrough.** `--nv` is essentially free, but a misconfigured driver / CUDA / cuDNN combination silently falls back to CPU. Always verify with `nvidia-smi` inside the container.

A useful sanity check:

```bash
apptainer exec --nv container.sif python -c "import torch; print(torch.cuda.is_available(), torch.cuda.get_device_name(0))"
```

If `False`, the container's CUDA is incompatible with the host driver. Match the container's CUDA major to the host driver's compatibility table.

## A minimal Dockerfile for a Python pipeline

```dockerfile
# syntax=docker/dockerfile:1.6
FROM mambaorg/micromamba:1.5.8 AS base

USER root
RUN apt-get update && apt-get install -y --no-install-recommends \
        ca-certificates curl git build-essential \
    && rm -rf /var/lib/apt/lists/*
USER mambauser

# Reproducible env via conda-lock
COPY --chown=mambauser:mambauser conda-lock.yml /tmp/
RUN micromamba install -y -n base -f /tmp/conda-lock.yml \
    && micromamba clean --all --yes

# Your code
WORKDIR /app
COPY --chown=mambauser:mambauser pyproject.toml uv.lock ./
RUN pip install --no-deps -e .
COPY --chown=mambauser:mambauser src/ src/

# Pin entrypoint
ENV MAMBA_DOCKERFILE_ACTIVATE=1
ENTRYPOINT ["/usr/local/bin/_entrypoint.sh", "my_pipeline"]
```

Three things that make this a real template, not a toy:

- **`conda-lock.yml`** — fully resolved, hash-pinned env; reproducible across rebuilds.
- **Non-root `mambauser`** — defence in depth; Apptainer cares.
- **One `RUN` per logical layer** — minimises image size; preserves cache hits.

## Security and the registry

For clinical or regulated work:

- **Scan images for CVEs.** Trivy, Grype, Snyk. Add to CI; fail on Critical.
- **Sign images.** `cosign sign --key cosign.key …`; verify in CI before deploying.
- **Mirror the registry.** Pull through a private mirror (Harbor, AWS ECR, GCP Artifact Registry); never trust a public registry as a single point of failure.
- **Generate SBOMs.** `syft packages quay.io/biocontainers/bwa-mem2:2.2.1--he513fc3_5 -o spdx-json > sbom.json`. Attach to the manifest.
- **Renew base images on a schedule.** Bioconductor images, Debian / Ubuntu bases, CUDA bases — pick a release cycle and re-build quarterly.

## When *not* to containerise

- **A throwaway notebook on your laptop.** Just `pip install` it.
- **A pure shell one-liner.** `bcftools view foo.vcf.gz | head` does not need a Dockerfile.
- **An interactive HPC session.** Use `mamba activate` and the host environment.

The threshold for adopting a container is "more than one machine will run this". Once that is true, containerise.

## References

1. Merkel, D. (2014). *Docker: Lightweight Linux Containers for Consistent Development and Deployment*. Linux Journal 2014, 239. <https://dl.acm.org/doi/10.5555/2600239.2600241>
2. Kurtzer, G. M., Sochat, V. & Bauer, M. W. (2017). *Singularity: Scientific containers for mobility of compute*. PLoS ONE 12(5), e0177459. <https://doi.org/10.1371/journal.pone.0177459>
3. The Apptainer Project (2021–). *Apptainer — application containers for HPC and beyond*. <https://apptainer.org/> [^apptainer]
4. da Veiga Leprevost, F. et al. (2017). *BioContainers: an open-source and community-driven framework for software standardization*. Bioinformatics 33(16), 2580–2582. <https://doi.org/10.1093/bioinformatics/btx192>
5. Grüning, B. et al. (2018). *Bioconda: sustainable and comprehensive software distribution for the life sciences*. Nature Methods 15, 475–476. <https://doi.org/10.1038/s41592-018-0046-7>
6. Open Container Initiative (2016–). *OCI Image Format Specification*. <https://github.com/opencontainers/image-spec>

## Where to next

[HPC and Slurm](hpc-slurm.md) — the scheduler that runs your containers at scale.
