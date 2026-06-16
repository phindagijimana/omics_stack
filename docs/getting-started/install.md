# Installing your environment

> The minimum toolchain to run every example in this handbook.

The genomics community has converged on a small set of tools. Get these installed once and you can follow every chapter.

## What you need

| Tool | Why | How |
|---|---|---|
| **Python 3.12** | Almost every analysis library | [miniforge](https://github.com/conda-forge/miniforge) installer |
| **mamba / conda** | Bioinformatics packaging | comes with miniforge |
| **bioconda** channel | Bedrock of CLI tooling | `conda config --add channels bioconda` |
| **Apptainer (or Docker)** | Reproducible pipelines | [apptainer.org](https://apptainer.org) |
| **Nextflow** | Workflow runner used by nf-core | `curl -s https://get.nextflow.io \| bash` |
| **`samtools` / `bcftools` / `bwa-mem2`** | Read alignment + VCF manipulation | `mamba install -c bioconda samtools bcftools bwa-mem2` |
| **VS Code** | IDE — Remote-SSH plugin if you SSH | [code.visualstudio.com](https://code.visualstudio.com/) |
| **`git` + `git-lfs`** | Version control (large files) | system package |

## The 5-minute install

```bash
# 1. Install miniforge (mamba + conda + python)
curl -L -O https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-Linux-x86_64.sh
bash Miniforge3-Linux-x86_64.sh -b

# 2. Activate, then enable the bioconda channel order
source ~/miniforge3/bin/activate
conda config --set channel_priority strict
conda config --add channels bioconda
conda config --add channels conda-forge

# 3. Make a project env
mamba create -n omics python=3.12 \
    samtools bcftools bwa-mem2 minimap2 \
    fastqc multiqc seqkit \
    nextflow nf-core \
    bedtools tabix htslib

mamba activate omics

# 4. Install the Python scientific stack
pip install numpy pandas scipy scikit-learn matplotlib seaborn \
            pysam pyvcf3 cyvcf2 \
            scanpy anndata scvi-tools \
            biopython gffutils pyranges
```

## Verify

```bash
samtools --version | head -1   # samtools 1.x
bcftools --version | head -1   # bcftools 1.x
bwa-mem2 version               # 2.x
nextflow -v                    # nextflow version 24.x
python -c "import pysam; print(pysam.__version__)"
python -c "import scanpy as sc; sc.logging.print_header()"
```

If every command prints a version, you're done.

## Reference data

Reference genomes are large (~3 GB compressed for human GRCh38). For everything in *Getting started* you only need chromosome 22:

```bash
mkdir -p ~/omics_refs && cd ~/omics_refs

# GRCh38 chr22 (~50 MB)
wget https://hgdownload.soe.ucsc.edu/goldenPath/hg38/chromosomes/chr22.fa.gz
gunzip chr22.fa.gz
samtools faidx chr22.fa
bwa-mem2 index chr22.fa

# Known variants for BQSR / annotation (chr22 only)
wget https://ftp.ncbi.nlm.nih.gov/snp/organisms/human_9606/VCF/00-common_all.vcf.gz
# (we'll subset to chr22 in the variant tutorial)
```

For full-genome work, see [Fundamentals → Reference genomes](../fundamentals/reference-genomes.md).

## A note on Apptainer vs Docker

On an HPC cluster you almost certainly cannot run Docker (root daemon is forbidden). **Apptainer** (the SingularityCE fork) is the standard substitute — same image format works for Docker pulls. On a laptop, use whichever you already have.

```bash
# Apptainer pull of a public Docker image
apptainer pull docker://broadinstitute/gatk:4.5.0.0
apptainer exec gatk_4.5.0.0.sif gatk --version
```

## Editor setup (optional but recommended)

VS Code with the following extensions covers ~90% of day-to-day work:

- **Python** + **Pylance** — Python language server.
- **Jupyter** — interactive notebooks.
- **Remote-SSH** — develop on the HPC node where the data lives.
- **Nextflow** (nf-core) — syntax highlighting.
- **Even Better TOML / YAML** — for `nextflow.config`, `multiqc_config.yaml`, `Snakefile`.

For deeper IDE and dev-environment guidance, see [Computing → Reproducibility](../computing/reproducibility.md).

## Where to next

[Your first FASTQ](first-fastq.md) — load and inspect a real sequencing file.
