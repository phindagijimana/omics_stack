# Your first variant call

> Align reads, call variants, look at the VCF. The shortest path from FASTQ to "this person has a non-reference allele at chr22:42,127,941".

This page does **the world's smallest variant-calling pipeline**: BWA-MEM2 alignment → samtools sort → DeepVariant (or GATK HaplotypeCaller) → bcftools. Output is a tiny VCF that you can inspect by eye.

For depth on each step, see [Genomics → Variant calling](../genomics/variant-calling.md).

## The pipeline at a glance

```mermaid
flowchart LR
    FQ[FASTQ R1 + R2] -->|bwa-mem2| SAM[SAM]
    SAM -->|samtools sort| BAM[Sorted BAM]
    BAM -->|samtools index| BAI[.bai index]
    BAI -->|DeepVariant<br/>or HaplotypeCaller| VCF[VCF.gz]
    VCF -->|bcftools view| OUT["chr22 variants"]
    style FQ fill:#fff,stroke:#888
    style OUT fill:#e0fff0,stroke:#444
```

## Prerequisites

You have:

- the `sub-tiny_R1.fastq.gz` / `sub-tiny_R2.fastq.gz` from [Your first FASTQ](first-fastq.md);
- chr22 FASTA + index from [Installing your environment](install.md);
- `bwa-mem2`, `samtools`, `bcftools` on PATH;
- Apptainer (for the DeepVariant container).

## Step 1 — Align

```bash
REF=~/omics_refs/chr22.fa

bwa-mem2 mem -t 4 \
    -R "@RG\tID:sub-tiny\tSM:sub-tiny\tLB:lib1\tPL:ILLUMINA" \
    "$REF" sub-tiny_R1.fastq.gz sub-tiny_R2.fastq.gz \
  | samtools sort -@ 4 -o sub-tiny.bam -

samtools index sub-tiny.bam
samtools flagstat sub-tiny.bam
```

`samtools flagstat` gives you:

```text
1000 + 0 in total (QC-passed reads + QC-failed reads)
1000 + 0 primary
0 + 0 secondary
0 + 0 supplementary
...
1000 + 0 mapped (100.00% : N/A)
500 + 0 properly paired (50.00% : N/A)
```

What to look at:

- **Mapped %** — for whole-genome on the right reference, ≥ 95%. Lower → wrong reference or contamination.
- **Properly paired %** — for paired-end, ≥ 90%. Lower → adapter issues or library prep.
- **Duplicates** — flagged by `samtools markdup` (we skipped it for speed); typically 5-15% for whole-genome.

## Step 2 — Call variants with DeepVariant

DeepVariant is the deep-learning variant caller from Google. It is the modern default for short-read germline calling.

```bash
apptainer pull docker://google/deepvariant:1.6.0

apptainer exec \
    --bind $(pwd):/data \
    --bind ~/omics_refs:/refs \
    deepvariant_1.6.0.sif \
    /opt/deepvariant/bin/run_deepvariant \
        --model_type=WGS \
        --ref=/refs/chr22.fa \
        --reads=/data/sub-tiny.bam \
        --output_vcf=/data/sub-tiny.vcf.gz \
        --num_shards=4 \
        --regions="chr22"
```

For the tiny fixture this finishes in seconds. For a whole genome it is hours on a single node, or ~30 min on a GPU.

### Alternative — GATK HaplotypeCaller

```bash
apptainer pull docker://broadinstitute/gatk:4.5.0.0
apptainer exec gatk_4.5.0.0.sif gatk HaplotypeCaller \
    -R ~/omics_refs/chr22.fa \
    -I sub-tiny.bam \
    -O sub-tiny.gatk.vcf.gz \
    -L chr22
```

GATK is the long-standing standard. DeepVariant is the modern preferred default for accuracy on diploid germline samples; GATK is preferred for somatic calling (with Mutect2) and pedigree analysis (with HaplotypeCaller in GVCF mode → joint genotyping).

For when each is the right tool, see [Genomics → Variant calling](../genomics/variant-calling.md#choosing-a-caller).

## Step 3 — Look at the VCF

```bash
bcftools view sub-tiny.vcf.gz | head -50
```

You'll see two sections — a header (`##...`) describing fields, and one record per variant:

```text
#CHROM  POS       ID  REF  ALT  QUAL  FILTER  INFO          FORMAT     sub-tiny
chr22   16050075  .   A    G    37.1  PASS    DP=12;...     GT:GQ:DP   0/1:99:12
chr22   16050115  .   G    A    20.4  RefCall DP=6;...      GT:GQ:DP   0/0:30:6
```

Read this row by row:

| Column | What it means |
|---|---|
| `CHROM`, `POS` | Genomic coordinate (1-based) |
| `ID` | dbSNP rsID if known; `.` otherwise |
| `REF`, `ALT` | Reference and alternate alleles |
| `QUAL` | Phred-scaled probability the variant is *not* real (higher = more confident) |
| `FILTER` | `PASS` or the name of the filter that excluded it |
| `INFO` | `;`-separated key=value annotations (depth `DP`, allele frequency `AF`, ...) |
| `FORMAT` | The keys for the per-sample fields |
| `sub-tiny` | The per-sample values — here genotype `0/1` (heterozygous) at depth 12 with quality 99 |

## Step 4 — Filter and count

```bash
# How many variants total?
bcftools view -H sub-tiny.vcf.gz | wc -l

# Only PASS variants
bcftools view -f PASS sub-tiny.vcf.gz | bcftools view -H | wc -l

# Only SNVs (single-nucleotide variants)
bcftools view -f PASS -v snps sub-tiny.vcf.gz | bcftools view -H | wc -l

# Only indels (insertions and deletions)
bcftools view -f PASS -v indels sub-tiny.vcf.gz | bcftools view -H | wc -l

# Transition / transversion ratio — a basic sanity check; ~2.0 for human WGS
bcftools stats sub-tiny.vcf.gz | grep "ts/tv"
```

## What you just did

You ran a *real* variant-calling pipeline. The fixture is tiny, but the commands scale to a 30× whole genome — only the runtimes change.

Three things that beginners often miss:

1. **The read group** (`-R "@RG\t..."`) is mandatory. Without it, every downstream tool will refuse to merge samples and Mutect2 cannot call somatic variants.
2. **Sorting and indexing** (`samtools sort` + `samtools index`) is what makes random access possible. Skip it and the caller will read sequentially → 100× slower.
3. **The reference must match the reads.** A read aligned to GRCh37 cannot be merged with a read aligned to GRCh38. Document the build everywhere. See [Fundamentals → Reference genomes](../fundamentals/reference-genomes.md).

## Where to next

[Your first figure](first-figure.md) — visualise these variants on a genome browser-style track.
