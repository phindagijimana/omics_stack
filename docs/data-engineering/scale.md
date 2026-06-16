# Performance and scale

> Fan-out across a million samples, GPU acceleration, distributed joint genotyping, and the per-sample cost trap that turns a clever pipeline into a dead one.

Most omics pipelines fail their first scaling test long before they hit "big data" volumes. The pain is rarely bytes per second; it is heterogeneous data, partial failures, schema drift, egress, and the multiplier between *per-sample* cost and *cohort* cost. This chapter is the operations playbook for getting from N=10² to N=10⁶ without setting money on fire.

## 5.1 The scales that matter

| Scale | Examples | Engineering regime |
| --- | --- | --- |
| N=10–100 | A PI's pilot, a thesis cohort | One workstation; Snakemake or Nextflow on a small SLURM |
| N=10³ | A typical R01 study | SLURM with arrays; per-sample manifests; GLnexus joint genotyping |
| N=10⁴ | TCGA, single-institution biobanks | Nextflow / WDL with cloud burst; Hail VDS; multi-region storage planning |
| N=10⁵ | UK Biobank, FinnGen | Hail-on-Spark; cohort-aware caching; egress is now a line item |
| N=10⁶ | All of Us, MVP, future global biobanks | Distributed everything; spot economics; budget is the bottleneck |

Each jump roughly multiplies engineering complexity by 5×, not 10×. The architecture that worked at N=10³ usually limps to N=10⁴ and falls over at N=10⁵.

## 5.2 Fan-out: the embarrassingly parallel half

Most of a genomics pipeline is embarrassingly parallel across samples. Alignment, dedup, BQSR, single-sample variant calling, single-sample QC — none of them touch another sample. The fan-out pattern:

```mermaid
flowchart LR
    SS[samplesheet.csv N samples] --> SP{scheduler split}
    SP --> A1[BWA-MEM2 sub 001]
    SP --> A2[BWA-MEM2 sub 002]
    SP --> A3[BWA-MEM2 sub N]
    A1 --> V1[DeepVariant sub 001]
    A2 --> V2[DeepVariant sub 002]
    A3 --> V3[DeepVariant sub N]
    V1 --> JC[GLnexus / VDS combiner joint genotype]
    V2 --> JC
    V3 --> JC
    JC --> CO[cohort VCF / VDS]
```

The discipline:

- **One sample, one task.** Do not pack three samples into a process to "save startup". You lose retryability, blast-radius isolation, and resource accounting.
- **Independent `work/` per task.** Nextflow does this by default; Snakemake with `--default-resources` does too. Two tasks sharing a scratch directory is a recipe for race conditions.
- **Cap concurrency at the cluster, not the pipeline.** SLURM `%N` array limit, Nextflow `executor.queueSize`, or AWS Batch `desiredvCpus`. Pipelines that submit 50,000 jobs to a 200-slot queue irritate everyone.

For SLURM:

```bash
#!/usr/bin/env bash
#SBATCH --job-name=sarek
#SBATCH --array=1-4000%50              # cap to 50 concurrent
#SBATCH --partition=cpu
#SBATCH --cpus-per-task=16
#SBATCH --mem=96G
#SBATCH --time=24:00:00
#SBATCH --output=logs/%x_%A_%a.out

set -euo pipefail
sub=$(awk -F, -v i="$SLURM_ARRAY_TASK_ID" 'NR==i+1 {print $1}' samplesheet.csv)
apptainer exec --bind /scratch:/scratch sarek_3.4.0.sif \
    nextflow run nf-core/sarek -r 3.4.0 -profile slurm,singularity \
        --input <(grep -E "^(sample|${sub})," samplesheet.csv) \
        --outdir /scratch/${USER}/sarek-${sub}/
```

The pattern above lets a single nf-core release run on a single sample without the overhead of running 4000 of them under one Nextflow head. The trade-off is more bookkeeping; the win is per-sample resumability without invalidating the cohort cache.

## 5.3 The narrow neck: joint genotyping

The other half — joint genotyping, kinship, PCA, GWAS, burden tests — is *not* embarrassingly parallel. It is variant-major: every variant touches every sample. This is where the architecture matters.

| Tool | Model | Scales to | When to use |
| --- | --- | --- | --- |
| **GATK GenomicsDBImport + GenotypeGVCFs** | Per-interval combine, joint genotype | ~10⁴ samples | Default GATK best-practice; familiar |
| **GLnexus** [^glnexus2018] | Streaming joint genotyping from GVCFs | ~10⁵ samples | DeepVariant + GLnexus is the modern default |
| **Hail VDS combiner** [^hail] | Sparse, reference-block-encoded MatrixTable | 10⁶+ samples | UKB, AoU, gnomAD pattern |
| **DeepVariant + GLnexus** | DV per-sample GVCFs → GLnexus → BCF/VCF | 10⁵+ samples | Highest accuracy + linear-time joint |
| **DRAGEN / Sentieon joint** | Vendor-proprietary fast paths | 10⁴–10⁵ | When licensed; very fast |

A worked sketch with DeepVariant + GLnexus:

```bash
# Per-sample: DeepVariant on a GPU
run_deepvariant \
    --model_type=WGS \
    --ref=GRCh38.fa \
    --reads=$BAM \
    --output_gvcf=$SAMPLE.g.vcf.gz \
    --num_shards=64

# Cohort: GLnexus joint genotyping; ~linear in N
glnexus_cli --config DeepVariantWGS \
    --threads 32 --mem-gbytes 240 \
    cohort_gvcfs/*.g.vcf.gz \
    | bcftools view - -Ob -o cohort.bcf

bcftools index cohort.bcf
```

At UKB scale (~500k samples) the GLnexus or Hail-VDS-combiner approach finishes in days on a large Spark or Slurm cluster; the naive GATK approach does not finish.

## 5.4 GPU acceleration: where it actually helps

| Workload | GPU speedup | Tooling |
| --- | --- | --- |
| **BWA-MEM / minimap2** | 6–20× | NVIDIA Parabricks `fq2bam` [^parabricks] |
| **HaplotypeCaller / Mutect2** | 4–10× | Parabricks `haplotypecaller` / `mutectcaller` |
| **DeepVariant** | 3–10× | DeepVariant on GPU, Parabricks `deepvariant` |
| **RNA-seq STAR alignment** | 5–10× | Parabricks `rna_fq2bam` |
| **Structural variant callers** | 2–5× | Parabricks `manta` (partial) |
| **AlphaFold-2 / -3** | 50–200× vs CPU | Official containers; ColabFold |
| **scVI / scANVI / totalVI** | 10–100× | scvi-tools on a single A100 |
| **Single-cell foundation models** | Only viable on GPU | scGPT, Geneformer, Universal Cell Embeddings |
| **GWAS regressions** | 10–50× | Hail-on-GPU (experimental), regenie + GPU plugins |

Where GPUs **do not** help in any meaningful way:

- `bcftools` / `samtools` / `vcfanno` — CPU-bound, branchy code.
- Most rearrangement-aware SV callers (DELLY, GRIDSS) — graph traversal heavy.
- VEP / SnpEff annotation — IO-bound text munging.
- Most QC summarisation (Picard, MultiQC) — IO-bound.

The Parabricks bet is good for any production cohort > a few thousand WGS samples. The per-sample wall-clock drops from ~30 h to ~3 h on a single A100 or H100, and the throughput on an 8-GPU node is enough to keep a sequencer fed. For research-scale (N<1000) the CPU pipelines are usually cheaper end to end once you account for GPU price.

See [GPUs for omics](../computing/gpus.md) for the hardware comparison.

## 5.5 Memory profile per stage

Knowing the memory regime per stage prevents most OOMs. Rough numbers for human WGS at 30×:

| Stage | Peak memory | Walltime (16 CPU, no GPU) |
| --- | --- | --- |
| FastQC | 1 GB | 20 min |
| fastp / Trim Galore | 4 GB | 30 min |
| BWA-MEM2 | 40 GB (index alone is 30 GB) | 6 h |
| MarkDuplicatesSpark | 48 GB | 2 h |
| BQSR | 16 GB | 90 min |
| HaplotypeCaller (per interval) | 8 GB | 6 h total |
| DeepVariant | 32 GB | 5 h CPU / 30 min GPU |
| Picard CollectWgsMetrics | 8 GB | 60 min |
| GLnexus (cohort, 5k samples) | 240 GB | 12 h |
| Hail VDS combiner (cohort, 100k) | distributed | 24–48 h on a sized Spark cluster |
| VEP --offline --everything | 16 GB | 3 h |

The architectural takeaway: BWA's index, MarkDuplicatesSpark, and GLnexus / VDS are the three places where memory matters most. Right-size them; leave the rest at the cluster default.

## 5.6 The per-sample-cost trap

The single most expensive mistake in scaling: optimising the science, ignoring the dollar.

A pipeline that costs **$50/sample** sounds great. At **N=10³** it is $50,000 — a reasonable R01 line item. At **N=10⁵** (UKB scale) it is $5 M — funded only by a consortium. At **N=10⁶** (AoU scale) it is **$50 M** — only feasible with a national program or industry partner.

Three rules that drop per-sample cost by 5–10× when applied carefully:

- **Reference and intermediate cache.** BWA index, dbSNP, gnomAD, VEP cache: pull once per node, mount many. Re-downloading per task at $0.09/GB egress is a *silent* cost.
- **Right-sized retries.** A walltime overrun that bumps a job from `cpu` to `bigmem` is fine; doing it on every job because the default request was too low is not.
- **Tier by access pattern.** Frequently re-read references on hot storage; per-sample BAMs on Intelligent-Tiering; raw FASTQ on Glacier Deep Archive (see [Cloud](../computing/cloud.md)).

A back-of-envelope for human WGS:

| Substrate | $ / WGS (rough) |
| --- | --- |
| University SLURM (already paid for) | $5–20 (storage only) |
| AWS Batch on-demand | $80–150 |
| AWS Batch on spot | $30–60 |
| GCP Batch on preemptible | $25–55 |
| AWS HealthOmics | $35–70 (managed, fewer knobs) |
| Parabricks on A100 spot | $20–40 |
| Sequencer vendor end-to-end (DRAGEN cloud) | $40–80 |

These are 2026 ballpark figures and they move with instance pricing; the *ratios* between them are stable. The right answer is almost always "spot for fan-out, on-demand for the joint-genotyping head, archive for the cold tier".

## 5.7 Spot / preemptible economics

For embarrassingly parallel work — alignment, single-sample calling, QC — spot / preemptible instances are 60–80% cheaper than on-demand. With a checkpoint-restart story (Nextflow's `errorStrategy 'retry'` plus content-addressable caching), the occasional pre-emption is a 10-minute setback, not a lost job.

For the joint-genotyping head (GLnexus, Hail combiner, GenomicsDBImport on a 240 GB node), use on-demand. A pre-emption mid-shuffle costs more in restart time than the savings.

In Nextflow:

```groovy
process BWA_MEM { label 'process_high_spot' }
process GLNEXUS { label 'process_huge_on_demand' }

profiles {
  awsbatch {
    process {
      withLabel: 'process_high_spot' {
        queue = 'spot-queue'
        cpus  = 16
      }
      withLabel: 'process_huge_on_demand' {
        queue = 'on-demand-queue'
        cpus  = 64
        memory = 480.GB
      }
    }
  }
}
```

One config split saves six figures at cohort scale.

## 5.8 Egress is the budget killer

Cloud providers charge ~$0.09/GB for data leaving the cloud. The numbers that matter:

- **30× WGS BAM** ≈ 80 GB → $7.20 to download once. Multiply by 10⁵ samples = **$720,000**.
- **CRAM** ≈ 30 GB → $2.70. Same cohort = $270,000.
- **Per-sample VCF.gz** ≈ 1.2 GB → $0.11. Cohort: $11,000.

The architectural rules:

- **Compute where the data is.** UKB raw on Azure / DNAnexus → compute there. AoU raw on Terra (GCP) → compute there. gnomAD on GCS → query in-place with Hail.
- **Never re-export raw reads.** Derivatives (VCF, summary statistics, Parquet) are 10–100× smaller.
- **One-way egress for results only.** A 5 MB association statistics file is a reasonable thing to download; an 80 GB BAM is not.
- **Negotiate egress credits.** AWS / GCP / Azure offer non-profit / academic programs. Ask. They will often credit a one-time bulk export.

## 5.9 The big consortium scales (briefly)

- **UK Biobank** [^ukb]. ~500,000 WGS released as a Hail VDS hosted on DNAnexus / Azure. Compute-in-place via DNAnexus / Spark. Egress is essentially zero because the data does not move; analyses run inside the UKB Research Analysis Platform.
- **All of Us** [^aou]. ~250,000 (heading to 1 M) WGS on Terra (Google Cloud). Cohort builder + Hail-on-Spark + Jupyter / RStudio workbench. Same in-place pattern.
- **gnomAD** [^gnomad]. Cohort-level allele frequencies released as Hail tables on GCS. Queried in-place by anyone.
- **Million Veteran Program (MVP)**. ~1 M genomes, currently a mix of Genoox / VA on-premises, moving toward a hybrid cloud / VA-Azure architecture.

The lesson is uniform: at this scale, the data does not move. The compute moves to the data.

## 5.10 The cost-aware checklist

- [ ] **Per-sample dollar number** computed and reviewed every quarter. If you cannot quote it, you do not own the cost.
- [ ] **Spot / preemptible** for fan-out stages; on-demand only where pre-emption costs > savings.
- [ ] **Reference cache** mounted per node; not re-downloaded per task.
- [ ] **Tiered storage** — hot for working derivatives, cold for raw reads.
- [ ] **CRAM not BAM** for archival reads.
- [ ] **In-place compute** for any dataset > 10 TB hosted on a cloud provider.
- [ ] **Egress monitor** — daily report; alert on a 24-h spike.
- [ ] **A cohort cost model** — `cost_per_sample × N + joint_cost(N) + storage(N)` — kept in the repo, updated quarterly.

Pipelines die from per-sample cost, not from algorithmic limits. The teams that scale are the ones who treat cost as a first-class engineering metric, alongside accuracy and latency.

## References

1. Yun, T. et al. (2020). *Accurate, scalable cohort variant calls using DeepVariant and GLnexus*. Bioinformatics 36(24), 5582–5589. <https://doi.org/10.1093/bioinformatics/btaa1081> [^glnexus2018]
2. NVIDIA Corporation (2020–). *NVIDIA Parabricks*. <https://docs.nvidia.com/clara/parabricks/> [^parabricks]
3. Hail Team (2017–). *Hail: scalable genomic data analysis*. <https://hail.is/> [^hail]
4. Bycroft, C. et al. (2018). *The UK Biobank resource with deep phenotyping and genomic data*. Nature 562, 203–209. <https://doi.org/10.1038/s41586-018-0579-z> [^ukb]
5. All of Us Research Program Investigators (2019). *The "All of Us" Research Program*. New England Journal of Medicine 381, 668–676. <https://doi.org/10.1056/NEJMsr1809937> [^aou]
6. Karczewski, K. J. et al. (2020). *The mutational constraint spectrum quantified from variation in 141,456 humans*. Nature 581, 434–443. <https://doi.org/10.1038/s41586-020-2308-7> [^gnomad]
7. Halldorsson, B. V. et al. (2022). *The sequences of 150,119 genomes in the UK Biobank*. Nature 607, 732–740. <https://doi.org/10.1038/s41586-022-04965-x>

## Where to next

That closes the data-engineering section. The next chapter — [Python + R scientific stack](../computing/python-r-stack.md) — is the substrate everything above runs on top of.
