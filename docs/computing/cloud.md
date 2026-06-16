# Cloud (AWS, GCP, Azure, Terra)

> When the cluster fills up, when the data lives in S3, or when a sponsor won't host the data on-prem. The opinionated tour.

The genomics community has gone *cloud-first* for cohort-scale work (UK Biobank, All of Us, MVP, FinnGen). The reasons: data gravity (datasets too large to copy to on-prem), elasticity (spin up 10,000 cores for a week, shut them down), and access control (de-identified data with PHI flags, audit logs, geographic restrictions). The trap: egress fees and idle compute.

## The three platform-stack layers

```mermaid
flowchart TB
    L1[Raw IaaS: EC2 / GCE / Azure VM] --> L2[Managed batch: AWS Batch / GCP Batch / Azure Batch]
    L2 --> L3[Managed pipeline platforms: Terra / DNAnexus / AWS HealthOmics]
    style L1 fill:#fff,stroke:#888
    style L3 fill:#e0fff0,stroke:#444
```

The higher you climb, the less infrastructure you manage and the more you pay per CPU-hour for the convenience. Decision rule: prefer the highest layer that supports your workflow language.

## Object storage — the single most important choice

| Service | Region pricing model | Multipart upload | Lifecycle policies |
|---|---|---|---|
| **AWS S3** | Per-region; egress to internet $$$ | Yes | Glacier, Deep Archive, Intelligent-Tiering |
| **GCS** | Per-region; cross-region replication | Yes | Nearline, Coldline, Archive |
| **Azure Blob** | Per-region | Yes | Hot, Cool, Archive |

The big three are functionally equivalent; the choice usually follows whichever dataset / sponsor / institute already committed. The pattern is the same: raw data in cheap object storage, compute reads it directly, intermediate outputs live in object storage too, processed analytic tables are in Parquet.

**Egress is the budget killer.** Moving a 10 PB cohort out of AWS to on-prem is roughly $1M in egress at standard rates. Plan compute next to the data.

## Compute — VMs, batch, or platform

### Raw IaaS (EC2 / GCE / Azure VM)

```bash
# AWS — boot an instance with one of the genomics AMIs
aws ec2 run-instances \
    --image-id ami-0123456789abcdef \
    --instance-type m6i.32xlarge \
    --count 1 --key-name my-key \
    --security-group-ids sg-... --subnet-id subnet-...

# When you're done — paying for an idle VM is the #1 cloud bill source
aws ec2 terminate-instances --instance-ids i-...
```

Right for: development boxes, one-off jobs, anything where you control the orchestration. Wrong for: production cohort pipelines (you'll re-invent Slurm).

### Managed batch (AWS Batch / GCP Batch / Azure Batch)

Submit jobs to a queue; the platform spins up VMs to match the queue depth, runs the jobs, tears the VMs down. Right for: fan-out workloads (one job per sample). The Nextflow / Snakemake / Cromwell executors target this layer.

```bash
nextflow run nf-core/sarek \
    -profile awsbatch -bucket-dir s3://my-bucket/work \
    --input samplesheet.csv
```

### Managed pipeline platforms

| Platform | Cloud | Workflow language | Notes |
|---|---|---|---|
| **Terra**[^terra] | GCP + Azure | WDL | Broad-hosted; All of Us, AnVIL, TCGA Cloud Resources live here |
| **DNAnexus**[^dnanexus] | AWS + Azure | WDL + Nextflow + native | Commercial; UK Biobank's RAP runs here |
| **AWS HealthOmics**[^aws_omics] | AWS | WDL + Nextflow + CWL | First-party AWS; native storage for FASTQ/BAM/VCF/CRAM, "VariantStore" |
| **Seqera Platform (Tower)**[^tower] | All three + on-prem | Nextflow | Run + monitor Nextflow at scale |
| **Galaxy** | All three + on-prem | Galaxy XML | GUI-driven, teaching-heavy |

Right for: production cohorts, audit-required clinical work, cross-institute collaborations. They handle IAM, billing per project, audit logs, and the regulatory bits at the cost of platform lock-in.

## Spot / preemptible economics

Cloud VMs come in two flavours: on-demand (full price, guaranteed) and spot / preemptible (~70-90% discount, can be reclaimed with seconds of warning).

Decision rule:

- **Embarrassingly parallel, idempotent steps** (per-sample alignment, per-sample variant calling) → spot. The pipeline retries the lost job and the cost saving is enormous.
- **Joint, long-running, stateful steps** (joint genotyping across 100k samples, cohort PCA) → on-demand. Losing the job at hour 18 is more expensive than the spot discount.

In Nextflow, spot is a config flag per process:

```groovy
process {
    queue = 'standard-spot'
    withLabel: 'gpu' {
        queue = 'gpu-on-demand'
    }
    withLabel: 'joint' {
        queue = 'standard-on-demand'
    }
}
```

## Identity, access, and HIPAA

Clinical genomics data carries personally identifiable health information. Three things you must do:

1. **Use HIPAA-eligible services.** AWS, GCP, and Azure all publish lists of which services are covered under their Business Associate Agreement (BAA). EC2 is HIPAA-eligible; SageMaker Studio Lab is not. Read the list before designing.
2. **Encrypt at rest and in transit.** Object-storage encryption is on by default on all three clouds; double-check with `aws s3api get-bucket-encryption`. TLS in transit is the default for inter-service traffic.
3. **IAM least-privilege.** A pipeline that "runs as the lab's master account" is a breach waiting to happen. Per-pipeline IAM roles with read-only / write-to-specific-bucket / no-delete policies are the standard. Use IAM access analyser to audit.

For sequencing-platform-specific patterns (NIH-recognised cloud platforms, dbGaP-compliant configurations), see the [NIH STRIDES](https://datascience.nih.gov/strides) and the NIH Cloud Lab.

## Cost — the unsexy decisions that matter most

The single number to track is **cost per processed sample**. A pipeline that costs $5/sample at N=100 may cost $50/sample at N=100,000 if the joint-genotyping step does not scale.

Cost-control habits:

- **Tag everything.** AWS Cost Explorer / GCP Billing / Azure Cost Management can attribute spend by tag. Tag VMs, buckets, and pipeline runs with `project=`, `pipeline=`, `user=`.
- **Set budgets and alerts.** A $10k weekly budget alert at 50% / 75% / 90% catches runaway training jobs and forgotten dev clusters.
- **Lifecycle storage.** Raw FASTQs you re-process once a year belong in Glacier / Coldline / Archive. Hot storage of 1 PB you never touch is hundreds of dollars per month per PB.
- **Egress audits.** A weekly report of egress > $X/day catches accidental "rclone copy s3:// /home/" that drains the budget at $0.09/GB.

## Choosing between on-prem HPC and cloud

| Factor | On-prem HPC | Cloud |
|---|---|---|
| Capital cost | High up-front | Zero |
| Marginal cost per run | ~Zero | Per-run |
| Elasticity | Limited (queue) | Effectively infinite |
| Audit / compliance | Institute's existing controls | Cloud-platform controls + your IAM |
| Data gravity | Local FS, no egress | Egress is real money |
| Network FS performance | Often excellent | Excellent if you stay in-region |
| Reproducibility | High | High |
| When to pick | Steady-state cohort processing in an institute with existing HPC | Variable demand, cross-institute collaboration, datasets already in the cloud |

Many groups run hybrid: routine processing on-prem, burst capacity in the cloud, archival to cold cloud storage. The Nextflow / Snakemake configs change but the pipeline code does not.

## References

[^terra]: Birger C, Hanna M, Salinas E, et al. FireCloud, a scalable cloud-based platform for collaborative genome analysis. *bioRxiv*. 2017. [doi:10.1101/209494](https://doi.org/10.1101/209494)
[^dnanexus]: DNAnexus platform documentation. [https://documentation.dnanexus.com/](https://documentation.dnanexus.com/)
[^aws_omics]: AWS HealthOmics. [https://aws.amazon.com/healthomics/](https://aws.amazon.com/healthomics/)
[^tower]: Seqera Platform. [https://docs.seqera.io/platform](https://docs.seqera.io/platform)

1. **All of Us Research Program Investigators.** The "All of Us" Research Program. *N Engl J Med.* 2019;381:668-676. [doi:10.1056/NEJMsr1809937](https://doi.org/10.1056/NEJMsr1809937)
2. **Bycroft C, Freeman C, Petkova D, et al.** The UK Biobank resource with deep phenotyping and genomic data. *Nature*. 2018;562:203-209. [doi:10.1038/s41586-018-0579-z](https://doi.org/10.1038/s41586-018-0579-z)
3. **National Institutes of Health.** STRIDES Initiative. [https://datascience.nih.gov/strides](https://datascience.nih.gov/strides)

## Where to next

[GPUs for omics](gpus.md) — when the workload is GPU-bound and the cloud is the easiest way to get an H100.
