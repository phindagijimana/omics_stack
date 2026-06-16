# HPC and Slurm

> The cluster scheduler that runs most academic genomics. Job arrays, GRES, dependency chains, and the move from "submit-and-pray" to pipeline-orchestrated runs.

Most academic and many clinical genomics groups still run on on-prem HPC. The scheduler is almost always **Slurm**. This chapter is the working-engineer's pocket guide.

## Slurm in one diagram

```mermaid
flowchart LR
    USER[User shell] -->|sbatch myjob.sh| CTRL[slurmctld]
    CTRL --> Q[Queue]
    Q --> N1[Node 1]
    Q --> N2[Node 2]
    Q --> NN[Node N]
    N1 -->|sacct| LOG[Accounting]
    style USER fill:#fff,stroke:#888
    style LOG fill:#e0fff0,stroke:#444
```

You write a *batch script* with `#SBATCH` resource directives, `sbatch` it, and the controller (`slurmctld`) finds a node, runs your script, and logs the result. Everything else is detail.

## The five commands you need

```bash
sbatch myjob.sh             # submit a batch script
squeue -u $USER             # what's running for me
scancel JOBID               # cancel
sacct -j JOBID --format=    # post-mortem (CPU, RAM, exit code)
sinfo                       # cluster state
```

If a `sacct` report shows `OUT_OF_MEMORY` or `TIMEOUT`, that is the entire diagnostic. Resubmit with a larger `--mem` or longer `--time`.

## A minimal batch script

```bash
#!/bin/bash
#SBATCH --job-name=align
#SBATCH --partition=standard
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=04:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err

set -euo pipefail
module load samtools/1.20 bwa-mem2/2.2.1

REF=/refs/GRCh38/genome.fa
SAMPLE=$1

bwa-mem2 mem -t ${SLURM_CPUS_PER_TASK} \
    -R "@RG\tID:${SAMPLE}\tSM:${SAMPLE}\tLB:lib1\tPL:ILLUMINA" \
    "$REF" "fastq/${SAMPLE}_R1.fastq.gz" "fastq/${SAMPLE}_R2.fastq.gz" \
  | samtools sort -@ ${SLURM_CPUS_PER_TASK} -o "bam/${SAMPLE}.bam" -
samtools index "bam/${SAMPLE}.bam"
```

Two important habits:

- `set -euo pipefail` — bash will exit on errors, undefined vars, or any failing command in a pipe. Without it, an aligner that crashes mid-pipe will *silently* produce a truncated BAM.
- `module load` — pin the version. `module load samtools` (no version) loads whatever the default is *today*; running the same script tomorrow can get a different version.

## Job arrays — the fan-out workhorse

Cohort pipelines run the same script over thousands of samples. The right primitive is a **job array**:

```bash
#!/bin/bash
#SBATCH --array=1-1024%50          # 1024 jobs, max 50 concurrent
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=04:00:00

SAMPLE=$(sed -n "${SLURM_ARRAY_TASK_ID}p" samples.txt)
./align_one.sh "$SAMPLE"
```

The `%50` throttle is the kindest thing you can do for shared file systems — saturating the storage will hurt every other user too.

## GPU jobs (GRES)

```bash
#SBATCH --partition=gpu
#SBATCH --gres=gpu:a100:1
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
```

Nvidia Parabricks, DeepVariant in GPU mode, AlphaFold-3, scVI fine-tuning, single-cell foundation models — all live here. See [GPUs for omics](gpus.md) for which workloads actually win on the GPU.

Inside the job, the GPU is exposed as `CUDA_VISIBLE_DEVICES`. PyTorch / JAX pick it up automatically.

## Dependency chains

A typical cohort pipeline runs in stages: per-sample alignment → per-sample variant calling → joint genotyping → annotation. Slurm dependencies wire these together:

```bash
JOB_ALIGN=$(sbatch --parsable align.sh)
JOB_CALL=$(sbatch --parsable --dependency=afterok:$JOB_ALIGN call.sh)
JOB_JOINT=$(sbatch --parsable --dependency=afterok:$JOB_CALL joint.sh)
sbatch --dependency=afterok:$JOB_JOINT annotate.sh
```

For anything beyond ~3 stages, **don't hand-wire dependencies** — use Nextflow or Snakemake (see [Workflow languages](../data-engineering/workflows.md)). The scheduler is fine; the human bookkeeping is what breaks.

## Storage tiers

Every HPC has a tier hierarchy, named differently per institute. The pattern:

| Tier | Speed | Persistence | Typical use |
|---|---|---|---|
| `/scratch` (node-local SSD) | Very fast | Wiped at job end | Intermediate BAMs, sorts |
| `/scratch` (cluster-wide) | Fast | Days–weeks | Per-run intermediates |
| `/project` or `/data` (network FS) | Slower | Indefinite | Raw FASTQs, finalised VCFs |
| `/archive` or tape | Slow | Years | Cold storage, audit |

Two habits worth ingraining:

1. **Stage to scratch.** Copy a sample's inputs to node-local scratch at job start; run there; copy results back at job end. Network FS saturated by 1,000 concurrent `samtools sort` is the single most common HPC failure mode.
2. **Project storage is not backup.** Most network FS has no off-site replica. Anything you can't reproduce belongs in archive *and* in the project repo.

## Fair-share and partitions

Slurm's job-priority calculation combines wait time, partition priority, and your account's recent usage (the **fair-share** factor). You can't game it, but you can avoid wasting your share:

- **Right-size requests.** Asking for `--mem=256G` for a job that needs 32G charges you for 256G of wall-clock × cores. After a week of that, your priority is at the back of the queue.
- **Use the right partition.** A 30-second job in the multi-day queue is wasteful; a 3-day job in the 4-hour queue gets killed.

## Nextflow / Snakemake on Slurm

For anything beyond a one-off, write the pipeline once and let it submit jobs for you:

```groovy
// nextflow.config — Slurm executor
process {
    executor = 'slurm'
    queue    = 'standard'
    cpus     = 8
    memory   = '32 GB'
    time     = '4h'
    clusterOptions = '--account=lab_funds'

    withLabel: 'gpu' {
        queue = 'gpu'
        clusterOptions = '--gres=gpu:a100:1'
    }
}
```

```bash
nextflow run nf-core/sarek -profile slurm,singularity --input samples.csv
```

Nextflow's `-resume` reads the cache and only re-runs failed jobs. Hand-wired `sbatch` chains cannot do that. The maintenance saving on a 1,000-sample cohort is roughly the cost of a postdoc per year. See [Workflow languages](../data-engineering/workflows.md).

## Containers on HPC — Apptainer, not Docker

HPC sysadmins almost universally forbid Docker (the daemon needs root). The substitute is **Apptainer** (the SingularityCE fork; was Singularity):

```bash
apptainer pull docker://broadinstitute/gatk:4.5.0.0
apptainer exec --bind /scratch:/scratch \
    gatk_4.5.0.0.sif gatk HaplotypeCaller \
    -R /scratch/ref/GRCh38.fa -I /scratch/sample.bam -O /scratch/out.vcf.gz
```

Apptainer reads Docker images natively — no rebuild needed. See [Containers](containers.md) for the deeper treatment.

## Common failure modes

- **`OUT_OF_MEMORY` mid-job.** Slurm's OOM-killer is unforgiving. Add a 1.5× safety margin to the empirical memory ceiling.
- **`TIMEOUT` on a 99% complete job.** Job arrays make the cost of an over-tight `--time` enormous. Always pad.
- **Silent file-system hang.** A network FS stall makes every job in the array slow, then time out. Stage to node-local scratch.
- **`Permission denied` writing to project storage.** ACLs on shared HPC are a science. Test write access in a dummy job before submitting a 10,000-job array.
- **Quota exhaustion.** `df -h /project/$USER` regularly. A genomics run that fills the quota at hour 12 leaves a half-written BAM that downstream tools may happily index.

## References

1. **Yoo AB, Jette MA, Grondona M.** SLURM: Simple Linux Utility for Resource Management. *JSSPP*. 2003. [doi:10.1007/10968987_3](https://doi.org/10.1007/10968987_3)
2. **Di Tommaso P, Chatzou M, Floden EW, et al.** Nextflow enables reproducible computational workflows. *Nat Biotechnol.* 2017;35:316-319. [doi:10.1038/nbt.3820](https://doi.org/10.1038/nbt.3820)
3. **Kurtzer GM, Sochat V, Bauer MW.** Singularity: scientific containers for mobility of compute. *PLoS One.* 2017;12:e0177459. [doi:10.1371/journal.pone.0177459](https://doi.org/10.1371/journal.pone.0177459)

## Where to next

[Cloud (AWS, GCP, Azure, Terra)](cloud.md) — when the cluster fills up, when the data lives in S3, or when an institute won't host clinical data on-prem.
