# The pipeline mental model

> DAGs, idempotency, content-addressable caching, manifests, versioned data. The abstractions every workflow engine implements — and which you are now responsible for using.

A pipeline is not a script. It is a *contract* between inputs, code, and outputs. The contract is enforced by four properties that every modern workflow engine supports and every senior engineer reaches for by reflex.

## 2.1 The DAG

Internalise the DAG and the tool becomes syntax. A bioinformatics DAG for a single sample looks roughly like this:

```mermaid
flowchart LR
    fq[FASTQ R1/R2] --> qc[FastQC / MultiQC]
    fq --> trim[fastp / trim_galore]
    trim --> aln[BWA-MEM2 / minimap2]
    aln --> dup[MarkDuplicates]
    dup --> bqsr[BQSR]
    bqsr --> hc[HaplotypeCaller / DeepVariant]
    hc --> gvcf[per-sample GVCF]
    gvcf --> joint[GLnexus / GenomicsDBImport]
    joint --> cohortvcf[cohort VCF]
    cohortvcf --> ann[VEP / SnpEff]
    ann --> final[annotated VCF + manifest]
```

- **Nodes** are tasks (often containers).
- **Edges** are file or channel dependencies.
- **Acyclic** means: no task depends on itself, directly or transitively.
- **Independence** is implicit: any two nodes without a path between them can run in parallel — across samples, across chromosomes, across whatever the scheduler can fan out.

Once you have a DAG, the scheduler gets four things for free: ordering, parallelism, caching, and blast-radius computation. Workflow languages exist almost entirely to give you a comfortable way to declare this graph.

## 2.2 Idempotency

**Idempotent** = running the same step twice yields the same outputs, with no side effects, and no duplication.

In genomics, idempotency is the difference between a pipeline you can re-run after a node crash and one you cannot. The textbook idempotency guard, by hand:

```bash
out=results/${sample}/${sample}.recal.bam
if [[ -s "${out}" && -s "${out}.bai" ]]; then
    echo "BAM exists; skipping recalibration"
    exit 0
fi
```

The same idea, declared once, in Nextflow:

```groovy
process BQSR {
    publishDir "results/${meta.id}", mode: 'copy'
    input:  tuple val(meta), path(bam), path(bai), path(known)
    output: tuple val(meta), path("${meta.id}.recal.bam"), path("${meta.id}.recal.bam.bai")
    script: """ gatk BaseRecalibrator … && gatk ApplyBQSR … """
}
```

Nextflow's work directory is content-addressed; if the inputs and the script hash match, the process is skipped on `-resume`. You did not write a guard. You declared a contract.

The most common failure mode in research code is *partial* idempotency: the BAM is regenerated but the index is not, or vice versa. Always emit *all* outputs of a step as a single atomic unit — temporary names + final rename, or `publishDir` after success. Half-written outputs are worse than missing ones.

## 2.3 Content-addressable caching

**Content-addressable** means: an output is named by a hash of (script + inputs + parameters + container digest). Same hash → same output. Different anything → recompute.

- **Nextflow** stores each task in `work/<hash>/`. `nextflow run … -resume` walks the graph and reuses any task whose hash already exists. A typical user lives on `-resume` — the only reason to re-run from scratch is to invalidate.
- **Snakemake** computes a similar hash and tracks it via `--rerun-triggers code,input,params,software-env`. `snakemake --rerun-incomplete` finishes partially completed jobs.
- **WDL / Cromwell** call this **call caching** and require a configured backend (a SQLite or MySQL database tracking call inputs and outputs).

The benefit cascade is the actual reason this matters:

> **resumability** → **fast iteration** → **reproducibility** → **provenance** → **audit**

Each step depends on the one before it. A pipeline that cannot resume cannot iterate cheaply, which means you stop re-running it the moment it passes once, which means you cannot reproduce it on demand, which means there is no audit. The cache is not an optimisation; it is the substrate of every property above it.

## 2.4 Channels, promises, and laziness

Nextflow's distinctive abstraction is the **channel** — a queue of typed tuples that flows between processes. It is a *promise*-style API: you describe the wiring, the engine schedules the execution.

```groovy
workflow {
    samplesheet = Channel.fromPath('samplesheet.csv')
        .splitCsv(header: true)
        .map { row -> tuple([id: row.sample], file(row.fastq_1), file(row.fastq_2)) }

    fastqc(samplesheet)
    aligned = BWA_MEM(samplesheet, params.bwa_index)
    dedup   = MARKDUP(aligned.bam)
    bqsr    = BQSR(dedup.bam, params.known_sites)
    gvcf    = HAPLOTYPECALLER(bqsr.bam, params.intervals)

    joint   = GLNEXUS(gvcf.gvcf.collect())
    VEP(joint.vcf)
}
```

The execution order is *implicit* — wherever a process receives a channel from another, the engine wires the dependency and schedules accordingly. Snakemake reaches the same place via filename wildcards (`{sample}` is matched across rules). The mental model is identical; the syntax differs.

## 2.5 Manifests — the audit you didn't know you needed

Every output bundle should be accompanied by a `manifest.json` describing:

- the **pipeline name and version** (`nf-core/sarek 3.4.0` or a git SHA),
- the **container digest per process**,
- the **input checksums** (SHA-256 of every FASTQ),
- the **reference genome accession + checksum** (GRCh38p14, T2T-CHM13, etc.),
- the **parameter file** (verbatim or its hash),
- the **runtime metadata** (start, end, wall-clock, peak memory, exit code),
- the **engine version** (`nextflow --version`, `snakemake --version`),
- the **operator** (user, host, cluster).

A skeleton:

```json
{
  "pipeline":   "nf-core/sarek",
  "version":    "3.4.0",
  "git_sha":    "f49a3b1c8d…",
  "engine":     "nextflow 24.04.4",
  "started":    "2026-06-16T18:42:11Z",
  "finished":   "2026-06-16T22:19:43Z",
  "operator":   "phindagiji@bluehive",
  "reference":  {
    "build":  "GRCh38.p14",
    "fasta":  "GCA_000001405.29",
    "sha256": "f7c64e1c…"
  },
  "params":     { "tools": ["strelka", "mutect2"], "joint_germline": true },
  "inputs": [
    { "id": "SUB_001", "r1_sha256": "8b1a…", "r2_sha256": "27ef…" }
  ],
  "containers": {
    "BWA_MEM2":  "quay.io/biocontainers/bwa-mem2@sha256:9a7e…",
    "DEEPVARIANT": "google/deepvariant@sha256:c0aa…"
  },
  "exit_code":  0
}
```

If you cannot regenerate this file from a finished run, the run is not auditable, and "auditable" is the difference between a finding you can publish and one you cannot.

Nextflow can emit most of this via `nextflow log -f script,workdir,name,status,exit,duration,realtime,vmem` plus a `versions.yml` per process; nf-core pipelines bundle a `pipeline_info/` directory by convention. WDL writes `outputs.json` plus call metadata in Cromwell. Snakemake users typically write a thin Python helper that walks the DAG and emits the JSON.

## 2.6 The benefit cascade — worked example

A clinical lab calls variants from 4000 exomes a week. A storage node dies at 03:00, kills 600 tasks, and Slurm flags them `NODE_FAIL`.

- Without caching: re-run from scratch → 4000 × 6 h = 24,000 CPU-hours wasted; samplesheet edited; lab pages everyone.
- With caching: `nextflow run … -resume` → the 3400 completed samples are skipped; the 600 NODE_FAILed samples retry on a different node; the run finishes 4 h later. The on-call engineer files a one-line ticket and goes back to sleep.

The cache earned the team a night of sleep, a week of throughput, and an SLO. That is what content-addressable caching buys.

## 2.7 Data versioning

Code is in git. Data needs its own version control because data is too large for git but has the same need to pin a specific snapshot for reproducibility.

| Tool | Model | Use it for |
| --- | --- | --- |
| **DataLad** [^halchenko2021] | git-annex + git; recursive datasets | Multi-cohort imaging / genomics datasets, BIDS-style trees |
| **dvc** | git + cloud-backed object store | ML projects with training datasets |
| **git-annex** | git with externalised blob storage | Low-level building block under DataLad |
| **lakeFS** | git semantics on S3 | Large team lakehouses with branching |
| **Pachyderm** | data-driven DAG with version history | Pipeline + data co-versioning at scale |

DataLad is the standard in academic genomics because it composes with the rest of the BIDS / OpenNeuro / NeuroVault stack. dvc is the standard for ML-shaped projects. Pick one per project; do not mix.

A DataLad sketch:

```bash
datalad create -c text2git cohort-2026
cd cohort-2026
datalad clone https://github.com/example/raw-fastqs raw
datalad run -m "Align cohort with sarek 3.4.0" \
    -i raw/ -o derivatives/ \
    "nextflow run nf-core/sarek -r 3.4.0 -profile slurm,singularity \
       --input samplesheet.csv --outdir derivatives/"
datalad save -m "Aligned cohort, sarek 3.4.0"
datalad push --to s3-mirror
```

Every command is recorded; every input subdataset is pinned by commit; the result is a directed graph of (input, code, output, container) triples that you can re-execute years later.

## 2.8 The lakehouse pattern for genomics

The Databricks-style "medallion" architecture maps cleanly onto multi-cohort genomics:

```mermaid
flowchart LR
    subgraph Bronze["Bronze - raw"]
        B1[FASTQ in S3 / GCS]
        B2[Raw BAM / CRAM]
        B3[Per-sample GVCFs]
    end
    subgraph Silver["Silver - cleaned"]
        S1[Cohort joint-genotyped VCF / VDS]
        S2[Variant tables in Parquet]
        S3[Sample manifests in Parquet]
        S4[QC metrics in Parquet]
    end
    subgraph Gold["Gold - analysis-ready"]
        G1[Variant + gene annotation tables]
        G2[Cohort-level summaries]
        G3[Phenotype-joined feature matrices]
    end
    Bronze --> Silver --> Gold
```

- **Bronze** is the immutable raw substrate. Never rewritten; only appended.
- **Silver** is the cleaned, joint-genotyped, QC-gated form. Pruned for cost; recreatable from bronze + code.
- **Gold** is the analysis-ready denormalised form fed to dashboards, GWAS engines, or downstream ML.

The discipline is: never let a downstream analysis read directly from bronze, and never let an exploratory notebook rewrite silver in place. Both are signs the layering has collapsed.

## 2.9 Research pipeline → clinical pipeline

The same DAG matures through three rough stages:

| Stage | "Research" | "Production" | "Clinical-grade" |
| --- | --- | --- | --- |
| Container pinning | tags | digests | digests + CVE-scanned base images |
| Input validation | trust | schema-validated samplesheet | schema + LIMS handshake + PHI scrub |
| Caching | manual | `-resume` | `-resume` + immutable provenance store |
| Manifest | absent | `manifest.json` per output | per-output + per-batch + per-release |
| QC gates | "look at MultiQC" | failed-sample auto-flagging | hard SLO; failed samples block release |
| Re-run policy | "delete and redo" | targeted re-run with manifest diff | full audit trail of every re-run |
| Lifetime | months | years | decade(s); regulated re-validation |

The cost of the matrix grows roughly 10× per column, and so does the value. Most published omics pipelines live in the first column; most clinical pipelines need the third. The middle column is where most people will spend their careers.

## 2.10 The seven habits

1. **Re-run with `-resume` always.** Force-restart is the exception, not the default.
2. **Pin container digests, not tags.** Tags are mutable; digests are not.
3. **Emit a `versions.yml` per process.** nf-core does this for free; do it everywhere else.
4. **Validate the samplesheet at startup.** A bad CSV that surfaces 10 hours in cost real money.
5. **One atomic write per task.** Stage to `${task.workDir}/.tmp/`, rename on success.
6. **Write the manifest before the pipeline exits.** No manifest, no provenance.
7. **Treat raw inputs as read-only.** Bronze never gets mutated.

## References

1. Di Tommaso, P. et al. (2017). *Nextflow enables reproducible computational workflows*. Nature Biotechnology 35, 316–319. <https://doi.org/10.1038/nbt.3820>
2. Köster, J. & Rahmann, S. (2012). *Snakemake — a scalable bioinformatics workflow engine*. Bioinformatics 28(19), 2520–2522. <https://doi.org/10.1093/bioinformatics/bts480>
3. Halchenko, Y. O. et al. (2021). *DataLad: distributed system for joint management of code, data, and their relationship*. Journal of Open Source Software 6(63), 3262. <https://doi.org/10.21105/joss.03262> [^halchenko2021]
4. Goecks, J., Nekrutenko, A. & Taylor, J. (2010). *Galaxy: a comprehensive approach for supporting accessible, reproducible, and transparent computational research in the life sciences*. Genome Biology 11, R86. <https://doi.org/10.1186/gb-2010-11-8-r86>
5. Wilkinson, M. D. et al. (2016). *The FAIR Guiding Principles for scientific data management and stewardship*. Scientific Data 3, 160018. <https://doi.org/10.1038/sdata.2016.18>

[^halchenko2021]: DataLad reference.

## Where to next

[Storage formats](storage.md) — Parquet, Zarr, AnnData, Hail VDS, and the cost / performance maths behind each.
