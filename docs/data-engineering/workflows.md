# Workflow languages

> Nextflow, Snakemake, WDL, Galaxy, CWL, Make. Pick one on purpose, not on inheritance.

A workflow language is a domain-specific layer on top of a DAG engine ([next chapter](pipelines.md)) that lets you describe *what* you want computed, declaratively, and hand the *when*, *where*, and *how* to a scheduler. Every choice in this chapter trades off the same five axes: expressiveness, portability, community, debuggability, and the cost of getting the first thing running. There is no universal best — but in 2026, for any pipeline that will be shared, audited, or run at scale, the modern default is **Nextflow DSL2 + nf-core**.

## 1.1 The five (and a half) options

| Tool | DSL | Year | Strengths | Weaknesses | Use it when |
| --- | --- | --- | --- | --- | --- |
| **Nextflow / nf-core** | Groovy-ish DSL2 | 2013 | Container-native; profile-swappable executors; huge bioinformatics community; nf-core curates best-practice pipelines | Groovy idioms; steep first day | Production / cohort / clinical work |
| **Snakemake** | Python | 2012 | Pure Python; cleanest local UX; great for one-author projects | Cluster execution is fiddlier; container story improved but uneven | Solo or small-team research |
| **WDL + Cromwell / miniwdl** | WDL | 2012 | Native on Terra, DNAnexus, AnVIL; clear typed inputs; runs on AWS HealthOmics | More verbose; ecosystem narrower outside Broad-flavoured stacks | Anything that has to run on Terra |
| **Galaxy** | GUI / XML | 2005 | No coding required; great pedagogy; provenance baked in | Hard to version; awkward for thousands of samples | Teaching, click-driven exploratory work |
| **CWL** | YAML / JSON | 2014 | Vendor-neutral standard; interchange format between engines | Verbose; few people write it by hand any more | As an *interchange* target, not the primary authoring language |
| **Make / Just** | Make | 1976 / 2016 | Already installed; immediate | No retries, no caching beyond timestamps, no containers | Tiny pipelines, one author, one machine |

That table is opinionated. Defend any choice in those columns and you will sound like someone who has shipped, rather than someone who picked the first tutorial they read.

## 1.2 The Nextflow + nf-core argument

Nextflow won the bioinformatics workflow war not because the language is elegant — it isn't, particularly — but because the project solved four problems at once:

- **Container-native.** Every process can declare a Docker / Apptainer / Conda / Wave container. Switching between them is a config edit, not a rewrite.
- **Profile-swappable executors.** The same pipeline runs on `-profile local`, `-profile slurm`, `-profile awsbatch`, `-profile google`, `-profile azurebatch`, `-profile kubernetes`. The pipeline code does not know about the substrate.
- **Resumable by default.** Content-addressable caching via `-resume` (see [pipelines.md](pipelines.md)). Failed runs pick up where they left off.
- **nf-core** [^ewels2020] — a community of ~80 production pipelines (sarek, rnaseq, ampliseq, fetchngs, scrnaseq, methylseq, atacseq, viralrecon, taxprofiler, hgtseq, raredisease, smrnaseq, …), curated to a shared template with mandatory CI, container pinning, versioned releases, and parameter schemas.

The promise is concrete: a single command swaps the entire substrate.

```bash
# Local, with conda
nextflow run nf-core/sarek -profile test,conda --outdir results

# University SLURM with Apptainer
nextflow run nf-core/sarek -r 3.4.0 \
    -profile slurm,singularity \
    --input samplesheet.csv \
    --outdir s3://my-bucket/sarek-run-2026-06-16/ \
    --tools strelka,mutect2,manta \
    --genome GATK.GRCh38

# AWS Batch
nextflow run nf-core/sarek -r 3.4.0 \
    -profile awsbatch,docker \
    --awsregion us-east-1 \
    --awsqueue arn:aws:batch:... \
    --input s3://my-bucket/samplesheet.csv \
    --outdir s3://my-bucket/sarek-run-2026-06-16/
```

The pipeline code is identical. Only the profile changes. That is the value proposition; everything else is detail.

## 1.3 A tiny Nextflow process

The Nextflow [^ditommaso2017] DSL2 unit is a `process` with typed `input` / `output` channels:

```groovy
process BWA_MEM {
    tag       "${meta.id}"
    label     'process_high'
    container 'quay.io/biocontainers/bwa-mem2:2.2.1--he513fc3_5'

    input:
    tuple val(meta), path(reads)
    path  index

    output:
    tuple val(meta), path("${meta.id}.bam"), emit: bam
    path  "versions.yml",                    emit: versions

    script:
    """
    bwa-mem2 mem -t ${task.cpus} -R "@RG\\tID:${meta.id}\\tSM:${meta.id}\\tPL:ILLUMINA" \\
        ${index}/genome ${reads[0]} ${reads[1]} \\
        | samtools sort -@ ${task.cpus} -o ${meta.id}.bam -
    samtools index ${meta.id}.bam

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bwa-mem2: \$(bwa-mem2 version 2>&1 | tail -n1)
        samtools: \$(samtools --version | head -n1 | sed 's/samtools //')
    END_VERSIONS
    """
}
```

Three things to notice:

- **One container per process.** No global "pipeline image". Each tool gets its own pinned container, usually from BioContainers ([Containers](../computing/containers.md)).
- **Emit versions.** Every nf-core process drops a `versions.yml`. They get merged into a per-run software manifest. This is half of the provenance story for free.
- **Resources declared by label.** `process_high` is mapped in `conf/base.config` to e.g. `{ cpus = 16; memory = 96.GB; time = 24.h }`. Right-sizing is centralised.

## 1.4 A tiny Snakemake rule

Snakemake [^koster2012] expresses the same shape in Python:

```python
rule bwa_mem:
    input:
        r1 = "fastq/{sample}_R1.fastq.gz",
        r2 = "fastq/{sample}_R2.fastq.gz",
        idx = "ref/genome.bwt.2bit.64",
    output:
        bam = "bam/{sample}.bam",
        bai = "bam/{sample}.bam.bai",
    log:
        "logs/bwa/{sample}.log"
    threads: 16
    resources:
        mem_mb = 96000,
        runtime = "24h",
    container:
        "docker://quay.io/biocontainers/bwa-mem2:2.2.1--he513fc3_5"
    shell:
        """
        bwa-mem2 mem -t {threads} \\
          -R "@RG\\tID:{wildcards.sample}\\tSM:{wildcards.sample}\\tPL:ILLUMINA" \\
          ref/genome {input.r1} {input.r2} 2> {log} \\
          | samtools sort -@ {threads} -o {output.bam} -
        samtools index {output.bam}
        """
```

Snakemake's pitch is "if you write Python, you can write a workflow". For a single author with a small DAG and a local cluster, it is the lowest-friction option. The first time you need to push the same pipeline to AWS Batch *and* a SLURM cluster *and* a colleague's Kubernetes, the Nextflow profile model starts to look attractive.

## 1.5 A tiny WDL task

WDL + Cromwell [^voss2017] / miniwdl is the Broad ecosystem's choice; Terra, AnVIL, and AWS HealthOmics consume it natively.

```wdl
version 1.0

task BwaMem {
  input {
    String sample_id
    File   read1
    File   read2
    File   ref_index_tarball
    Int    cpu = 16
    String mem = "96G"
  }

  command <<<
    set -euo pipefail
    mkdir ref && tar xf ~{ref_index_tarball} -C ref
    bwa-mem2 mem -t ~{cpu} \
      -R "@RG\tID:~{sample_id}\tSM:~{sample_id}\tPL:ILLUMINA" \
      ref/genome ~{read1} ~{read2} \
      | samtools sort -@ ~{cpu} -o ~{sample_id}.bam -
    samtools index ~{sample_id}.bam
  >>>

  output {
    File bam = "~{sample_id}.bam"
    File bai = "~{sample_id}.bam.bai"
  }

  runtime {
    docker: "quay.io/biocontainers/bwa-mem2:2.2.1--he513fc3_5"
    cpu: cpu
    memory: mem
  }
}
```

The same idea, more typed, more verbose. Pick WDL when the substrate demands it (Terra/AnVIL/HealthOmics) — not because the syntax appealed to you.

## 1.6 The DAG underneath

All five tools above compile to the same shape: a directed acyclic graph of tasks linked by file or channel dependencies.

```mermaid
flowchart LR
    A[FASTQ R1/R2] --> B[FASTQC]
    A --> C[BWA-MEM2]
    C --> D[MarkDuplicates]
    D --> E[BQSR]
    E --> F[DeepVariant or HaplotypeCaller]
    F --> G[GVCF]
    G --> H[GLnexus / GenomicsDBImport joint genotyping]
    H --> I[Cohort VCF]
    I --> J[VEP / SnpEff annotation]
    J --> K[Filtered, annotated VCF]
    D --> L[Manta / DELLY SV calling]
    L --> M[SV VCF]
```

If you cannot draw your pipeline this way on a whiteboard, no workflow language will save you. The [next chapter](pipelines.md) is dedicated to this mental model.

## 1.7 When *not* to use a workflow language

The cost of a workflow tool is non-zero: a DSL to learn, a runner to install, a config schema to satisfy, and a layer of indirection between your shell and the data. Skip it when:

- **The pipeline has one or two steps and one author.** A 20-line `Makefile` is honest. So is a single Python script with `argparse`.
- **You are exploring.** Jupyter / Quarto is the right tool for "what does this dataset even look like".
- **It is a one-off rescue.** The script that recovers a corrupted run is not infrastructure; it is plumbing.
- **You are prototyping a method.** Get the math right first; productionise after.

The point at which you should *adopt* a workflow tool: when (a) more than one person runs the pipeline, (b) more than ten samples flow through it, or (c) it will run unattended on a schedule. Any one of those triggers it.

## 1.8 The reproducibility argument

Container pinning per module (Nextflow) or per rule (Snakemake) is what makes the pipeline reproducible in 2030. Combined with:

- A **pipeline version** (`-r 3.4.0` for nf-core; a git SHA otherwise).
- A **container digest** per process (`@sha256:…`, not a tag).
- A **reference build** with checksum (GRCh38 vs T2T-CHM13 vs custom).
- A **parameter file** (`params.yaml` / `nextflow.config`) committed alongside the code.

…the result satisfies the FAIR-genomics standard ([Computing → Reproducibility](../computing/reproducibility.md)). nf-core enforces all four by template; everyone else has to add them by hand.

## 1.9 Galaxy, CWL, Make — short notes

- **Galaxy.** Great for teaching, especially for biologists who do not write code. The provenance model (every analysis step recorded in a history) is genuinely innovative. Versioning a Galaxy workflow as code is awkward; running 10⁵ samples through it is awkwarder. Use it for outreach and teaching; do not stake a clinical pipeline on it.
- **CWL.** A vendor-neutral spec. Many engines (Toil, Arvados, cwltool, Cromwell) speak it. In practice, almost no one authors CWL by hand any more — they author Nextflow or WDL and use CWL as an *interchange* format if a downstream system requires it.
- **Make.** Still the right tool for "build me three files from these two with these commands". Knows nothing about containers, retries, clusters, or caching beyond mtime. Use it for the parts of your build that genuinely *are* Make-shaped.

## 1.10 The "production" checklist

For any pipeline you intend to call production:

- [ ] DSL2 Nextflow or current Snakemake or WDL 1.1+ — not the legacy variant.
- [ ] One container per process, pinned by digest.
- [ ] A `samplesheet.csv` schema validated at startup (nf-core's `nf-validation` plugin, Snakemake's `validate(samples, schema)`, WDL's typed inputs).
- [ ] A profile per substrate (`local`, `slurm`, `awsbatch`, `gcp`, …).
- [ ] CI that runs a minimal test profile end-to-end on every PR.
- [ ] A `manifest.json` per output bundle (see [pipelines.md](pipelines.md)).
- [ ] A `README.md` with the exact command to reproduce.

If you tick all seven, the pipeline is shippable.

## References

1. Di Tommaso, P. et al. (2017). *Nextflow enables reproducible computational workflows*. Nature Biotechnology 35, 316–319. <https://doi.org/10.1038/nbt.3820> [^ditommaso2017]
2. Köster, J. & Rahmann, S. (2012). *Snakemake — a scalable bioinformatics workflow engine*. Bioinformatics 28(19), 2520–2522. <https://doi.org/10.1093/bioinformatics/bts480> [^koster2012]
3. Ewels, P. A. et al. (2020). *The nf-core framework for community-curated bioinformatics pipelines*. Nature Biotechnology 38, 276–278. <https://doi.org/10.1038/s41587-020-0439-x> [^ewels2020]
4. Voss, K., Gentry, J. & Van der Auwera, G. (2017). *Full-stack genomics pipelining with GATK4 + WDL + Cromwell*. F1000Research 6:1379. <https://doi.org/10.7490/f1000research.1114631.1> [^voss2017]
5. Amstutz, P. et al. (2016). *Common Workflow Language, v1.0*. <https://doi.org/10.6084/m9.figshare.3115156.v2>
6. Afgan, E. et al. (2018). *The Galaxy platform for accessible, reproducible and collaborative biomedical analyses: 2018 update*. Nucleic Acids Research 46(W1), W537–W544. <https://doi.org/10.1093/nar/gky379>

[^ditommaso2017]: Nextflow original paper.
[^koster2012]: Snakemake original paper.
[^ewels2020]: nf-core community framework.
[^voss2017]: WDL + Cromwell from the Broad.

## Where to next

The [pipeline mental model](pipelines.md) — DAGs, caches, manifests, and the discipline that makes workflows reproducible.
