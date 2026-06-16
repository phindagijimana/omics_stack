# Reliability and observability

> Health checks, retries, structured logs, manifests, audit. The boring engineering that turns a research script into a clinical-grade pipeline.

A pipeline that runs once is a demo. A pipeline that runs every Monday for two years, against a moving cohort, hands its output to a clinical team, and never silently corrupts a sample, is infrastructure. The difference is almost never the science. It is the operational discipline described below.

## 4.1 SLAs, SLOs, SLIs

- **SLI (Service Level Indicator)** — the thing you actually measure. "% of samples that finish QC PASS within 48 h of arrival." "Median wall-clock per WGS." "Sample-mix-up rate."
- **SLO (Service Level Objective)** — your internal target on that SLI. "≥ 99% of samples PASS within 48 h." "≤ 1 mix-up per 10,000 samples."
- **SLA (Service Level Agreement)** — a contractual target, usually with consequences. Mostly external (Terra, AWS HealthOmics) — rarely internal.

A clinical genomics lab owns SLOs on its pipelines. Trending toward the boundary triggers prevention; crossing it triggers an incident. Most academic labs do not write SLOs down. They should.

## 4.2 The failure modes you actually see

| Class | Examples | Mitigation |
| --- | --- | --- |
| **Input** | Wrong reference build, malformed FASTQ pair, swapped R1/R2, gene-symbol corruption from Excel | Schema-validated samplesheet; checksum + paired-read sanity; reject before submission |
| **Resource** | OOM during MarkDuplicates, walltime exceeded on joint genotyping, scratch full mid-run | Right-size per process; monitor; spillover to longer queue with `errorStrategy 'retry'` |
| **Dependency** | Container missing from registry, dbSNP / ClinVar pull rate-limited, FreeSurfer license expired | Mirror containers; cache reference bundles; pin versions; renew on calendar |
| **Transient infra** | Slurm node crash, S3 5xx, GCP preempted spot VM | Retries with exponential backoff + jitter |
| **Logic bugs** | Wrong read group, off-by-one BED coords, joined the wrong VEP version, ALT/REF swapped on `liftOver` | Tests, manual QC gates, cross-modality concordance |
| **Identity** | Sample swap in wet lab, mislabelled tube, contaminated DNA, twin-pair confusion | Genotype fingerprinting, kinship checks, sex-from-genotype vs sex-from-LIMS |
| **Drift** | Reference annotation updated; gene symbol renamed; pipeline minor version | Manifests + version diffs; CI on the test cohort |

Each row becomes a runbook the first time it happens.

## 4.3 Health checks

Every pipeline has three health questions; answer them at start, during, and at the end:

- **Start** — does the input look like what it is supposed to look like? (FASTQ headers parse; samplesheet validates against schema; reference checksums match; license files present.)
- **During** — is each process producing output within expected bounds? (BAM file ≥ 80% of expected size; mapped-read fraction ≥ 95%; insert-size median in a reasonable band.)
- **End** — does the assembled output pass cross-stage consistency? (Sample sex from genotypes matches LIMS; kinship matrix has no unexpected duplicates; per-chromosome variant counts are within ±2 σ of cohort mean.)

A health check is a *cheap* assertion. Implement them as the first or last block of a process, written as Python or shell, fail-loud and fail-fast:

```python
# scripts/qc/check_bam.py
import pysam, sys, json

bam = sys.argv[1]
expected_sample = sys.argv[2]

with pysam.AlignmentFile(bam, "rb") as b:
    stats = b.get_index_statistics()
    mapped = sum(s.mapped for s in stats)
    total  = mapped + sum(s.unmapped for s in stats)
    rgs = {rg["SM"] for rg in b.header.get("RG", [])}

frac_mapped = mapped / max(total, 1)
report = {
    "bam": bam,
    "expected_sample": expected_sample,
    "rg_samples": sorted(rgs),
    "mapped_fraction": frac_mapped,
    "ok": frac_mapped >= 0.95 and rgs == {expected_sample},
}
print(json.dumps(report))
sys.exit(0 if report["ok"] else 1)
```

Wire it into Nextflow as a process; gate downstream steps on its exit code. Cheap, durable, auditable.

## 4.4 Retries — the right way

The naive `for i in 1..3; do … || continue; done` is rarely right. Real retry policy:

- **Only retry transient errors.** Network 5xx, Slurm `NODE_FAIL`, S3 `SlowDown`, preempted spot VMs. Never retry on schema validation errors, OOM with `errorStrategy 'finish'` semantics, or a non-zero exit from a tool that means "this sample is bad".
- **Exponential backoff with jitter.** Avoids thundering herds when a downstream service comes back online.
- **Idempotency is a precondition.** Never retry a non-idempotent operation without an explicit dedup key.
- **Bounded.** Three to five attempts is enough; if it still fails, surface to a human.

In Nextflow:

```groovy
process MARKDUP {
    errorStrategy { task.attempt <= 3 ? 'retry' : 'finish' }
    maxRetries 3
    cpus    { 4 * task.attempt }
    memory  { 16.GB * task.attempt }
    time    { 6.h * task.attempt }

    input:  tuple val(meta), path(bam)
    output: tuple val(meta), path("${meta.id}.dedup.bam")
    script: """ gatk MarkDuplicatesSpark -I ${bam} -O ${meta.id}.dedup.bam """
}
```

The escalating-resource pattern (`cpus * attempt`) is the single most useful Nextflow retry idiom. The first attempt runs at the nominal allocation; OOM kills bump it to 2×, then 3×. nf-core pipelines use this everywhere.

In Snakemake, the equivalent is `attempt`-aware resource lambdas:

```python
rule markdup:
    input: "bam/{sample}.bam"
    output: "bam/{sample}.dedup.bam"
    resources:
        mem_mb = lambda wc, attempt: 16000 * attempt,
        runtime = lambda wc, attempt: f"{6 * attempt}h",
    retries: 3
    shell: "gatk MarkDuplicatesSpark -I {input} -O {output}"
```

## 4.5 Structured logs (JSON lines)

Free-form stdout is fine for humans. Logs that any aggregator (Splunk, Loki, ELK, CloudWatch, BigQuery) can ingest must be structured.

```python
import json, time, logging, sys

class JsonFormatter(logging.Formatter):
    def format(self, record):
        return json.dumps({
            "ts":       time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime(record.created)),
            "level":    record.levelname,
            "logger":   record.name,
            "msg":      record.getMessage(),
            "module":   record.module,
            "sample":   getattr(record, "sample", None),
            "process":  getattr(record, "process", None),
            "run_id":   getattr(record, "run_id", None),
        })

h = logging.StreamHandler(sys.stdout)
h.setFormatter(JsonFormatter())
logging.basicConfig(level=logging.INFO, handlers=[h])

log = logging.getLogger("dedup")
log.info("MarkDuplicates start", extra={"sample": "SUB_001", "process": "MARKDUP", "run_id": "r-2026-06-16-001"})
```

Three fields belong on every line: `run_id`, `sample`, and `process`. With those, any failure is searchable in seconds: `level=ERROR run_id=r-2026-06-16-001` gives you every failed sample in a run.

Nextflow's own logs are not JSON, but `nextflow log <run> -f script,workdir,name,status,exit,duration,realtime,vmem` emits a per-task table you can post-process into JSON.

## 4.6 Run manifests — described in [pipelines.md](pipelines.md)

The manifest is the artefact that makes a run auditable. The structured-log story above is the *runtime* observability layer; the manifest is the *durable, after-the-fact* one. Both are needed; neither replaces the other.

Two operational rules:

- **Manifest before publication.** No manifest, no publication, no clinical sign-out. Treat the missing manifest as a hard QC fail.
- **Manifest diff on re-runs.** A re-run that changes the container digest or reference checksum is a different scientific result; the diff is the receipt.

## 4.7 Sample-mix-up detection

Sample mix-ups are the most expensive and most under-tested failure mode in genomics. A swapped tube produces a perfectly clean BAM, a perfectly clean VCF, and a perfectly wrong clinical answer.

Three independent checks, run on every batch:

- **Genotype concordance** between WGS and RNA-seq from the *same* patient. The Picard `CrosscheckFingerprints` tool, or `somalier relate` [^somalier2020], compares ~10⁴ common-SNP genotypes across all modalities. Concordance < 0.9 between supposedly-matched samples → swap.
- **Kinship within the cohort.** `somalier relate` or `KING --kinship` flags unexpected duplicates (kinship ≈ 0.5) and undeclared first-degree relatives. A pair of "unrelated" samples with kinship 0.5 is almost always the same person sequenced twice — or two siblings labelled wrong.
- **Sex from genotype vs LIMS.** X / Y coverage ratio + heterozygous-X count gives a robust sex call. Mismatch → swap or LIMS error.

In a 4000-sample cohort, the empirical mix-up rate without these checks is ~1–3%. With these checks it drops below 0.1%. Run them on every batch; gate sign-out on them.

## 4.8 QC gating between stages

A clinical-grade pipeline does not just *measure* QC; it *gates* on it. Bad samples do not propagate to downstream steps. The pattern:

```mermaid
flowchart LR
    A[FASTQ] --> B[fastp / fastqc]
    B --> Bgate{Pass FASTQ QC?}
    Bgate -- no --> Fail1[(quarantine + page)]
    Bgate -- yes --> C[BWA-MEM2]
    C --> D[Picard CollectWgsMetrics]
    D --> Dgate{Coverage greater than or equal to 25 times mean, fraction greater than or equal to 90 percent ?}
    Dgate -- no --> Fail2[(re-sequence ticket)]
    Dgate -- yes --> E[DeepVariant]
    E --> F[somalier relate / sex check]
    F --> Fgate{Identity OK?}
    Fgate -- no --> Fail3[(LIMS reconciliation)]
    Fgate -- yes --> G[release]
```

Each gate is a deterministic predicate that turns a continuous QC metric into a Boolean. The Boolean lives in the manifest; the predicate lives in code; the threshold lives in config; the audit trail is the chain of Booleans.

## 4.9 Audit trail

For any output you ever sign out, you should be able to reconstruct, on demand:

- the **inputs** (sample IDs, FASTQ checksums, sequencing run, LIMS handshake);
- the **code** (pipeline version, git SHA, parameter file);
- the **environment** (container digests, reference checksums);
- the **runtime** (start, end, host, exit codes, peak resources);
- the **QC chain** (every gate's Boolean and the metric that produced it);
- the **operator** (user, signing key, timestamp).

The manifest is the on-disk form of this; an immutable provenance store (S3 with object lock, GCS with retention policy, a write-once Postgres) is the durable form. For clinical pipelines, regulators will ask for it. For research pipelines, the third person who tries to reproduce your figure will.

## 4.10 LIMS integration

A **Laboratory Information Management System** is the source of truth for *what* sample was sequenced, *by whom*, *from which patient*, with *which consent*. The three options:

- **Clarity LIMS / Genologics** (Illumina). Industry standard. REST API + a UI.
- **STARLIMS, LabWare, Benchling.** General-purpose lab informatics.
- **Custom** (Django / Rails on Postgres). Always built "just for the demo"; always still in production five years later.

The integration pattern that survives:

- LIMS exposes a versioned REST endpoint (`GET /samples/{id}`) returning a typed record (`SampleManifest` Pydantic / Avro).
- The pipeline's first step pulls the manifest, validates it against a schema, and writes it to the run's output bundle as `lims_snapshot.json`.
- A *handshake* — the pipeline's run ID is POSTed back to LIMS, which records "this run consumed this sample".
- Any subsequent change to the LIMS record after handshake invalidates the run; the pipeline emits a warning if the snapshot disagrees with the live record.

That pattern decouples the pipeline from the LIMS schema (which will change), pins the data the pipeline saw at run-time (so it is reproducible), and closes the loop back to the lab (so the lab knows what happened to its tube).

## 4.11 Clinical-grade differences

The leap from research-grade to clinical-grade is real, and mostly not about the science:

| Property | Research | Clinical (CAP/CLIA, ISO 15189, GxP-style) |
| --- | --- | --- |
| Code change | "push to main" | Pull request + reviewer + signed-off validation report |
| Container | tag-pinned | digest-pinned, CVE-scanned, SBOM attached |
| Reference | "GRCh38" | a specific accession + checksum, change-controlled |
| Test suite | passes once | CI on every change + nightly on a known-truth sample (e.g. NA12878 / HG001) |
| QC gates | optional | mandatory, with documented thresholds in the SOP |
| Sign-out | "looks good" | dual sign-off by qualified personnel, audited |
| Retention | "whatever S3 lifecycle" | 10+ years, write-once, encrypted at rest, with a retrieval SLO |
| Change control | git history | Document control system + validation re-run on baseline truth |

**GLP, GCP, CAP/CLIA, ISO 15189** are the regulatory frameworks that govern this. The single highest-leverage discipline borrowed from them, even in pure research: **every pipeline release is validated against a known-truth sample, and the validation report is stored alongside the manifest.** GIAB's [^giab] HG001/NA12878 reference call set is the standard truth. A pipeline whose F1 against GIAB drops between releases is a regression; treat it as one.

## 4.12 The seven habits, condensed

1. **Validate inputs before you spend compute.** Schema, checksums, paired-read sanity, reference match.
2. **Right-size with escalating retries.** `cpus * attempt`, `memory * attempt`.
3. **Structured logs with `run_id`, `sample`, `process`** on every line.
4. **Manifest every output.** Without one, the result does not exist.
5. **Cross-modality identity checks on every batch.** `somalier` is two minutes per sample and saves careers.
6. **Gate, do not just measure, QC.** Failing samples never propagate.
7. **Validate every release against GIAB / GTEx / a known-truth.** Drops are regressions.

## References

1. Beyer, B., Jones, C., Petoff, J. & Murphy, N. R. (2016). *Site Reliability Engineering: How Google Runs Production Systems*. O'Reilly. <https://sre.google/books/>
2. Pedersen, B. S. et al. (2020). *somalier: rapid relatedness estimation for cancer and germline studies using efficient genome sketches*. Genome Medicine 12, 62. <https://doi.org/10.1186/s13073-020-00761-2> [^somalier2020]
3. Zook, J. M. et al. (2019). *An open resource for accurately benchmarking small variant and reference calls*. Nature Biotechnology 37, 561–566. <https://doi.org/10.1038/s41587-019-0074-6> [^giab]
4. Manolio, T. A. et al. (2014). *Implementing genomic medicine in the clinic: the future is here*. Genetics in Medicine 16, 5–13. <https://doi.org/10.1038/gim.2013.103>
5. Roy, S. et al. (2018). *Standards and Guidelines for Validating Next-Generation Sequencing Bioinformatics Pipelines: A Joint Recommendation of the AMP and the CAP*. Journal of Molecular Diagnostics 20(1), 4–27. <https://doi.org/10.1016/j.jmoldx.2017.11.003>

[^somalier2020]: somalier reference.
[^giab]: Genome in a Bottle benchmark.

## Where to next

[Performance and scale](scale.md) — when "it works" needs to become "it works on a million samples without bankrupting the lab".
