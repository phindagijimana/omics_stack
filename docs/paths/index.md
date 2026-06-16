# Reading paths

> With 80+ pages the question "where do I start?" matters. Five named paths through the handbook based on your background.

After [Getting started](../getting-started/index.md), pick the path that matches you.

## Path A — Brand-new researcher (e.g. first-year graduate student)

You've taken some biology, some statistics, some Python; you've never run a genomics pipeline.

1. [Fundamentals → Central dogma](../fundamentals/biology.md)
2. [Fundamentals → Omics layers](../fundamentals/omics-layers.md)
3. [Fundamentals → File formats](../fundamentals/file-formats.md)
4. [Fundamentals → Reference genomes](../fundamentals/reference-genomes.md)
5. [Fundamentals → Sequencing technologies](../fundamentals/sequencing.md)
6. [Fundamentals → Preprocessing](../fundamentals/preprocessing.md)
7. [Genomics → Variant calling](../genomics/variant-calling.md)
8. [Genomics → Annotation](../genomics/annotation.md)
9. [Genomics → Interpretation (ACMG/AMP)](../genomics/interpretation.md)
10. [Transcriptomics → Bulk RNA-seq](../transcriptomics/bulk-rnaseq.md)
11. [Tutorials → End-to-end variant calling](../tutorials/variant-calling-walkthrough.md)
12. [Landmark → Foundational papers](../landmark/papers.md)

**Goal at the end**: you can read a genomics methods section critically and design a small study yourself.

## Path B — Software / data engineer pivoting in

You're senior in Python and infrastructure; you've never seen a FASTQ.

1. [Fundamentals → Central dogma](../fundamentals/biology.md) — *just* enough biology
2. [Fundamentals → Omics layers](../fundamentals/omics-layers.md)
3. [Fundamentals → File formats](../fundamentals/file-formats.md)
4. [Fundamentals → Reference genomes](../fundamentals/reference-genomes.md)
5. [Data engineering → Workflow languages](../data-engineering/workflows.md)
6. [Data engineering → Pipelines mental model](../data-engineering/pipelines.md)
7. [Data engineering → Storage formats](../data-engineering/storage.md)
8. [Data engineering → Reliability](../data-engineering/reliability.md)
9. [Data engineering → Scale](../data-engineering/scale.md)
10. [Computing → Containers + HPC + Cloud](../computing/index.md)
11. [Tutorials → End-to-end variant calling](../tutorials/variant-calling-walkthrough.md)
12. [Landmark → Major pipelines](../landmark/pipelines.md)

**Goal**: you can ship a production cohort pipeline (germline + somatic + RNA-seq + scRNA-seq) and have an opinion on every tool choice.

## Path C — Clinician learning the engineering

You order genetic tests in clinic and want to understand the underlying machinery.

1. [Getting started → all four pages](../getting-started/index.md)
2. [Fundamentals → Central dogma](../fundamentals/biology.md)
3. [Fundamentals → Omics layers](../fundamentals/omics-layers.md)
4. [Fundamentals → File formats](../fundamentals/file-formats.md)
5. [Genomics → Variant calling](../genomics/variant-calling.md) (skim)
6. [Genomics → Annotation](../genomics/annotation.md)
7. [Genomics → Interpretation (ACMG/AMP)](../genomics/interpretation.md)
8. [Genomics → Cancer genomics](../genomics/cancer.md)
9. [Genomics → Rare disease](../genomics/rare-disease.md)
10. [AI/ML → Evaluation pitfalls](../ai/evaluation.md)
11. [AI/ML → Regulatory & clinical deployment](../ai/regulatory.md)
12. [Landmark → Variant & gene databases](../landmark/databases.md)

**Goal**: you can review a clinical genomics report, replicate its analysis chain, and spot when the methodology doesn't support the recommendation.

## Path D — ML engineer building omics-AI products

You've trained vision transformers; you've never thought about LD, ancestry confounding, or batch effects.

1. [Fundamentals → Central dogma](../fundamentals/biology.md)
2. [Fundamentals → Omics layers](../fundamentals/omics-layers.md)
3. [Fundamentals → File formats](../fundamentals/file-formats.md)
4. [Genomics → Variant calling](../genomics/variant-calling.md) (skim)
5. [Transcriptomics → Bulk RNA-seq](../transcriptomics/bulk-rnaseq.md) + [Differential expression](../transcriptomics/diff-expression.md)
6. [Single-cell → scRNA-seq](../single-cell/scrnaseq.md)
7. [Multi-omics → Integration methods](../multi-omics/integration.md)
8. [AI/ML → Classical ML](../ai/classical-ml.md) → [Deep learning](../ai/deep-learning.md) → [Foundation models](../ai/foundation-models.md)
9. [AI/ML → Training mechanics](../ai/training-mechanics.md)
10. [AI/ML → Evaluation pitfalls](../ai/evaluation.md)
11. [AI/ML → Regulatory](../ai/regulatory.md)
12. [Tutorials → Multi-omics integration](../tutorials/multi-omics-integration.md)

**Goal**: you can build an omics model that survives a held-out site, an ancestry-stratified subgroup analysis, and a regulatory audit.

## Path E — Senior research engineer designing infrastructure

You own the genomics platform for your institute, group, or company. You need the whole map.

1. Skim **all** chapters in [Fundamentals](../fundamentals/index.md) to lock terminology.
2. [Data engineering → Workflows](../data-engineering/workflows.md) → [Pipelines](../data-engineering/pipelines.md) → [Storage](../data-engineering/storage.md) → [Reliability](../data-engineering/reliability.md) → [Scale](../data-engineering/scale.md) end-to-end.
3. [Computing → Python+R stack](../computing/python-r-stack.md) → [Containers](../computing/containers.md) → [HPC](../computing/hpc-slurm.md) → [Cloud](../computing/cloud.md) → [GPUs](../computing/gpus.md) → [Reproducibility](../computing/reproducibility.md).
4. [Landmark → Major pipelines](../landmark/pipelines.md) → [Reference datasets](../landmark/datasets.md) → [Consortia](../landmark/consortia.md).
5. [AI/ML → Regulatory & clinical deployment](../ai/regulatory.md).
6. [Tutorials → Capstone — FASTQ to clinical report](../tutorials/capstone.md).

**Goal**: you can design, scope, cost, and operate a clinical-grade or research-grade omics platform end-to-end, justify every tool choice, and pass an audit.

## Re-using and remixing

These five paths cover the most common entry points. If you don't fit cleanly, mix them:

- **Postdoc switching from bench to dry-lab** → Path A + the proteomics / metabolomics chapters from Path D.
- **Industry SWE doing rotations in a lab** → Path B, then Path A's analysis chapters.
- **MD/PhD computational track** → Path C then Path A then Path D.
- **PI scoping a new lab** → Path E plus the case studies in [Tutorials](../tutorials/index.md).

When you finish a path, do the [end-to-end capstone tutorial](../tutorials/capstone.md). It's the synthesis exercise that turns reading into competence.
