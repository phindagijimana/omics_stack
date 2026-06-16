---
hide:
  - navigation
  - toc
---

# OmicsStack — the genomics and multi-omics handbook

> Welcome to **OmicsStack** — the open documentation hub for everything you need to do credible genomics and multi-omics work.

Here you'll find a tour of the **fundamentals** (the central dogma, the omics layers, sequencing technologies, file formats, reference genomes), a **genomics** library (variant calling, annotation, interpretation, GWAS, cancer, rare disease), a **transcriptomics** and **single-cell** section, a **multi-omics** library (proteomics, metabolomics, epigenomics, microbiomics, integration), a focused **AI / ML** section, an opinionated **data-engineering** book, a **computing** environment guide, and a curated **landmark-work** reading list — together with runnable tutorials.

OmicsStack is written for **people getting started** in genomics, computational biology, and biomedical AI: graduate students, postdocs, research software engineers, data engineers arriving from outside the life-sciences world, clinicians moving into translational research, and ML engineers building omics-AI products. It tries to be the document we wish we had when we first walked into the field.

If you already know **NeuroStack**, this is its sibling. The structure mirrors that handbook: *fundamentals → modality-specific analysis → multi-modal integration → AI/ML → infrastructure → landmark work*. Where NeuroStack works in voxels and electrodes, OmicsStack works in bases, transcripts, peptides, metabolites, and cells.

Found something missing, wrong, or out of date? We'd love to know — every page has an *edit-on-GitHub* link in the top right, and you can also open an issue or pull request on the [repo](https://github.com/phindagijimana/omics_stack). Suggestions, corrections, and contributions are all welcome.

---

## New to genomics? Start here

<div class="grid cards" markdown>

-   :material-rocket-launch: **[Getting started](getting-started/index.md)** — the 30-minute on-ramp. Install environment, inspect your first FASTQ, run your first variant call, render your first figure.

-   :material-map-marker-path: **[Reading paths](paths/index.md)** — five named paths through the handbook for new researchers, software engineers pivoting in, clinicians, ML engineers, and senior research engineers.

-   :material-school-outline: **[Tutorials](tutorials/index.md)** — five end-to-end walkthroughs from raw reads to clinical report, including a synthesis capstone.

</div>

---

## Browse by topic

<div class="grid cards" markdown>

-   :material-school:{ .lg .middle } **Fundamentals**

    ---

    The central dogma, the omics layers, sequencing technologies, file formats (FASTQ / BAM / VCF / MAF / h5ad), reference genomes, coordinate conventions, preprocessing.

    [:octicons-arrow-right-24: Start here](fundamentals/index.md)

-   :material-dna:{ .lg .middle } **Genomics**

    ---

    Variant calling (SNV, indel, SV, CNV), annotation, interpretation (ACMG/AMP), GWAS and polygenic risk scores, cancer and rare-disease genomics.

    [:octicons-arrow-right-24: Call & interpret variants](genomics/index.md)

-   :material-chart-bell-curve:{ .lg .middle } **Transcriptomics**

    ---

    Bulk RNA-seq, differential expression, isoform and splicing analysis, long-read transcriptomics.

    [:octicons-arrow-right-24: Quantify expression](transcriptomics/index.md)

-   :material-circle-multiple-outline:{ .lg .middle } **Single-cell**

    ---

    Single-cell RNA-seq, spatial transcriptomics, single-cell ATAC and multimodal data, trajectories and cell–cell communication.

    [:octicons-arrow-right-24: Analyse one cell at a time](single-cell/index.md)

-   :material-layers-triple-outline:{ .lg .middle } **Multi-omics**

    ---

    Proteomics, metabolomics, epigenomics, microbiomics, integration methods (MOFA, totalVI, SNF), disease-subtype and biomarker discovery.

    [:octicons-arrow-right-24: Integrate omics layers](multi-omics/index.md)

-   :material-brain:{ .lg .middle } **AI / ML**

    ---

    Classical ML on tabular omics, deep learning for sequences, foundation models (DNA / protein / single-cell), evaluation pitfalls, regulatory and clinical deployment.

    [:octicons-arrow-right-24: Train models](ai/index.md)

-   :material-pipe:{ .lg .middle } **Data engineering**

    ---

    Workflow languages (Nextflow, Snakemake, WDL), pipeline mental models, storage (Parquet, Zarr, AnnData), reliability, performance, scale.

    [:octicons-arrow-right-24: Build pipelines](data-engineering/index.md)

-   :material-server:{ .lg .middle } **Computing**

    ---

    Python + R stacks, containers, HPC + Slurm, cloud (AWS, GCP, Terra), GPUs, IDE setup, dependency management, the reproducibility checklist.

    [:octicons-arrow-right-24: Set up your env](computing/index.md)

-   :material-bookshelf:{ .lg .middle } **Landmark work**

    ---

    Foundational papers, reference datasets (TCGA, gnomAD, UK Biobank, Human Cell Atlas, GTEx), pipelines (GATK, nf-core, Cell Ranger), variant databases, consortia.

    [:octicons-arrow-right-24: Read the field](landmark/index.md)

</div>

---

## How to read it

Pick the entry point that matches your background:

- **New to genomics?** Start with [Fundamentals → Central dogma](fundamentals/biology.md). Then [Omics layers](fundamentals/omics-layers.md), then [File formats](fundamentals/file-formats.md), then [Computing](computing/index.md).
- **Software / data engineer coming in from outside?** Jump to [Fundamentals → File formats](fundamentals/file-formats.md), then [Data engineering → Workflows](data-engineering/workflows.md).
- **Clinician learning the engineering?** Read [Getting started](getting-started/index.md) end-to-end, then [Variant interpretation](genomics/interpretation.md).
- **ML engineer building omics-AI products?** Skim Fundamentals, then live in [AI / ML](ai/index.md).
- **Senior research engineer designing infrastructure?** Skim Fundamentals, then [Data engineering](data-engineering/index.md) and [Computing](computing/index.md) end-to-end.
- **Looking up something specific?** Use search (top bar) or the [Glossary](glossary.md).

## Why a separate handbook?

Genomics and multi-omics share a great deal with neuroimaging — small cohorts, high-dimensional measurements, site/batch effects, the need for harmonisation, the same statistical machinery for group inference, the same AI/ML evaluation pitfalls. But they also differ in important ways:

1. **The data is *much* higher-dimensional** — a single whole-genome sample is ~3 billion base-positions; a single-cell experiment can be 50,000 cells × 30,000 genes; a mass-spec proteomics run can be tens of thousands of peptides.
2. **The reference is a moving target** — GRCh38 is dominant, GRCh37 is still in clinical use, T2T-CHM13 is becoming primary, and "the same variant" can have three different addresses.
3. **Multi-layer integration is the goal**, not the exception — DNA, RNA, protein, metabolite, microbiome, epigenome, and single-cell layers each see a different slice of the same biology.
4. **The clinical pipeline is stricter** — clinical sequencing is regulated as a Laboratory-Developed Test (CAP/CLIA in the US, IVDR in the EU); variant interpretation follows ACMG/AMP guidelines with documented evidence.

Everything in this handbook is written with those four constraints in mind.

## Companion code

This site is generated from a repository that will also ship a small Python package of reusable utilities (FASTQ inspection, VCF parsing, AnnData helpers, manifest emission) plus runnable examples:

```bash
git clone https://github.com/phindagijimana/omics_stack.git
cd omics_stack/omics-handbook
pip install -e ".[docs,dev,omics]"
mkdocs serve  # preview this site locally
```

## Contributing

This is a community reference. Broader coverage — additional modalities, additional case studies, regional regulatory pathways — is welcome. See the [repo](https://github.com/phindagijimana/omics_stack) for how to file issues and open PRs.

## Contact

- :material-linkedin: **LinkedIn** — [Philbert Ndagijimana](https://www.linkedin.com/in/philbert-ndagijimana-319570188/)
- :material-email: **Email** — [phindagiji@gmail.com](mailto:phindagiji@gmail.com)
- :material-github: **GitHub** — [phindagijimana/omics_stack](https://github.com/phindagijimana/omics_stack)

For corrections, additions, or case studies, GitHub Issues or a pull request is the fastest route. For collaborations, teaching, or speaking, email is best.

## License

Content and code are released under the [MIT license](https://github.com/phindagijimana/omics_stack/blob/main/LICENSE).
