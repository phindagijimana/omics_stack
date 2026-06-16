# OmicsStack

> *The open genomics and multi-omics handbook.*

### 🌐 Read it online → **[https://phindagijimana.github.io/omics_stack/](https://phindagijimana.github.io/omics_stack/)**

[![Site](https://img.shields.io/badge/site-OmicsStack-009688?logo=readthedocs&logoColor=white)](https://phindagijimana.github.io/omics_stack/)
[![GitHub](https://img.shields.io/badge/github-phindagijimana%2Fomics__stack-181717?logo=github)](https://github.com/phindagijimana/omics_stack)
[![License: MIT](https://img.shields.io/badge/license-MIT-green.svg)](LICENSE)
[![Python](https://img.shields.io/badge/python-3.10%2B-blue.svg)](pyproject.toml)

---

**OmicsStack** is an open reference for working with genomics and multi-omics data — fundamentals, variant calling, transcriptomics, single-cell, proteomics, metabolomics, epigenomics, AI/ML, data engineering, and computing. It is written for people who are getting started in genomics and computational biology, and for the engineers, clinicians, and ML practitioners who already know one piece of the stack and are filling in the rest.

It is a sibling of [NeuroStack](https://github.com/phindagijimana/neuro_stack); the structure, tone, and "fundamentals → analysis → AI → infrastructure" layering mirror that handbook. Where NeuroStack is about voxels, OmicsStack is about bases, transcripts, peptides, metabolites, and the cells they live in.

## What's inside

- `docs/` — the handbook content, rendered with [MkDocs Material](https://squidfunk.github.io/mkdocs-material/).
  - **Fundamentals** — the central dogma, the omics layers, sequencing technologies, file formats (FASTQ, BAM, VCF, MAF, h5ad), reference genomes (GRCh38, T2T-CHM13), and coordinate conventions.
  - **Genomics** — variant calling (SNV, indel, SV, CNV), variant annotation and interpretation (ACMG/AMP), GWAS and polygenic risk scores, cancer genomics, rare-disease and clinical genomics.
  - **Transcriptomics** — bulk RNA-seq, differential expression, isoform / splicing analysis, long-read transcriptomics.
  - **Single-cell** — scRNA-seq, spatial transcriptomics, single-cell ATAC and multimodal data, trajectory and cell–cell communication inference.
  - **Multi-omics** — proteomics, metabolomics, epigenomics, microbiomics, integration methods (MOFA, totalVI, similarity-network fusion), disease subtype discovery, biomarker discovery.
  - **AI / ML** — classical ML on tabular omics, deep learning for sequences, foundation models for DNA / proteins / single-cell, evaluation pitfalls specific to genomics, regulatory and clinical deployment.
  - **Data engineering** — workflow languages (Nextflow, Snakemake, WDL), pipeline reliability, storage formats (Parquet, Zarr, AnnData), scale.
  - **Computing** — Python + R stacks, containers, HPC, cloud (AWS, GCP, Terra), GPUs, reproducibility.
  - **Landmark work** — foundational papers, reference datasets (TCGA, gnomAD, UK Biobank, Human Cell Atlas, GTEx), pipelines (GATK, nf-core, Cell Ranger), variant databases (ClinVar, OMIM, COSMIC), consortia.
  - **Tutorials** — five end-to-end walkthroughs, from a raw FASTQ to a clinically annotated variant report.

## Quick start

```bash
# clone and install
git clone https://github.com/phindagijimana/omics_stack.git
cd omics_stack/omics-handbook
pip install -e ".[docs,dev]"

# preview the site locally
mkdocs serve
```

## Reading the handbook online

The rendered site is live at **[https://phindagijimana.github.io/omics_stack/](https://phindagijimana.github.io/omics_stack/)**.

## Status

Early. Content is being ported and expanded chapter-by-chapter. Contributions, corrections, and additional case studies are welcome — open an issue or a PR.

## Contact

- **LinkedIn** — [Philbert Ndagijimana](https://www.linkedin.com/in/philbert-ndagijimana-319570188/)
- **Email** — [phindagiji@gmail.com](mailto:phindagiji@gmail.com)
- **GitHub** — [phindagijimana/omics_stack](https://github.com/phindagijimana/omics_stack)

For corrections, additions, or case studies, GitHub Issues or a pull request is the fastest route. For collaborations, teaching, or speaking, email is best.

## License

[MIT](LICENSE).
