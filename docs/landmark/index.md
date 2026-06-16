# Landmark work

> The papers, datasets, pipelines, databases, and consortia you will see referenced everywhere. The closest thing this handbook has to a "history of the field" chapter.

You can do credible genomics work without ever reading the canonical literature, but you'll keep encountering surprised collaborators. This section is the curated short list of the works that the rest of the handbook keeps pointing at.

## Chapters

- **[Foundational papers](papers.md)** — the human genome (HGP, Venter et al., T2T), the first GWAS, the negative-binomial RNA-seq papers (DESeq, edgeR, voom), the original single-cell papers (Smart-seq, Drop-seq, 10x), AlphaFold, MOFA+, scVI, the foundation-model wave.
- **[Reference datasets](datasets.md)** — TCGA, gnomAD, UK Biobank, All of Us, 1000 Genomes, GTEx, Human Cell Atlas, Human Tumour Atlas Network, ENCODE, Roadmap Epigenomics, CPTAC, Metabolomics Workbench, ICGC, METABRIC. Access models, citation, what each is best for.
- **[Major pipelines](pipelines.md)** — GATK Best Practices, DeepVariant, nf-core (the whole project), Cell Ranger, STARsolo, alevin-fry, Salmon, kallisto / bustools, Sarek, MaxQuant / FragPipe, MetaboAnalyst, QIIME2. What each does, when to pick it.
- **[Variant & gene databases](databases.md)** — ClinVar, ClinGen, OMIM, HGMD, COSMIC, dbSNP, OncoKB, CIViC, PharmGKB, gnomAD constraint metrics. The clinical-knowledge graphs every interpretation pipeline taps.
- **[Consortia & atlases](consortia.md)** — Human Cell Atlas, ENCODE, GTEx, Roadmap Epigenomics, Human Tumour Atlas Network, 4D Nucleome, Kids First, NHGRI Genome Sequencing Program. The big collaborations that produce the reference data you analyse.

## Why this section exists

Three reasons:

1. **Citation discipline.** A paper that compares its model to "GATK" but doesn't say which version, which best-practices revision, which reference build, isn't reproducible. This section pins names to specific artifacts.
2. **Tool choice.** When a senior engineer recommends Salmon over kallisto, or Mutect2 over Strelka, the underlying reasoning lives in the original papers and the consortium benchmarks. The chapters here point at those.
3. **Field literacy.** If you don't recognise "the HCA", "GTEx", or "the 4D Nucleome Project" by name, you'll lose half the meaning of any methods section.

## How to read it

Don't read these chapters linearly. Use them as a reference. When a Genomics chapter says "use the [GATK Best Practices](pipelines.md#gatk-best-practices)" or a Multi-omics chapter says "see [TCGA](datasets.md#tcga)" — that link goes here.
