# Tools landscape

> An opinionated map of the tools you'll meet across this handbook. Pointers, not exhaustive lists.

Every chapter lists the specific tools relevant to its topic. This page is the cross-cutting index — *here is the universe; here is what each thing does; here is where it shows up in the handbook*.

## Sequence I/O and manipulation

| Tool | Language | What it does | Where it appears |
|---|---|---|---|
| [`samtools`](https://www.htslib.org/) | C / CLI | BAM/CRAM/SAM read, write, index, view | Fundamentals, Genomics, Tutorials |
| [`bcftools`](https://samtools.github.io/bcftools/) | C / CLI | VCF/BCF read, filter, merge, annotate | Genomics |
| [`htslib`](https://www.htslib.org/) | C | The library behind samtools / bcftools | Computing |
| [`seqkit`](https://bioinf.shenwei.me/seqkit/) | Go / CLI | Vectorised FASTA/Q manipulation | Fundamentals |
| [`pysam`](https://pysam.readthedocs.io/) | Python | htslib Python bindings | All Python recipes |
| [`cyvcf2`](https://brentp.github.io/cyvcf2/) | Python | Fast VCF parsing | Genomics |
| [`pyranges`](https://github.com/pyranges/pyranges) | Python | Genomic interval ops in pandas | Genomics |
| [`bedtools`](https://bedtools.readthedocs.io/) | C / CLI | Interval intersection, coverage | Fundamentals |

## Aligners and quantifiers

| Tool | What it does | Where it appears |
|---|---|---|
| [BWA-MEM2](https://github.com/bwa-mem2/bwa-mem2) | Short-read DNA aligner | Getting started, Genomics |
| [minimap2](https://github.com/lh3/minimap2) | Long-read DNA / RNA aligner | Fundamentals, Transcriptomics |
| [STAR](https://github.com/alexdobin/STAR) | Spliced RNA aligner | Transcriptomics |
| [STARsolo](https://github.com/alexdobin/STAR/blob/master/docs/STARsolo.md) | scRNA-seq quantifier | Single-cell |
| [Salmon](https://salmon.readthedocs.io/) / [kallisto](https://pachterlab.github.io/kallisto/) | Pseudoaligners | Transcriptomics, Tutorials |
| [alevin-fry](https://github.com/COMBINE-lab/alevin-fry) | Fast scRNA quantifier | Single-cell |
| [Cell Ranger](https://www.10xgenomics.com/support/software/cell-ranger) | 10x scRNA / multiome / spatial pipeline | Single-cell, Tutorials |

## Variant callers

| Tool | Best for | Where it appears |
|---|---|---|
| [DeepVariant](https://github.com/google/deepvariant) | Short-read germline (modern default) | Getting started, Genomics |
| [GATK HaplotypeCaller](https://gatk.broadinstitute.org/) | Germline cohort joint-genotyping | Genomics |
| [GATK Mutect2](https://gatk.broadinstitute.org/) | Tumour somatic | Genomics, Cancer |
| [Strelka2](https://github.com/Illumina/strelka) | Germline + somatic | Genomics |
| [Manta](https://github.com/Illumina/manta) / [Delly](https://github.com/dellytools/delly) / [GRIDSS](https://github.com/PapenfussLab/gridss) | Structural variants | Genomics |
| [GATK gCNV](https://gatk.broadinstitute.org/) / [exomeDepth](https://github.com/vplagnol/ExomeDepth) | Copy-number variants | Genomics |
| [PEPPER-Margin-DeepVariant](https://github.com/kishwarshafin/pepper) / [Clair3](https://github.com/HKU-BAL/Clair3) | Long-read variants | Genomics |

## Annotation and interpretation

- [VEP](https://www.ensembl.org/info/docs/tools/vep/index.html) / [snpEff](https://pcingola.github.io/SnpEff/) / [ANNOVAR](https://annovar.openbioinformatics.org/) — functional annotation.
- [SpliceAI](https://github.com/Illumina/SpliceAI), [REVEL](https://sites.google.com/site/revelgenomics/), [AlphaMissense](https://www.deepmind.com/research/highlighted-research/alphamissense), [PrimateAI-3D](https://github.com/Illumina/PrimateAI-3D) — pathogenicity scores.
- [ClinVar](https://www.ncbi.nlm.nih.gov/clinvar/), [OMIM](https://www.omim.org/), [HGMD](http://www.hgmd.cf.ac.uk/), [COSMIC](https://cancer.sanger.ac.uk/cosmic), [OncoKB](https://www.oncokb.org/), [CIViC](https://civicdb.org/) — clinical-knowledge databases.

## Transcriptomics / single-cell analysis

- [DESeq2](https://bioconductor.org/packages/DESeq2/), [edgeR](https://bioconductor.org/packages/edgeR/), [limma-voom](https://bioconductor.org/packages/limma/) — bulk RNA-seq DE.
- [Scanpy](https://scanpy.readthedocs.io/) / [Seurat](https://satijalab.org/seurat/) — single-cell analysis.
- [scvi-tools](https://scvi-tools.org/) — probabilistic single-cell models (scVI, totalVI, MultiVI).
- [Squidpy](https://squidpy.readthedocs.io/) — spatial.
- [CellRanger](https://www.10xgenomics.com/support/software/cell-ranger), [Cellbender](https://github.com/broadinstitute/CellBender) — preprocessing.
- [Scrublet](https://github.com/swolock/scrublet) / [DoubletFinder](https://github.com/chris-mcginnis-ucsf/DoubletFinder) — doublet detection.

## Multi-omics integration

- [MOFA+](https://biofam.github.io/MOFA2/) — Multi-Omics Factor Analysis.
- [mixOmics](http://mixomics.org/) (DIABLO, SGCCA) — R-based supervised + unsupervised.
- [SNF](http://compbio.cs.toronto.edu/SNF/SNF/Software.html) — Similarity Network Fusion.
- [totalVI](https://docs.scvi-tools.org/) — RNA + protein VAE.
- [Symphony](https://github.com/immunogenomics/symphony) — reference mapping.

## Workflow languages and pipeline platforms

- [Nextflow](https://www.nextflow.io/) + [nf-core](https://nf-co.re/) — modern community standard.
- [Snakemake](https://snakemake.readthedocs.io/) — Python-native DAGs.
- [WDL + Cromwell](https://github.com/openwdl/wdl) / [miniwdl](https://miniwdl.readthedocs.io/) — Broad-flavoured workflows.
- [Galaxy](https://galaxyproject.org/) — GUI-driven.
- [Terra](https://terra.bio/) — Broad-hosted WDL execution on GCP.
- [DNAnexus](https://www.dnanexus.com/) — commercial cloud platform.

## Storage and large-cohort formats

- [Parquet](https://parquet.apache.org/) — columnar tables.
- [Zarr](https://zarr.dev/) — chunked tensors.
- [AnnData](https://anndata.readthedocs.io/) / [MuData](https://mudata.readthedocs.io/) — single-cell / multi-modal.
- [Hail VDS](https://hail.is/) — variant data structure for cohort-scale VCF.
- [GLnexus](https://github.com/dnanexus-rnd/GLnexus) — scalable joint genotyping.
- [OME-Zarr](https://ngff.openmicroscopy.org/) — bioimaging / spatial.

## Where to next

Each chapter references the specific tool it depends on with a link straight to the official docs. This page is the index you can come back to when the names start to blur.
