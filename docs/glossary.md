# Glossary

> One-line definitions of the terms that appear elsewhere in the handbook.

This is a working glossary. If a term is missing, open an issue or a PR. Where a chapter expands on a term, the entry links to it.

## A

**AnnData** — the Python data structure (`anndata` library) for annotated matrices (cells × genes), with `obs`, `var`, `obsm`, `obsp`, `varm`, `uns`, `layers`. The standard scRNA-seq object. See [Single-cell → scRNA-seq](single-cell/scrnaseq.md).

**ACMG/AMP** — joint guidelines from the American College of Medical Genetics and Association for Molecular Pathology for clinical variant classification (Pathogenic / Likely Pathogenic / Uncertain / Likely Benign / Benign) from evidence categories (population, computational, functional, segregation, de novo, etc.). See [Genomics → Interpretation](genomics/interpretation.md).

**Adapter** — short oligonucleotide sequences ligated to library fragments during prep. Need to be trimmed before alignment if they extend into the read. See [Fundamentals → Preprocessing](fundamentals/preprocessing.md).

**Alignment** — placing a read against a reference. The result is a SAM / BAM / CRAM record.

**Allele frequency (AF)** — fraction of sequenced reads supporting the alternate allele at a position. In population genetics, fraction of chromosomes in the population carrying an allele.

**AlphaFold** — DeepMind's protein-structure-prediction model. Provided experimentally-accurate structures for nearly every protein in UniProt. See [Multi-omics → Proteomics](multi-omics/proteomics.md).

**AlphaMissense** — DeepMind's missense pathogenicity scoring model. Among the strongest single-variant pathogenicity predictors currently available.

**Annotation** — adding biological context (gene, transcript, protein change, AF, pathogenicity score) to raw variants. Output of VEP / snpEff / ANNOVAR. See [Genomics → Annotation](genomics/annotation.md).

**Apptainer / Singularity** — rootless container runtime, the HPC-friendly Docker substitute. See [Computing → Containers](computing/containers.md).

## B

**BAM / CRAM / SAM** — alignment file formats. SAM is the text version; BAM is binary; CRAM is reference-compressed BAM. See [Fundamentals → File formats](fundamentals/file-formats.md).

**Barcode** — short oligo sequence that identifies a cell (single-cell), a sample (multiplexed library), or a molecule (UMI).

**BCF** — binary form of VCF.

**BED** — 0-based, half-open interval format for genomic regions. Three required columns (chrom, start, end).

**Bioconductor** — the R ecosystem of bioinformatics packages.

**Bisulfite sequencing** — chemistry that converts unmethylated cytosines to uracils, used to measure DNA methylation. See [Multi-omics → Epigenomics](multi-omics/epigenomics.md).

**Bulk** — measured on a pooled sample (millions of cells), as opposed to single-cell.

**BWA / BWA-MEM2** — short-read DNA aligner. See [Genomics → Variant calling](genomics/variant-calling.md).

## C

**Cancer Genome Atlas (TCGA)** — landmark multi-omics catalogue of >11,000 tumours across 33 cancer types. See [Landmark → Reference datasets](landmark/datasets.md).

**CAP/CLIA** — US regulations governing clinical laboratory testing, including clinical sequencing.

**Cell Ranger** — 10x Genomics' Cell Ranger pipeline. The default 10x preprocessor.

**Central dogma** — DNA → RNA → protein. See [Fundamentals → Central dogma](fundamentals/biology.md).

**ClinVar** — NCBI-curated database of variants and their clinical significance.

**Conda / mamba** — package managers used to install bioinformatics CLI tooling. See [Computing → Python + R stack](computing/python-r-stack.md).

**Copy-number variant (CNV)** — gain or loss of a genomic region (≥ 50 bp typically). See [Genomics → Structural & copy-number variants](genomics/structural-variants.md).

**Coverage / Depth** — number of reads overlapping a position. "30×" means a mean of 30 reads per position.

**CpG** — a cytosine immediately followed by a guanine. The site where methylation typically occurs in mammals.

## D

**DDA / DIA** — proteomics acquisition modes: Data-Dependent Acquisition vs Data-Independent Acquisition.

**DeepVariant** — Google's deep-learning short-read germline caller.

**DESeq2** — Bioconductor package for bulk RNA-seq differential expression using a negative-binomial GLM with shrinkage. See [Transcriptomics → Differential expression](transcriptomics/diff-expression.md).

**Differential expression (DE)** — statistical comparison of gene-level expression between conditions.

**Doublet** — a single-cell library "cell" that actually contains two cells. Detected by Scrublet / DoubletFinder.

**Drop-seq / Chromium / Smart-seq** — single-cell library protocols.

**dbSNP** — NCBI database of short genetic variations.

## E

**Enformer** — DeepMind's transformer for predicting gene expression from ~100 kb of sequence context.

**ENCODE** — Encyclopedia of DNA Elements; reference functional-genomics consortium.

**Epigenomics** — study of chemical modifications (methylation, histone marks, chromatin accessibility) that regulate gene expression without changing DNA sequence.

**Exome** — the protein-coding ~1.5% of the genome. WES = whole-exome sequencing.

## F

**FASTA** — sequence file format. One `>` header line per sequence.

**FASTQ** — sequence + per-base quality file format. The output of every sequencer. See [Fundamentals → File formats](fundamentals/file-formats.md).

**FDR** — false-discovery rate. Benjamini-Hochberg is the standard adjustment for genome-wide testing.

**Foundation model** — large model pre-trained on a huge corpus and adapted with much less data. See [AI/ML → Foundation models](ai/foundation-models.md).

## G

**GATK** — Genome Analysis Toolkit, the Broad's variant-discovery toolkit.

**Genotype** — the pair of alleles a diploid individual carries at a site. Reported as `0/0`, `0/1`, `1/1` in a VCF.

**Germline** — present in every cell from conception; inherited.

**Geneformer** — single-cell transformer pre-trained on 30M cells. See [AI/ML → Foundation models](ai/foundation-models.md).

**GFF / GTF** — gene-annotation file formats.

**gnomAD** — Genome Aggregation Database; the dominant population reference for variant frequencies.

**GRCh37 / GRCh38 / T2T-CHM13** — human reference genome assemblies. See [Fundamentals → Reference genomes](fundamentals/reference-genomes.md).

**GWAS** — Genome-Wide Association Study. Tests millions of variants for association with a trait. See [Genomics → GWAS & PRS](genomics/gwas-prs.md).

## H

**Hail** — Broad's Spark-based framework for cohort-scale genetic data.

**HCA** — Human Cell Atlas.

**HFlow** — high-throughput flow.

**HiFi reads** — PacBio circular-consensus long reads (~15 kb, ≥ Q30). See [Fundamentals → Sequencing](fundamentals/sequencing.md).

**HPO** — Human Phenotype Ontology. Standard terms for phenotypic abnormalities.

## I

**Indel** — insertion or deletion. Typically defined as < 50 bp.

**Isoform** — a specific transcript variant of a gene (alternative splicing, alternative TSS, etc.).

## J

**Joint genotyping** — calling variants across a cohort simultaneously rather than per sample. GATK GenotypeGVCFs / GLnexus / DeepVariant joint-call.

## K

**Kallisto / Salmon** — pseudoaligners for transcript-level RNA-seq quantification.

**KEGG** — Kyoto Encyclopedia of Genes and Genomes. Pathway database.

## L

**Lasso / ElasticNet** — L1 / L1+L2 regularised linear models. Workhorses for high-dimensional omics.

**Leiden / Louvain** — community-detection algorithms used for single-cell clustering.

**LD** — Linkage Disequilibrium. Non-random association of alleles at nearby loci.

**LiftOver** — converting coordinates between reference builds.

## M

**MAF** — Mutation Annotation Format (TCGA-style somatic-variant table). Also "Minor Allele Frequency" — context matters.

**MAGeCK** — analysis tool for pooled CRISPR screens.

**MetaPhlAn** — taxonomic profiler for metagenomics.

**Microbiome** — community of microorganisms in a body site. See [Multi-omics → Microbiomics](multi-omics/microbiomics.md).

**MOFA+** — Multi-Omics Factor Analysis. See [Multi-omics → Integration](multi-omics/integration.md).

**MultiQC** — QC report aggregator.

**Multi-omics** — combining ≥ 2 omics layers.

## N

**Nextflow** — DSL2 workflow language; nf-core is the curated community-pipeline collection. See [Data engineering → Workflows](data-engineering/workflows.md).

**Normalisation** — adjusting read counts for sequencing depth, library composition, gene length (TPM), or technical noise.

**Nanopore** — Oxford Nanopore long-read sequencing.

## O

**OncoKB** — MSK's curated oncology-knowledge database.

## P

**Parquet** — columnar table format. The right home for VCF-derived variant tables.

**Phenotype** — observable trait. In genomics, often the binary or quantitative variable a GWAS associates with variants.

**Phred score** — quality encoding `Q = -10 log10 P(error)`.

**PRS / Polygenic Risk Score** — weighted sum of risk alleles across many variants.

**Proteomics** — system-level measurement of proteins. See [Multi-omics → Proteomics](multi-omics/proteomics.md).

**PSM** — Peptide-Spectrum Match. Output of proteomics search.

## Q

**Quality control (QC)** — pre-analysis sanity checks. FastQC, MultiQC, samtools flagstat, scanpy QC.

## R

**Read group** — `@RG` tag in BAM that identifies sample / library / platform. Mandatory for downstream tools.

**Reference build** — version of the reference genome (GRCh37, GRCh38, T2T-CHM13).

**Reference panel** — phased haplotypes used for imputation (1000 Genomes, TOPMed, HRC).

**REGENIE / BOLT-LMM / SAIGE** — modern mixed-model GWAS tools.

**rsID** — dbSNP identifier for a variant (`rs1234567`).

**RNA velocity** — direction of cell-state change estimated from unspliced/spliced read ratios.

## S

**Scanpy** — Python single-cell library.

**scRNA-seq** — single-cell RNA sequencing.

**scvi-tools** — probabilistic single-cell modelling library (scVI, totalVI, MultiVI).

**SAM / BAM / CRAM** — alignment formats.

**Sarek** — nf-core germline + somatic variant-calling pipeline.

**Seurat** — R single-cell library.

**SNV** — Single-Nucleotide Variant.

**Spatial transcriptomics** — RNA measurement that preserves tissue coordinates.

**Somatic** — arising in a tissue, not inherited; tumour variants.

**Structural variant (SV)** — variant ≥ 50 bp (insertions, deletions, inversions, translocations, complex events).

## T

**TCGA** — The Cancer Genome Atlas.

**T2T-CHM13** — Telomere-to-Telomere reference assembly. The first complete human genome.

**TMB** — Tumour Mutational Burden.

**TPM** — Transcripts Per Million; gene-length and library-size normalised expression.

**Trio** — proband + two parents. Standard for de novo variant detection.

**tximport** — R package that aggregates transcript-level Salmon / kallisto output to gene level for DESeq2.

## U

**UMAP** — Uniform Manifold Approximation and Projection; non-linear embedding for visualisation.

**UMI** — Unique Molecular Identifier. Random barcode that identifies the original molecule; used to remove PCR duplicates in single-cell and tagged-library protocols.

**UK Biobank** — population cohort of ~500,000 people with genomic, imaging, and phenotypic data.

**Untargeted** — metabolomics or proteomics mode that quantifies *everything detected*, not just a curated list.

## V

**Variant** — difference from a reference genome.

**Variant calling** — process of identifying variants from aligned reads.

**Variant of Uncertain Significance (VUS)** — ACMG/AMP class for variants without enough evidence to be called pathogenic or benign.

**VCF** — Variant Call Format. The canonical variant file.

**VEP** — Ensembl's Variant Effect Predictor.

## W

**WDL** — Workflow Description Language; the Broad-flavoured DSL paired with Cromwell.

**WGS / WES** — Whole-Genome / Whole-Exome Sequencing.

## X

**X chromosome** — special handling in many pipelines (PAR regions, hemizygosity in males).

## Z

**Zarr** — chunked, compressed N-dimensional array format. The right home for huge sparse / dense tensor blobs.

**Z-score** — `(x - mean) / sd`. The most-used normalisation in classical ML on omics.
