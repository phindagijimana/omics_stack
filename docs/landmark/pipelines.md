# Production pipelines

> One paragraph each on the pipelines you'll meet, with home page, methods paper, what it does, and when to pick it. Bias is unapologetic.

If you build new methods, you still need to know the production ones — they are the baselines your reviewer will demand.

## Variant calling (germline + somatic short read)

- **GATK Best Practices** ([docs](https://gatk.broadinstitute.org)) — The reference workflow: BWA-MEM → MarkDuplicates → BQSR → HaplotypeCaller (germline) or Mutect2 (somatic) → joint genotyping → VQSR / hard filters. Curated by the Broad. Sets the F1 bar for everything else. [McKenna et al., 2010](https://doi.org/10.1101/gr.107524.110)[^gatk]; [DePristo et al., 2011](https://doi.org/10.1038/ng.806)[^bp].
- **DeepVariant** ([repo](https://github.com/google/deepvariant)) — Google's CNN-on-pileup short-read caller; ships models for Illumina, PacBio HiFi, ONT, and hybrid. Beats GATK on PacBio HiFi by ~2 % indel F1 with no parameter tuning. Won the precisionFDA Truth Challenge V2. [Poplin et al., 2018](https://doi.org/10.1038/nbt.4235)[^dv].
- **nf-core/sarek** ([docs](https://nf-co.re/sarek)) — Nextflow workflow that wraps the GATK Best Practices + Mutect2 + DeepVariant + Strelka2 + CNV (CNVkit, ASCAT, Control-FREEC) + SV (Manta, TIDDIT) + annotation (VEP / snpEff). Reproducible, containerised, the easiest path to a production-grade germline + somatic pipeline. [Hanssen et al., 2024](https://doi.org/10.12688/f1000research.151718.2)[^sarek].
- **nf-core/raredisease** ([docs](https://nf-co.re/raredisease)) — Aimed at clinical rare-disease pipelines: trio analysis, SV + STR + mtDNA + ROH, Exomiser/HPO ranking, MIP-compatible YAML. The default for clinical genomics groups using Nextflow.
- **Sentieon** ([site](https://www.sentieon.com)) — A commercial, bit-for-bit-equivalent rewrite of BWA + GATK in optimised C++; ~10× faster on the same inputs. License is per-genome or site. The pragmatic choice if you process >10 000 genomes / year.
- **Parabricks** ([site](https://docs.nvidia.com/clara/parabricks/)) — NVIDIA's GPU-accelerated GATK + DeepVariant + STAR + Mutect2. A genome in ~20 minutes on a single A100. The pragmatic choice if you have GPUs idle.
- **Strelka2** ([repo](https://github.com/Illumina/strelka)) — Illumina's tuned germline + somatic caller; particularly strong on somatic indels. Often paired with Mutect2 in ensemble. [Kim et al., 2018](https://doi.org/10.1038/s41592-018-0051-x)[^strelka].
- **Octopus** ([site](https://github.com/luntergroup/octopus)) — A Bayesian haplotype-based caller with built-in pedigree, polyclonal, and de novo modes. Smart, less mainstream. [Cooke et al., 2021](https://doi.org/10.1038/s41587-021-00861-3)[^octopus].

## Variant calling (long read)

- **PEPPER-Margin-DeepVariant** ([repo](https://github.com/kishwarshafin/pepper)) — The ONT-default pipeline; haplotype-aware DeepVariant on r10.4 nanopore data. Approaches HiFi accuracy on R10. [Shafin et al., 2021](https://doi.org/10.1038/s41592-021-01299-w)[^pepper].
- **Clair3** ([repo](https://github.com/HKU-BAL/Clair3)) — Lightweight neural-net caller for ONT and PacBio HiFi. Fast, low memory, multi-platform. [Zheng et al., 2022](https://doi.org/10.1038/s43588-022-00387-x)[^clair3].
- **nf-core/nanoseq** ([docs](https://nf-co.re/nanoseq)) — Nextflow workflow for ONT DNA / RNA / direct cDNA: basecalling (Dorado), alignment (minimap2), variant calling (Clair3 / Medaka), DE quantification.
- **EPI2ME (Labs)** ([site](https://labs.epi2me.io)) — Oxford Nanopore's official curated Nextflow workflows: wf-human-variation, wf-transcriptomes, wf-metagenomics. Production-quality for ONT-specific pipelines.
- **DeepVariant-LongReadOnly + WhatsHap** — For PacBio HiFi: DeepVariant in `--model_type=PACBIO` plus WhatsHap for phasing. The canonical HiFi pipeline. [Wenger et al., 2019](https://doi.org/10.1038/s41587-019-0217-9)[^hifi].

## RNA-seq (bulk)

- **nf-core/rnaseq** ([docs](https://nf-co.re/rnaseq)) — The canonical bulk RNA-seq pipeline: FastQC → Trim Galore → STAR / HISAT2 / Salmon → MarkDuplicates → QualiMap → RSeQC → dupRadar → Preseq → MultiQC. Outputs gene + transcript counts ready for DESeq2. Use unless you have a reason not to. [Ewels et al., 2020](https://doi.org/10.1038/s41587-020-0439-x)[^nfcore].
- **nf-core/rnafusion** ([docs](https://nf-co.re/rnafusion)) — Ensemble fusion calling: STAR-Fusion + Arriba + FusionCatcher + Pizzly + SQUID + AGFusion. The Pan-Cancer fusion analyses use this shape.
- **nf-core/rnasplice** ([docs](https://nf-co.re/rnasplice)) — Splicing-focused: rMATS + DEXSeq + SUPPA2 + edgeR diffSplice. Use when DE is not enough.
- **STAR-Fusion** ([repo](https://github.com/STAR-Fusion/STAR-Fusion)) — The fusion caller layered on STAR alignment; popular for clinical pipelines on the CTAT bundle. [Haas et al., 2019](https://doi.org/10.1186/s13059-019-1842-9)[^starfusion].
- **Arriba** ([repo](https://github.com/suhrig/arriba)) — Fast, sensitive fusion caller with built-in tumour filters; often the second tool in an ensemble. [Uhrig et al., 2021](https://doi.org/10.1101/gr.257246.119)[^arriba].
- **STAR + RSEM (manual)** — For when you want full control over a custom GTF or a non-standard organism. Slower than Salmon but interpretable.

## Single-cell

- **Cell Ranger** ([site](https://www.10xgenomics.com/support/software/cell-ranger)) — 10x Genomics's official pipeline. Demultiplex BCL → align (STAR) → barcode/UMI counting → cluster + DE summary. Easy, opinionated, slow. Required if you submit to 10x's CLOUD analysis. [Zheng et al., 2017](https://doi.org/10.1038/ncomms14049)[^10x].
- **STARsolo** ([docs](https://github.com/alexdobin/STAR/blob/master/docs/STARsolo.md)) — STAR's built-in scRNA quantifier; reproduces Cell Ranger to within rounding error in a fraction of the time. The pragmatic choice for at-scale processing.
- **alevin-fry** ([docs](https://alevin-fry.readthedocs.io)) — Salmon's single-cell stack; selective alignment + USA-mode quantification for spliced/unspliced/ambiguous in one pass. Ideal for RNA-velocity work. [He et al., 2022](https://doi.org/10.1038/s41592-022-01408-3)[^alevin].
- **nf-core/scrnaseq** ([docs](https://nf-co.re/scrnaseq)) — Nextflow scRNA workflow with Cell Ranger / STARsolo / alevin-fry as interchangeable backends, producing a uniformly-formatted MuData / h5ad.
- **scvi-tools workflows** ([docs](https://scvi-tools.org)) — Python ecosystem for probabilistic single-cell analysis: scVI, scANVI, totalVI, MultiVI, scArches, peakVI, destVI. The integration baseline modern atlas papers compare against. [Gayoso et al., 2022](https://doi.org/10.1038/s41587-021-01206-w)[^scvi].
- **Seurat v5** ([docs](https://satijalab.org/seurat/)) — The R-native single-cell stack; rectangular SCT v2 normalisation, BPCells on-disk matrices, Harmony / RPCA / Symphony integration. Familiar to most wet-lab biologists. [Hao et al., 2024](https://doi.org/10.1038/s41587-023-01767-y)[^seurat5].
- **scanpy** ([docs](https://scanpy.readthedocs.io)) — The Python single-cell stack; the AnnData container is now the field's de facto exchange format. [Wolf et al., 2018](https://doi.org/10.1186/s13059-017-1382-0)[^scanpy].
- **CellTypist** ([site](https://www.celltypist.org)) — Cross-dataset cell-type annotation by logistic regression over Tabula Sapiens-like references. [Domínguez Conde et al., 2022](https://doi.org/10.1126/science.abl5197)[^celltypist].

## Proteomics

- **FragPipe + MSFragger** ([site](https://fragpipe.nesvilab.org)) — Open-source, fast, accurate. Handles DDA, DIA, TMT, glyco, open-modification searches. The current default for high-throughput labs. [Yu et al., 2023](https://doi.org/10.1038/s41592-023-01837-8)[^fragpipe]; [Kong et al., 2017](https://doi.org/10.1038/nmeth.4256)[^msfragger].
- **MaxQuant** ([site](https://www.maxquant.org)) — The historic reference for label-free quantification; less competitive on speed but still trusted by reviewers and required for some downstream tools (Perseus). Windows-native; runs under mono / dotnet on Linux. [Cox & Mann, 2008](https://doi.org/10.1038/nbt.1511)[^maxquant].
- **DIA-NN** ([repo](https://github.com/vdemichev/DiaNN)) — The DIA workflow. Library-free or library-based; works on Orbitrap, timsTOF, ZenoTOF. Fast and accurate. Default for DIA in 2024. [Demichev et al., 2020](https://doi.org/10.1038/s41592-019-0638-x)[^diann].
- **Spectronaut** ([site](https://biognosys.com/software/spectronaut/)) — Commercial DIA tool; very polished; often the head-to-head comparator for DIA-NN.
- **MSstats** ([repo](https://github.com/Vitek-Lab/MSstats)) — The standard R package for protein-level differential expression from MS data. Wraps MaxQuant, FragPipe, DIA-NN outputs. [Choi et al., 2014](https://doi.org/10.1093/bioinformatics/btu305)[^msstats].
- **ProteomeTools** ([site](https://www.proteometools.org)) — A reference spectral library generated from ~330k synthetic peptides; useful for spectral-library DIA. [Zolg et al., 2017](https://doi.org/10.1038/nmeth.4153)[^proteometools].

## Metabolomics

- **XCMS** ([site](https://xcmsonline.scripps.edu)) / **xcms** (Bioconductor) — Peak picking, alignment, grouping for untargeted LC-MS. The classic stack. [Smith et al., 2006](https://doi.org/10.1021/ac051437y)[^xcms].
- **MZmine 3** ([site](http://mzmine.github.io)) — Java tool, GUI + headless; alternative to XCMS with better visualisation. [Schmid et al., 2023](https://doi.org/10.1038/s41587-023-01690-2)[^mzmine].
- **GNPS workflows** ([site](https://gnps.ucsd.edu)) — Cloud-hosted molecular networking, library search, dereplication. Mandatory for natural-products work. [Wang et al., 2016](https://doi.org/10.1038/nbt.3597)[^gnps].

## Multi-omics integration

- **MOFA+** ([docs](https://biofam.github.io/MOFA2/)) — Group-sparse Bayesian factor analysis; handles missing modalities; the canonical bulk multi-omics integration tool. [Argelaguet et al., 2020](https://doi.org/10.1186/s13059-020-02015-1)[^mofa].
- **muon** ([docs](https://muon.scverse.org)) — Python multimodal container built on AnnData (scverse). MuData = dict of AnnDatas + cross-modal pairings. The natural pairing for MOFA+, totalVI, MultiVI, GLUE. [Bredikhin et al., 2022](https://doi.org/10.1186/s13059-021-02577-8)[^muon].
- **Seurat WNN** ([docs](https://satijalab.org/seurat/articles/weighted_nearest_neighbor_analysis.html)) — Weighted nearest neighbour graphs across modalities; the R equivalent. [Hao et al., 2021](https://doi.org/10.1016/j.cell.2021.04.048)[^wnn].
- **totalVI / MultiVI** (scvi-tools) — Deep generative integration for CITE-seq (totalVI) and paired RNA + ATAC (MultiVI). [Gayoso et al., 2021](https://doi.org/10.1038/s41592-020-01050-x)[^totalvi]; [Ashuach et al., 2023](https://doi.org/10.1038/s41592-023-01909-9)[^multivi].
- **GLUE** ([repo](https://github.com/gao-lab/GLUE)) — Cross-modal integration of unpaired single-cell RNA + ATAC via a guidance graph. [Cao & Gao, 2022](https://doi.org/10.1038/s41587-022-01284-4)[^glue].
- **mixOmics / DIABLO** ([docs](http://mixomics.org)) — Sparse PLS-DA for supervised multi-block integration; R-based. [Singh et al., 2019](https://doi.org/10.1093/bioinformatics/bty1054)[^mixomics].

## Cohort-scale and clinical platforms

- **Hail** ([site](https://hail.is)) — Distributed Python framework on Spark for sample-by-variant matrix algebra. The Broad's chosen platform for gnomAD, UKB, AoU joint-genotyping. Mandatory for cohort-scale GWAS / VEP / annotation. [Hail Team, 2022](https://hail.is)[^hail].
- **Glow** ([site](https://projectglow.io)) — Databricks-based Hail alternative; native to Delta Lake. Used by Regeneron, FinnGen partners.
- **Terra / AnVIL** ([site](https://terra.bio)) — The cloud workspace bundling WDL workflows + Jupyter + secure data access for All of Us, GTEx, TOPMed. The future of controlled-access analysis. [Schatz et al., 2022](https://doi.org/10.1016/j.xgen.2021.100085)[^anvil].
- **DNAnexus / UKB-RAP** — The UK Biobank Research Analysis Platform; DNAnexus-hosted WDL + Spark + Jupyter. The required venue for UKB raw-data work.
- **cBioPortal** ([site](https://www.cbioportal.org)) — Cancer-cohort visualisation; ingest your VCF + clinical TSV and explore. [Gao et al., 2013](https://doi.org/10.1126/scisignal.2004088)[^cbio].

## Annotation

- **VEP** ([docs](https://www.ensembl.org/info/docs/tools/vep/)) — Ensembl's variant annotator; the canonical choice. Plugins for AlphaMissense, SpliceAI, REVEL, CADD, dbNSFP. [McLaren et al., 2016](https://doi.org/10.1186/s13059-016-0974-4)[^vep].
- **snpEff + SnpSift** ([site](http://pcingola.github.io/SnpEff/)) — Lighter-weight alternative; older but still in many production pipelines. [Cingolani et al., 2012](https://doi.org/10.4161/fly.19695)[^snpeff].
- **ANNOVAR** ([site](https://annovar.openbioinformatics.org)) — Long the dominant clinical annotator; still common. Perl-based; license required for commercial use. [Wang et al., 2010](https://doi.org/10.1093/nar/gkq603)[^annovar].
- **Nirvana** ([site](https://github.com/Illumina/Nirvana)) — Illumina's clinical-grade annotator behind their DRAGEN platform.

## Decision quick-reference

| You have | Use |
|---|---|
| Short-read germline WGS / WES, want production | nf-core/sarek (HaplotypeCaller + DeepVariant) |
| Short-read tumour-normal somatic | nf-core/sarek (Mutect2 + Strelka2 + Manta) |
| Trio / rare disease workup | nf-core/raredisease or GATK Best Practices + Exomiser |
| PacBio HiFi WGS | DeepVariant + WhatsHap |
| Oxford Nanopore WGS | PEPPER-Margin-DeepVariant or Clair3 |
| Bulk RNA-seq DE | nf-core/rnaseq → DESeq2 |
| Bulk RNA-seq fusion in tumours | nf-core/rnafusion (ensemble) |
| 10x scRNA-seq, simple | Cell Ranger |
| 10x scRNA-seq, at scale | STARsolo or alevin-fry inside nf-core/scrnaseq |
| Atlas integration across labs | scvi-tools (scVI / scANVI) |
| Cell-type annotation | CellTypist with Tabula Sapiens reference |
| DDA TMT proteomics | FragPipe + MSstats |
| DIA proteomics | DIA-NN |
| Untargeted LC-MS metabolomics | xcms (R) or MZmine 3, plus GNPS |
| Bulk multi-omics integration | MOFA+ |
| Single-cell multi-modal | muon + totalVI / MultiVI / GLUE |
| Population-scale joint genotyping / GWAS | Hail (Terra / AoU / UKB-RAP) |
| GPU farm available, want speed | Parabricks |
| Need bit-for-bit GATK compatibility but faster | Sentieon |

## References

[^gatk]: McKenna A, Hanna M, Banks E, et al. The Genome Analysis Toolkit. *Genome Res.* 2010;20:1297-1303.
[^bp]: DePristo MA, Banks E, Poplin R, et al. A framework for variation discovery and genotyping using next-generation DNA sequencing data. *Nat Genet.* 2011;43:491-498.
[^dv]: Poplin R, Chang P-C, Alexander D, et al. A universal SNP and small-indel variant caller using deep neural networks. *Nat Biotechnol.* 2018;36:983-987.
[^sarek]: Hanssen F, Garcia MU, Folkersen L, et al. Scalable and efficient DNA sequencing analysis on different compute infrastructures aided by Nextflow and nf-core/sarek. *F1000Res.* 2024;13:158.
[^strelka]: Kim S, Scheffler K, Halpern AL, et al. Strelka2: fast and accurate calling of germline and somatic variants. *Nat Methods.* 2018;15(8):591-594.
[^octopus]: Cooke DP, Wedge DC, Lunter G. A unified haplotype-based method for accurate and comprehensive variant calling. *Nat Biotechnol.* 2021;39:885-892.
[^pepper]: Shafin K, Pesout T, Chang P-C, et al. Haplotype-aware variant calling with PEPPER-Margin-DeepVariant enables high accuracy in nanopore long-reads. *Nat Methods.* 2021;18:1322-1332.
[^clair3]: Zheng Z, Li S, Su J, et al. Symphonizing pileup and full-alignment for deep learning-based long-read variant calling. *Nat Comput Sci.* 2022;2:797-803.
[^hifi]: Wenger AM, Peluso P, Rowell WJ, et al. Accurate circular consensus long-read sequencing improves variant detection and assembly of a human genome. *Nat Biotechnol.* 2019;37:1155-1162.
[^nfcore]: Ewels PA, Peltzer A, Fillinger S, et al. The nf-core framework for community-curated bioinformatics pipelines. *Nat Biotechnol.* 2020;38:276-278.
[^starfusion]: Haas BJ, Dobin A, Li B, et al. Accuracy assessment of fusion transcript detection via read-mapping and de novo fusion transcript assembly. *Genome Biol.* 2019;20:213.
[^arriba]: Uhrig S, Ellermann J, Walther T, et al. Accurate and efficient detection of gene fusions from RNA sequencing data. *Genome Res.* 2021;31(3):448-460.
[^10x]: Zheng GXY, Terry JM, Belgrader P, et al. Massively parallel digital transcriptional profiling of single cells. *Nat Commun.* 2017;8:14049.
[^alevin]: He D, Zakeri M, Sarkar H, et al. Alevin-fry unlocks rapid, accurate and memory-frugal quantification of single-cell RNA-seq data. *Nat Methods.* 2022;19:316-322.
[^scvi]: Gayoso A, Lopez R, Xing G, et al. A Python library for probabilistic analysis of single-cell omics data. *Nat Biotechnol.* 2022;40:163-166.
[^seurat5]: Hao Y, Stuart T, Kowalski MH, et al. Dictionary learning for integrative, multimodal and scalable single-cell analysis. *Nat Biotechnol.* 2024;42(2):293-304.
[^scanpy]: Wolf FA, Angerer P, Theis FJ. SCANPY: large-scale single-cell gene expression data analysis. *Genome Biol.* 2018;19:15.
[^celltypist]: Domínguez Conde C, Xu C, Jarvis LB, et al. Cross-tissue immune cell analysis reveals tissue-specific features in humans. *Science.* 2022;376:eabl5197.
[^fragpipe]: Yu F, Teo GC, Kong AT, et al. Analysis of DIA proteomics data using MSFragger-DIA and FragPipe computational platform. *Nat Methods.* 2023;20:1108-1112.
[^msfragger]: Kong AT, Leprevost FV, Avtonomov DM, et al. MSFragger: ultrafast and comprehensive peptide identification in mass spectrometry-based proteomics. *Nat Methods.* 2017;14:513-520.
[^maxquant]: Cox J, Mann M. MaxQuant enables high peptide identification rates. *Nat Biotechnol.* 2008;26:1367-1372.
[^diann]: Demichev V, Messner CB, Vernardis SI, et al. DIA-NN: neural networks and interference correction enable deep proteome coverage in high throughput. *Nat Methods.* 2020;17:41-44.
[^msstats]: Choi M, Chang C-Y, Clough T, et al. MSstats: an R package for statistical analysis of quantitative mass spectrometry-based proteomic experiments. *Bioinformatics.* 2014;30:2524-2526.
[^proteometools]: Zolg DP, Wilhelm M, Schnatbaum K, et al. Building ProteomeTools based on a complete synthetic human proteome. *Nat Methods.* 2017;14(3):259-262.
[^xcms]: Smith CA, Want EJ, O'Maille G, et al. XCMS: processing mass spectrometry data for metabolite profiling. *Anal Chem.* 2006;78:779-787.
[^mzmine]: Schmid R, Heuckeroth S, Korf A, et al. Integrative analysis of multimodal mass spectrometry data in MZmine 3. *Nat Biotechnol.* 2023;41:447-449.
[^gnps]: Wang M, Carver JJ, Phelan VV, et al. Sharing and community curation of mass spectrometry data with GNPS. *Nat Biotechnol.* 2016;34:828-837.
[^mofa]: Argelaguet R, Arnol D, Bredikhin D, et al. MOFA+: a statistical framework for comprehensive integration of multi-modal single-cell data. *Genome Biol.* 2020;21:111.
[^muon]: Bredikhin D, Kats I, Stegle O. MUON: multimodal omics analysis framework. *Genome Biol.* 2022;23:42.
[^wnn]: Hao Y, Hao S, Andersen-Nissen E, et al. Integrated analysis of multimodal single-cell data. *Cell.* 2021;184:3573-3587.e29.
[^totalvi]: Gayoso A, Steier Z, Lopez R, et al. Joint probabilistic modeling of single-cell multi-omic data with totalVI. *Nat Methods.* 2021;18:272-282.
[^multivi]: Ashuach T, Gabitto MI, Koodli RV, et al. MultiVI: deep generative model for the integration of multimodal data. *Nat Methods.* 2023;20:1222-1231.
[^glue]: Cao Z-J, Gao G. Multi-omics single-cell data integration and regulatory inference with graph-linked embedding. *Nat Biotechnol.* 2022;40:1458-1466.
[^mixomics]: Singh A, Shannon CP, Gautier B, et al. DIABLO: an integrative approach for identifying key molecular drivers from multi-omics assays. *Bioinformatics.* 2019;35:3055-3062.
[^hail]: Hail Team. Hail 0.2. <https://hail.is>.
[^anvil]: Schatz MC, Philippakis AA, Afgan E, et al. Inverting the model of genomics data sharing with the NHGRI Genomic Data Science Analysis, Visualization, and Informatics Lab-space (AnVIL). *Cell Genom.* 2022;2(1):100085.
[^cbio]: Gao J, Aksoy BA, Dogrusoz U, et al. Integrative analysis of complex cancer genomics and clinical profiles using the cBioPortal. *Sci Signal.* 2013;6(269):pl1.
[^vep]: McLaren W, Gil L, Hunt SE, et al. The Ensembl Variant Effect Predictor. *Genome Biol.* 2016;17:122.
[^snpeff]: Cingolani P, Platts A, Wang LL, et al. A program for annotating and predicting the effects of single nucleotide polymorphisms. *Fly (Austin).* 2012;6(2):80-92.
[^annovar]: Wang K, Li M, Hakonarson H. ANNOVAR: functional annotation of genetic variants from high-throughput sequencing data. *Nucleic Acids Res.* 2010;38(16):e164.

## Where to next

[Databases](databases.md) — the knowledge bases that turn variant calls into clinical interpretations.
