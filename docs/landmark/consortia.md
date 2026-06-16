# Consortia & atlases

> The collaborations that produced most of the reference data, reference standards, and reference papers the rest of the handbook keeps citing.

This page is the curated short list — what each consortium did, when, and the flagship publication. Most of these are still active and still publishing.

## Foundational reference-building consortia

### Human Genome Project (HGP)

- **Years.** 1990–2003.
- **Lead.** Public-funded international consortium; coordinated by the NIH NHGRI, the US DOE, the Wellcome Trust, and partners across the UK, Japan, France, Germany, and China.
- **What they produced.** The first human reference assembly (build 35, 2003), publicly released.
- **Flagship paper.** International Human Genome Sequencing Consortium, *Nature* 2001 (draft); 2004 (finished)[^hgp].
- **Why it still matters.** Set the open-publication norm (the Bermuda Principles) that every later consortium follows.

### Celera / Venter genome

- **Years.** 1998–2001.
- **What they produced.** A whole-genome shotgun assembly published in parallel with the HGP draft.
- **Flagship paper.** Venter et al., *Science* 2001[^venter].
- **Why it still matters.** Validated whole-genome shotgun assembly as feasible at scale.

### T2T Consortium

- **Years.** 2017–present.
- **What they produced.** **CHM13** — the first telomere-to-telomere, gap-free human assembly, published 2022. Resolved centromeres, acrocentric short arms, and segmental-duplication regions invisible to previous builds.
- **Flagship paper.** Nurk et al., *Science* 2022[^t2t].
- **Why it still matters.** Adds ~200 Mb of sequence and ~2,000 protein-coding genes to GRCh38. Becoming the default reference in new pipelines.

### Human Pangenome Reference Consortium (HPRC)

- **Years.** 2019–present.
- **What they produced.** A draft pangenome from 47 diverse haplotypes published 2023; 350-genome target.
- **Flagship paper.** Liao et al., *Nature* 2023[^hprc].
- **Why it still matters.** Pangenome graph references (PGGB, Minigraph-Cactus) capture variation that any single linear reference cannot.

## Population-variation consortia

### 1000 Genomes Project

- **Years.** 2008–2015.
- **What they produced.** Open low-coverage WGS for 2,504 individuals across 26 populations; landmark variant catalogue.
- **Flagship paper.** 1000 Genomes Project Consortium, *Nature* 2015[^1kg].
- **Why it still matters.** The default reference panel for imputation in the pre-TOPMed era; still used in many ancestry-inference pipelines.

### gnomAD (Genome Aggregation Database)

- **Years.** 2014–present (originally ExAC).
- **What they produced.** Aggregated AFs from > 800k exomes + genomes (v4, 2024); gene-level constraint metrics; SV catalogue.
- **Flagship paper.** Karczewski et al., *Nature* 2020[^gnomad]; Chen et al., *Nature* 2024[^gnomad4].
- **Why it still matters.** The dominant population-frequency reference for rare-disease and clinical genomics.

### TOPMed

- **Years.** 2014–present.
- **What they produced.** 132k+ diverse-ancestry WGS; the TOPMed Imputation Server; the Bravo browser.
- **Flagship paper.** Taliun et al., *Nature* 2021[^topmed].
- **Why it still matters.** Improved coverage of African and Hispanic ancestries; widely-used imputation panel.

## Functional-genomics consortia

### ENCODE

- **Years.** 2003–present.
- **What they produced.** Genome-wide functional annotation: ChIP-seq, ATAC-seq, DNase-seq, RNA-seq across hundreds of cell lines + tissues.
- **Flagship paper.** ENCODE Project Consortium, *Nature* 2012[^encode]; phase 4 update Moore et al., *Nature* 2020[^encode_phase4].
- **Why it still matters.** Reference regulatory-element catalogue; the gold-standard track set for variant-effect prediction (Enformer / Borzoi training).

### Roadmap Epigenomics

- **Years.** 2008–2015.
- **What they produced.** Reference epigenomes (histone marks, DNA methylation, DNase) for 111 primary tissues / cell types.
- **Flagship paper.** Roadmap Epigenomics Consortium, *Nature* 2015[^roadmap].
- **Why it still matters.** Primary-tissue epigenome reference complement to ENCODE's cell-line bias.

### 4D Nucleome (4DN)

- **Years.** 2015–present.
- **What they produced.** Multi-scale 3D genome organisation across cell types: Hi-C, Micro-C, SPRITE, imaging.
- **Flagship paper.** Dekker et al., *Nature* 2017[^4dn]; Reiff et al., *Nature* 2022[^4dn_portal].
- **Why it still matters.** Reference 3D contact maps used by every genome-organisation paper.

### GTEx (Genotype-Tissue Expression)

- **Years.** 2010–2021 (v8 final release); ongoing analysis.
- **What they produced.** RNA-seq from 54 tissues across 948 donors; per-tissue eQTLs; reference tissue-expression atlas.
- **Flagship paper.** GTEx Consortium, *Science* 2020 (v8)[^gtex].
- **Why it still matters.** The reference tissue-expression atlas. Essentially every paper claiming a gene is "expressed in tissue X" cites GTEx.

## Cancer consortia

### TCGA (The Cancer Genome Atlas)

- **Years.** 2006–2018.
- **What they produced.** Multi-omics (WGS / WES / RNA / methylation / RPPA) on 11,000+ tumours across 33 cancer types.
- **Flagship papers.** Cancer Genome Atlas Research Network — multiple disease-specific (e.g. GBM 2008[^tcga_gbm], BRCA 2012[^tcga_brca]); Pan-Cancer Atlas synthesis 2018[^tcga_pancan].
- **Why it still matters.** The reference cancer-genomics dataset; still the basis for most pan-cancer ML.

### PCAWG (Pan-Cancer Analysis of Whole Genomes)

- **Years.** 2015–2020.
- **What they produced.** WGS reanalysis of 2,658 cancers across 38 types; structural variant + non-coding driver catalogue.
- **Flagship paper.** ICGC/TCGA PCAWG Consortium, *Nature* 2020[^pcawg].
- **Why it still matters.** Whole-genome (not just exome) cancer catalogue; revealed non-coding drivers.

### CPTAC (Clinical Proteomic Tumor Analysis Consortium)

- **Years.** 2011–present.
- **What they produced.** Proteo-genomic + phospho-proteomic profiling of TCGA-paired and CPTAC-3 tumour cohorts.
- **Flagship paper.** Edwards et al., *J Proteome Res* 2015[^cptac]; per-cancer Cell papers thereafter.
- **Why it still matters.** The reference for proteo-genomic integration; pioneered standard proteomics pipelines for translational research.

### ICGC-ARGO (International Cancer Genome Consortium — Accelerating Research in Genomic Oncology)

- **Years.** 2018–present (successor to ICGC).
- **What they produced.** 100,000-patient target with whole-genome + clinical follow-up.
- **Why it still matters.** International cancer cohort scaling beyond TCGA.

### Cancer Cell Line Encyclopedia (CCLE) / DepMap

- **Years.** 2008–present.
- **What they produced.** Genomic, transcriptomic, and CRISPR-essentiality profiling of >1,000 cancer cell lines.
- **Flagship paper.** Ghandi et al., *Nature* 2019[^ccle]; Tsherniak et al., *Cell* 2017 (DepMap)[^depmap].
- **Why it still matters.** Reference for genotype-to-drug-sensitivity studies and cancer-dependency mapping.

## Single-cell consortia

### Human Cell Atlas (HCA)

- **Years.** 2016–present.
- **What they produced.** Tissue-by-tissue reference atlases (lung, gut, kidney, immune, developmental, etc.). > 50 million cells profiled.
- **Flagship paper.** Regev et al., *eLife* 2017[^hca]; tissue flagship papers thereafter.
- **Why it still matters.** Reference atlas for cell-type annotation transfer.

### HuBMAP (Human BioMolecular Atlas Program)

- **Years.** 2018–present.
- **What they produced.** Spatial + single-cell multi-modal atlases of healthy human tissues.
- **Flagship paper.** Snyder et al., *Nature* 2019[^hubmap].
- **Why it still matters.** Pairs molecular data with spatial / imaging modalities at organ scale.

### HTAN (Human Tumour Atlas Network)

- **Years.** 2018–present.
- **What they produced.** Multi-modal (sc + spatial + imaging + bulk) atlases of tumour evolution.
- **Flagship paper.** Rozenblatt-Rosen et al., *Cell* 2020[^htan].
- **Why it still matters.** The HCA equivalent for cancer.

### Tabula Sapiens / Tabula Muris

- **Years.** 2018–present (Tabula Muris); 2022 (Tabula Sapiens).
- **What they produced.** 500k-cell pan-tissue reference single-cell atlases for human and mouse.
- **Flagship paper.** Tabula Sapiens Consortium, *Science* 2022[^tab_sap].
- **Why it still matters.** Multi-tissue reference for transfer learning.

### CZ CELLxGENE

- **Years.** 2020–present.
- **What they produced.** Aggregated CELLxGENE Discover collection: > 100M curated cells in AnnData; the CZ CELL Census.
- **Flagship paper.** Megill et al., *bioRxiv* 2021[^cellxgene].
- **Why it still matters.** Single largest open-curated single-cell dataset; underwrites Universal Cell Embedding and other foundation models.

## Population-biobank consortia

### UK Biobank

- **Years.** 2006–present (genotyping + imaging at scale 2017+).
- **What they produced.** Genotype + imputation + WES + WGS + imaging + phenotypes for ~500,000 UK adults.
- **Flagship paper.** Bycroft et al., *Nature* 2018[^ukb].
- **Why it still matters.** The largest-impact open biobank; nearly every modern GWAS or PRS cohort study uses it.

### All of Us

- **Years.** 2018–present.
- **What they produced.** Target 1M diverse-ancestry participants; WGS + EHR + survey + wearables.
- **Flagship paper.** All of Us Research Program Investigators, *N Engl J Med* 2019[^aou].
- **Why it still matters.** Better ancestry diversity than UKB; US health-system data linkage.

### MVP (Million Veteran Program)

- **Years.** 2011–present.
- **What they produced.** ~1M veterans with genotyping + EHR linkage.
- **Flagship paper.** Gaziano et al., *J Clin Epidemiol* 2016[^mvp].
- **Why it still matters.** Large, longitudinally-followed US cohort with rich health-system data.

### FinnGen

- **Years.** 2017–present.
- **What they produced.** Population-isolated Finnish cohort, ~500k genotyped + EHR-linked.
- **Flagship paper.** Kurki et al., *Nature* 2023[^finngen].
- **Why it still matters.** Finnish population isolate enriches enrichment of low-frequency disease alleles.

### Biobank Japan (BBJ), Estonian Biobank, China Kadoorie, etc.

- **Why they matter.** Non-European biobanks essential for cross-ancestry GWAS + PRS portability.

## Microbiome consortia

### Human Microbiome Project (HMP), iHMP

- **Years.** HMP 2007–2012; iHMP 2014–2019.
- **What they produced.** Reference 16S + shotgun microbiomes across body sites + longitudinal disease cohorts.
- **Flagship paper.** Human Microbiome Project Consortium, *Nature* 2012[^hmp]; iHMP papers in *Cell* / *Nature* across 2019.
- **Why it still matters.** Reference body-site community composition.

### Earth Microbiome Project

- **Years.** 2010–present.
- **What they produced.** ~30,000 environmental + host-associated 16S samples standardised under common protocol.
- **Flagship paper.** Thompson et al., *Nature* 2017[^emp].
- **Why it still matters.** The global-scale microbial diversity reference.

## Variant-curation consortia

### ClinGen

- See [Variant & gene databases → ClinGen](databases.md#clingen).
- **Why it still matters.** Operationalises the ACMG/AMP framework via expert-panel curation.

### Matchmaker Exchange

- **Years.** 2014–present.
- **What they produced.** Federated platform connecting rare-disease patient databases for variant + phenotype matching.
- **Flagship paper.** Sobreira et al., *Hum Mutat* 2015[^matchmaker].
- **Why it still matters.** Diagnostic-odyssey resolution for rare-disease N=1 candidates.

## Benchmark consortia

### Genome in a Bottle (GIAB)

- **Years.** 2012–present.
- **What they produced.** High-confidence benchmark variants + regions for HG001-HG007 reference samples (Ashkenazi trio, Han Chinese trio, others).
- **Flagship paper.** Zook et al., *Nat Biotechnol* 2014[^giab].
- **Why it still matters.** The gold-standard truth set for every variant-caller benchmark.

### PrecisionFDA Challenges

- **Why it still matters.** FDA-hosted community benchmarks for clinical-grade variant calling and AI/ML evaluation.

## How to read this page

When you encounter a paper that says "HCA's Tabula Sapiens annotation transferred via scANVI" or "stratified by UKB ancestry PC1-5", this catalogue lets you decode what each name means and where the data lives. Most chapter references trace back to one of these consortia. If a downstream tool you use looks impressive but isn't trained on data from one of these — read its training section twice.

## References

[^hgp]: International Human Genome Sequencing Consortium. Initial sequencing and analysis of the human genome. *Nature*. 2001;409:860-921. [doi:10.1038/35057062](https://doi.org/10.1038/35057062)
[^venter]: Venter JC, Adams MD, Myers EW, et al. The sequence of the human genome. *Science*. 2001;291:1304-1351. [doi:10.1126/science.1058040](https://doi.org/10.1126/science.1058040)
[^t2t]: Nurk S, Koren S, Rhie A, et al. The complete sequence of a human genome. *Science*. 2022;376:44-53. [doi:10.1126/science.abj6987](https://doi.org/10.1126/science.abj6987)
[^hprc]: Liao WW, Asri M, Ebler J, et al. A draft human pangenome reference. *Nature*. 2023;617:312-324. [doi:10.1038/s41586-023-05896-x](https://doi.org/10.1038/s41586-023-05896-x)
[^1kg]: 1000 Genomes Project Consortium. A global reference for human genetic variation. *Nature*. 2015;526:68-74. [doi:10.1038/nature15393](https://doi.org/10.1038/nature15393)
[^gnomad]: Karczewski KJ, Francioli LC, Tiao G, et al. *Nature*. 2020;581:434-443. [doi:10.1038/s41586-020-2308-7](https://doi.org/10.1038/s41586-020-2308-7)
[^gnomad4]: Chen S, Francioli LC, Goodrich JK, et al. A genomic mutational constraint map using variation in 76,156 human genomes. *Nature*. 2024;625:92-100. [doi:10.1038/s41586-023-06045-0](https://doi.org/10.1038/s41586-023-06045-0)
[^topmed]: Taliun D, Harris DN, Kessler MD, et al. Sequencing of 53,831 diverse genomes from the NHLBI TOPMed Program. *Nature*. 2021;590:290-299. [doi:10.1038/s41586-021-03205-y](https://doi.org/10.1038/s41586-021-03205-y)
[^encode]: ENCODE Project Consortium. An integrated encyclopedia of DNA elements in the human genome. *Nature*. 2012;489:57-74. [doi:10.1038/nature11247](https://doi.org/10.1038/nature11247)
[^encode_phase4]: Moore JE, Purcaro MJ, Pratt HE, et al. Expanded encyclopaedias of DNA elements in the human and mouse genomes. *Nature*. 2020;583:699-710. [doi:10.1038/s41586-020-2493-4](https://doi.org/10.1038/s41586-020-2493-4)
[^roadmap]: Roadmap Epigenomics Consortium. Integrative analysis of 111 reference human epigenomes. *Nature*. 2015;518:317-330. [doi:10.1038/nature14248](https://doi.org/10.1038/nature14248)
[^4dn]: Dekker J, Belmont AS, Guttman M, et al. The 4D nucleome project. *Nature*. 2017;549:219-226. [doi:10.1038/nature23884](https://doi.org/10.1038/nature23884)
[^4dn_portal]: Reiff SB, Schroeder AJ, Kırlı K, et al. The 4D Nucleome Data Portal as a resource for searching and visualizing curated nucleomics data. *Nat Commun.* 2022;13:2365. [doi:10.1038/s41467-022-29697-4](https://doi.org/10.1038/s41467-022-29697-4)
[^gtex]: GTEx Consortium. The GTEx Consortium atlas of genetic regulatory effects across human tissues. *Science*. 2020;369:1318-1330. [doi:10.1126/science.aaz1776](https://doi.org/10.1126/science.aaz1776)
[^tcga_gbm]: Cancer Genome Atlas Research Network. Comprehensive genomic characterization defines human glioblastoma genes and core pathways. *Nature*. 2008;455:1061-1068. [doi:10.1038/nature07385](https://doi.org/10.1038/nature07385)
[^tcga_brca]: Cancer Genome Atlas Network. Comprehensive molecular portraits of human breast tumours. *Nature*. 2012;490:61-70. [doi:10.1038/nature11412](https://doi.org/10.1038/nature11412)
[^tcga_pancan]: Hoadley KA, Yau C, Hinoue T, et al. Cell-of-origin patterns dominate the molecular classification of 10,000 tumors from 33 types of cancer. *Cell*. 2018;173:291-304. [doi:10.1016/j.cell.2018.03.022](https://doi.org/10.1016/j.cell.2018.03.022)
[^pcawg]: ICGC/TCGA Pan-Cancer Analysis of Whole Genomes Consortium. Pan-cancer analysis of whole genomes. *Nature*. 2020;578:82-93. [doi:10.1038/s41586-020-1969-6](https://doi.org/10.1038/s41586-020-1969-6)
[^cptac]: Edwards NJ, Oberti M, Thangudu RR, et al. The CPTAC Data Portal. *J Proteome Res.* 2015;14:2707-2713. [doi:10.1021/pr501254j](https://doi.org/10.1021/pr501254j)
[^ccle]: Ghandi M, Huang FW, Jané-Valbuena J, et al. Next-generation characterization of the Cancer Cell Line Encyclopedia. *Nature*. 2019;569:503-508. [doi:10.1038/s41586-019-1186-3](https://doi.org/10.1038/s41586-019-1186-3)
[^depmap]: Tsherniak A, Vazquez F, Montgomery PG, et al. Defining a cancer dependency map. *Cell*. 2017;170:564-576. [doi:10.1016/j.cell.2017.06.010](https://doi.org/10.1016/j.cell.2017.06.010)
[^hca]: Regev A, Teichmann SA, Lander ES, et al. The Human Cell Atlas. *eLife*. 2017;6:e27041. [doi:10.7554/eLife.27041](https://doi.org/10.7554/eLife.27041)
[^hubmap]: HuBMAP Consortium. The human body at cellular resolution: the NIH Human Biomolecular Atlas Program. *Nature*. 2019;574:187-192. [doi:10.1038/s41586-019-1629-x](https://doi.org/10.1038/s41586-019-1629-x)
[^htan]: Rozenblatt-Rosen O, Regev A, Oberdoerffer P, et al. The Human Tumor Atlas Network. *Cell*. 2020;181:236-249. [doi:10.1016/j.cell.2020.03.053](https://doi.org/10.1016/j.cell.2020.03.053)
[^tab_sap]: Tabula Sapiens Consortium. The Tabula Sapiens: a multiple-organ, single-cell transcriptomic atlas of humans. *Science*. 2022;376:eabl4896. [doi:10.1126/science.abl4896](https://doi.org/10.1126/science.abl4896)
[^cellxgene]: Megill C, Martin B, Weaver C, et al. cellxgene. *bioRxiv*. 2021. [doi:10.1101/2021.04.05.438318](https://doi.org/10.1101/2021.04.05.438318)
[^ukb]: Bycroft C, Freeman C, Petkova D, et al. The UK Biobank resource with deep phenotyping and genomic data. *Nature*. 2018;562:203-209. [doi:10.1038/s41586-018-0579-z](https://doi.org/10.1038/s41586-018-0579-z)
[^aou]: All of Us Research Program Investigators. The "All of Us" Research Program. *N Engl J Med*. 2019;381:668-676. [doi:10.1056/NEJMsr1809937](https://doi.org/10.1056/NEJMsr1809937)
[^mvp]: Gaziano JM, Concato J, Brophy M, et al. Million Veteran Program. *J Clin Epidemiol*. 2016;70:214-223. [doi:10.1016/j.jclinepi.2015.09.016](https://doi.org/10.1016/j.jclinepi.2015.09.016)
[^finngen]: Kurki MI, Karjalainen J, Palta P, et al. FinnGen provides genetic insights from a well-phenotyped isolated population. *Nature*. 2023;613:508-518. [doi:10.1038/s41586-022-05473-8](https://doi.org/10.1038/s41586-022-05473-8)
[^hmp]: Human Microbiome Project Consortium. Structure, function and diversity of the healthy human microbiome. *Nature*. 2012;486:207-214. [doi:10.1038/nature11234](https://doi.org/10.1038/nature11234)
[^emp]: Thompson LR, Sanders JG, McDonald D, et al. A communal catalogue reveals Earth's multiscale microbial diversity. *Nature*. 2017;551:457-463. [doi:10.1038/nature24621](https://doi.org/10.1038/nature24621)
[^matchmaker]: Sobreira N, Schiettecatte F, Valle D, Hamosh A. GeneMatcher: A matching tool for connecting investigators with an interest in the same gene. *Hum Mutat*. 2015;36:928-930. [doi:10.1002/humu.22844](https://doi.org/10.1002/humu.22844)
[^giab]: Zook JM, Chapman B, Wang J, et al. Integrating human sequence data sets provides a resource of benchmark SNP and indel genotype calls. *Nat Biotechnol*. 2014;32:246-251. [doi:10.1038/nbt.2835](https://doi.org/10.1038/nbt.2835)

## Where to next

That closes the Landmark-work section. Loop back to [Genomics](../genomics/index.md), [Single-cell](../single-cell/index.md), or [Multi-omics](../multi-omics/index.md) and notice how almost every chapter cites at least one consortium on this page.
