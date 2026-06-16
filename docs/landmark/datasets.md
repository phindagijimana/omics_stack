# Reference datasets

> The public datasets that anchor modern multi-omics method development. For each: scale, modalities, access model, citation, URL, and "use it for".

These are the cohorts your reviewer expects you to know. Method papers benchmark on them; you should too.

## Cancer

| Dataset | Year | Lead | Scale | Modalities | Access | Reference |
|---|---|---|---|---|---|---|
| **TCGA** | 2006 | NCI/NHGRI | ~11 000 tumours, 33 types | WGS/WES/RNA-seq/450k/RPPA/clinical | Open + dbGaP controlled | [Weinstein et al., 2013](https://doi.org/10.1038/ng.2764)[^tcga] |
| **PCAWG** | 2015 | ICGC/TCGA | 2 658 WGS pairs, 38 types | WGS + matched RNA-seq subset | Open via ICGC ARGO, controlled raw | [PCAWG Consortium, 2020](https://doi.org/10.1038/s41586-020-1969-6)[^pcawg] |
| **ICGC ARGO** | 2020 | ICGC | ~100 000 donors planned | WGS/WES/RNA/methylation/clinical | Application | [Zhang et al., 2019](https://doi.org/10.1038/s41586-019-1238-8)[^argo] |
| **CPTAC** | 2011 | NCI | ~3 000 tumours across 10+ cancers | WES + RNA-seq + proteomics + phosphoproteomics | Open (PDC + GDC) | [Edwards et al., 2015](https://doi.org/10.1021/pr501254j)[^cptac] |
| **GENIE (AACR)** | 2015 | AACR | ~190 000 samples | Targeted panels + clinical | Open via cBioPortal | [Consortium AACR Project GENIE, 2017](https://doi.org/10.1158/2159-8290.CD-17-0151)[^genie] |
| **MSK-IMPACT** | 2017 | MSKCC | ~10 000 patients (initial paper) | Targeted DNA + clinical | Open on cBioPortal | [Zehir et al., 2017](https://doi.org/10.1038/nm.4333)[^impact] |

**Use it for**: cancer-genomics method validation, pan-cancer biomarker discovery, mutational signature extraction, multi-omics integration benchmarks. TCGA is the canonical starting point. CPTAC is the only large public cohort with matched MS-proteomics — irreplaceable for proteogenomics work.

Portals: TCGA / CPTAC live on the [GDC](https://portal.gdc.cancer.gov) and [PDC](https://pdc.cancer.gov). cBioPortal ([cbioportal.org](https://www.cbioportal.org)) is the canonical exploration interface. ICGC ARGO data is at [platform.icgc-argo.org](https://platform.icgc-argo.org).

## Population genomics and biobanks

| Dataset | Year | Lead | Scale | Modalities | Access | Reference |
|---|---|---|---|---|---|---|
| **gnomAD v4** | 2024 | Broad | 807 162 individuals (730k exomes + 77k genomes) | Exome + genome variant frequencies | Open aggregate | [Chen et al., 2024](https://doi.org/10.1038/s41586-023-06045-0)[^gnomad4] |
| **TOPMed** | 2014 | NHLBI | ~180 000 WGS (Freeze 8) | WGS + phenotype | Application via dbGaP | [Taliun et al., 2021](https://doi.org/10.1038/s41586-021-03205-y)[^topmed] |
| **1000 Genomes Phase 3** | 2008 | International | 2 504 samples, 26 populations | WGS, low/high coverage | Open | [1000 Genomes Project, 2015](https://doi.org/10.1038/nature15393)[^kgp] |
| **HGDP** | 1991 | CEPH | 929 individuals, 54 populations | WGS (high coverage 2020) | Open | [Bergström et al., 2020](https://doi.org/10.1126/science.aay5012)[^hgdp] |
| **HGSVC** | 2016 | International | ~64 phased assemblies | Long-read WGS + SV catalogues | Open | [Ebert et al., 2021](https://doi.org/10.1126/science.abf7117)[^hgsvc] |
| **UK Biobank** | 2006 | UK | ~500 000 participants; 500k exomes, 500k genomes | Genome + imaging + EHR + lifestyle | Application + fee | [Bycroft et al., 2018](https://doi.org/10.1038/s41586-018-0579-z)[^ukb] |
| **All of Us** | 2018 | NIH | ~1 000 000 target; >250k WGS as of 2024 | WGS + EHR + survey + wearable | Tiered (Public/Registered/Controlled) | [All of Us Research Program, 2019](https://doi.org/10.1056/NEJMsr1809937)[^aou] |
| **Million Veteran Program** | 2011 | VA | ~1 000 000 | Genotype + EHR + survey | Application (VA researchers + partners) | [Gaziano et al., 2016](https://doi.org/10.1016/j.jclinepi.2015.09.016)[^mvp] |
| **FinnGen** | 2017 | Finnish Biobanks | ~520 000 (R12, 2024) | Genotype + EHR | Application | [Kurki et al., 2023](https://doi.org/10.1038/s41586-022-05473-8)[^finngen] |
| **BioBank Japan (BBJ)** | 2003 | RIKEN/U Tokyo | ~270 000 | Genotype + clinical | Application | [Nagai et al., 2017](https://doi.org/10.1016/j.je.2016.12.005)[^bbj] |
| **Estonian Biobank** | 2000 | U Tartu | ~210 000 | Genotype + EHR | Application | [Leitsalu et al., 2015](https://doi.org/10.1093/ije/dyt268)[^est] |

**Use it for**: population AF lookup (gnomAD), GWAS / PRS construction (UKB / FinnGen / BBJ / MVP), ancestry-aware QC (1000G / HGDP), structural variant discovery (HGSVC). gnomAD v4 is your default AF resource for clinical interpretation as of 2024 — superseding ExAC and gnomAD v2.

Portals: [gnomad.broadinstitute.org](https://gnomad.broadinstitute.org), [topmed.nhlbi.nih.gov](https://topmed.nhlbi.nih.gov), [internationalgenome.org](https://www.internationalgenome.org), [ukbiobank.ac.uk](https://www.ukbiobank.ac.uk), [allofus.nih.gov](https://allofus.nih.gov), [finngen.fi](https://www.finngen.fi).

## Functional genomics

| Dataset | Year | Lead | Scale | Modalities | Access | Reference |
|---|---|---|---|---|---|---|
| **GTEx v8** | 2010 | NIH Common Fund | 17 382 samples, 948 donors, 54 tissues | bulk RNA-seq + WGS + eQTL | Open summary, dbGaP raw | [GTEx Consortium, 2020](https://doi.org/10.1126/science.aaz1776)[^gtex] |
| **ENCODE v4** | 2003 | NHGRI | >18 000 experiments | ChIP-seq / ATAC / RNA-seq / Hi-C / WGBS across cell types | Open | [Moore et al., 2020](https://doi.org/10.1038/s41586-020-2493-4)[^encode] |
| **Roadmap Epigenomics** | 2008 | NIH | 111 reference epigenomes | ChIP / DNase / WGBS / RNA | Open | [Roadmap Epigenomics Consortium, 2015](https://doi.org/10.1038/nature14248)[^roadmap] |
| **4D Nucleome (4DN)** | 2015 | NIH | ~2 000 Hi-C / Micro-C / SPRITE experiments | 3D genome assays | Open | [Dekker et al., 2017](https://doi.org/10.1038/nature23884)[^fourdn] |
| **PsychENCODE** | 2015 | NIH | ~2 000 brain samples | RNA-seq + ATAC + WGS | Open + controlled | [Akbarian et al., 2015](https://doi.org/10.1038/nn.4156)[^psychencode] |

**Use it for**: cell-type-specific eQTL annotation (GTEx), regulatory-element annotation and enhancer-gene linking (ENCODE / Roadmap), 3D-genome organisation (4DN). GTEx is the canonical bulk-tissue expression resource; if you're saying "this gene is expressed in liver", you should cite the GTEx tissue-specific TPM.

Portals: [gtexportal.org](https://gtexportal.org), [encodeproject.org](https://www.encodeproject.org), [4dnucleome.org](https://www.4dnucleome.org).

## Single-cell and spatial atlases

| Dataset | Year | Lead | Scale | Modalities | Access | Reference |
|---|---|---|---|---|---|---|
| **Human Cell Atlas (HCA)** | 2016 | International | tens of millions of cells | scRNA-seq + multiome + spatial | Open via DCP / CELLxGENE | [Regev et al., 2017](https://doi.org/10.7554/eLife.27041)[^hca] |
| **Tabula Sapiens** | 2022 | CZ Biohub | 483 152 cells, 24 tissues, 15 donors | scRNA-seq (SS2 + 10x) | Open | [Tabula Sapiens Consortium, 2022](https://doi.org/10.1126/science.abl4896)[^tabula] |
| **HuBMAP** | 2018 | NIH Common Fund | ~10 000 datasets | scRNA / snRNA / IMC / CODEX / MALDI-MSI | Open | [HuBMAP Consortium, 2019](https://doi.org/10.1038/s41586-019-1629-x)[^hubmap] |
| **HTAN** | 2018 | NCI | ~10 cancer atlases | Single-cell + spatial + bulk multi-omics | Open via HTAN portal | [Rozenblatt-Rosen et al., 2020](https://doi.org/10.1016/j.cell.2020.03.053)[^htan] |
| **CELLxGENE Census** | 2022 | CZI | >100 million cells, harmonised | scRNA-seq from many studies | Open | [CZI Single-Cell Biology Program et al., 2023](https://doi.org/10.1101/2023.10.30.563174)[^cellxgene] |
| **Allen Brain Cell Atlas (whole brain)** | 2023 | Allen | ~4 million cells | snRNA-seq + MERFISH | Open | [Yao et al., 2023](https://doi.org/10.1038/s41586-023-06812-z)[^allen] |

**Use it for**: cell-type reference building (Tabula Sapiens, HCA), cross-dataset annotation (CELLxGENE Census via scvi-tools or CellTypist), spatial atlas templates (HuBMAP, Allen). The CELLxGENE Census is now the practical entrypoint — uniformly processed, queryable in chunks, no download of TB-scale h5ad files.

Portals: [cellxgene.cziscience.com](https://cellxgene.cziscience.com), [data.humancellatlas.org](https://data.humancellatlas.org), [portal.hubmapconsortium.org](https://portal.hubmapconsortium.org), [humantumoratlas.org](https://humantumoratlas.org).

## Sequence repositories

| Repository | Lead | Scope | Access | URL |
|---|---|---|---|---|
| **SRA** | NCBI | Raw sequencing across all assays | Open + controlled | [ncbi.nlm.nih.gov/sra](https://www.ncbi.nlm.nih.gov/sra) |
| **ENA** | EMBL-EBI | Mirror of INSDC; raw reads | Open | [ebi.ac.uk/ena](https://www.ebi.ac.uk/ena) |
| **DDBJ-SRA** | NIG | INSDC mirror | Open | [trace.ddbj.nig.ac.jp](https://trace.ddbj.nig.ac.jp) |
| **GEO** | NCBI | Processed expression / array data | Open | [ncbi.nlm.nih.gov/geo](https://www.ncbi.nlm.nih.gov/geo) |
| **ArrayExpress / BioStudies** | EMBL-EBI | Processed expression studies | Open | [ebi.ac.uk/biostudies](https://www.ebi.ac.uk/biostudies) |
| **EGA** | EMBL-EBI + CRG | Controlled-access human data | DAC application | [ega-archive.org](https://ega-archive.org) |
| **dbGaP** | NCBI | Controlled-access human data | DAR application | [ncbi.nlm.nih.gov/gap](https://www.ncbi.nlm.nih.gov/gap) |
| **AnVIL** | NHGRI | Cloud-hosted controlled data | Application | [anvilproject.org](https://anvilproject.org) |

**Use it for**: archiving your study (mandatory for most journals), downloading public studies, sanity-checking re-analyses. Raw human sequence data should go to SRA + dbGaP (US-led) or ENA + EGA (EU-led). Processed counts/matrices go to GEO or ArrayExpress.

References: SRA — [Leinonen et al., 2011](https://doi.org/10.1093/nar/gkq1019)[^sra]; ENA — [Cummins et al., 2022](https://doi.org/10.1093/nar/gkab1051)[^ena]; GEO — [Barrett et al., 2013](https://doi.org/10.1093/nar/gks1193)[^geo]; EGA — [Lappalainen et al., 2015](https://doi.org/10.1038/ng.3312)[^ega]; dbGaP — [Mailman et al., 2007](https://doi.org/10.1038/ng1007-1181)[^dbgap].

## Proteomics

| Repository | Lead | Scope | URL | Reference |
|---|---|---|---|---|
| **PRIDE** | EMBL-EBI | Largest MS proteomics archive | [ebi.ac.uk/pride](https://www.ebi.ac.uk/pride) | [Perez-Riverol et al., 2022](https://doi.org/10.1093/nar/gkab1038)[^pride] |
| **MassIVE** | UCSD | US-led MS data + reanalysis | [massive.ucsd.edu](https://massive.ucsd.edu) | [Wang et al., 2018](https://doi.org/10.1038/nbt.4071)[^massive] |
| **ProteomeXchange** | Consortium | Federated submission gateway | [proteomexchange.org](http://www.proteomexchange.org) | [Deutsch et al., 2023](https://doi.org/10.1093/nar/gkac1040)[^px] |
| **jPOST** | Japan | Asian PX node | [jpostdb.org](https://jpostdb.org) | [Okuda et al., 2017](https://doi.org/10.1093/nar/gkw1080)[^jpost] |
| **iProX** | China | Chinese PX node | [iprox.cn](https://www.iprox.cn) | [Ma et al., 2019](https://doi.org/10.1093/nar/gky869)[^iprox] |

**Use it for**: depositing raw RAW/mzML for any MS paper, downloading and reprocessing public proteomes. The ProteomeXchange consortium federates PRIDE, MassIVE, jPOST, iProX, and Panorama — pick by region; data is mirrored.

## Metabolomics

| Repository | Lead | Scope | URL | Reference |
|---|---|---|---|---|
| **Metabolomics Workbench** | UCSD | NIH-funded metabolomics archive | [metabolomicsworkbench.org](https://www.metabolomicsworkbench.org) | [Sud et al., 2016](https://doi.org/10.1093/nar/gkv1042)[^mw] |
| **MetaboLights** | EMBL-EBI | EU-led metabolomics archive | [ebi.ac.uk/metabolights](https://www.ebi.ac.uk/metabolights) | [Yurekten et al., 2024](https://doi.org/10.1093/nar/gkad1045)[^metabolights] |
| **GNPS / MassIVE-KB** | UCSD | Community spectral library + molecular networking | [gnps.ucsd.edu](https://gnps.ucsd.edu) | [Wang et al., 2016](https://doi.org/10.1038/nbt.3597)[^gnps] |

**Use it for**: untargeted LC-MS reanalysis, spectral matching against community-curated libraries, dereplication. GNPS is essential for natural-products / drug-discovery work.

## Microbiome

| Repository | Lead | Scope | URL | Reference |
|---|---|---|---|---|
| **HMP (Human Microbiome Project)** | NIH | Reference healthy microbiome, 5 body sites, ~300 subjects | [hmpdacc.org](https://www.hmpdacc.org) | [Human Microbiome Project Consortium, 2012](https://doi.org/10.1038/nature11234)[^hmp1] |
| **iHMP** | NIH | Longitudinal disease microbiomes (IBD, T2D, prenatal) | [ihmpdcc.org](https://ihmpdcc.org) | [iHMP Research Network, 2014](https://doi.org/10.1016/j.chom.2014.08.014)[^ihmp] |
| **Earth Microbiome Project** | International | Global biome survey, ~30 000 samples 16S | [earthmicrobiome.org](https://earthmicrobiome.org) | [Thompson et al., 2017](https://doi.org/10.1038/nature24621)[^emp] |
| **MGnify** | EMBL-EBI | Reprocessed metagenomes | [ebi.ac.uk/metagenomics](https://www.ebi.ac.uk/metagenomics) | [Richardson et al., 2023](https://doi.org/10.1093/nar/gkac1080)[^mgnify] |
| **GTDB** | U Queensland | Standardised taxonomy + genome refs | [gtdb.ecogenomic.org](https://gtdb.ecogenomic.org) | [Parks et al., 2022](https://doi.org/10.1093/nar/gkab776)[^gtdb] |

**Use it for**: differential-abundance method benchmarking (iHMP IBD), pan-biome diversity baselines (EMP), reference-guided taxonomy and MAG validation (GTDB).

## Benchmarking

| Dataset | Lead | What it is | Reference |
|---|---|---|---|
| **GIAB (Genome in a Bottle)** | NIST | Truth-set callsets for HG001-HG007 + Ashkenazi trio | [Zook et al., 2014](https://doi.org/10.1038/nbt.2835)[^giab1]; [Zook et al., 2019](https://doi.org/10.1038/s41587-019-0074-6)[^giab2] |
| **GA4GH benchmarking** | GA4GH | hap.py / vcfeval evaluation tools and stratifications | [Krusche et al., 2019](https://doi.org/10.1038/s41587-019-0054-x)[^gabench] |
| **SEQC2** | FDA | Reference somatic / RNA-seq truth sets across labs and platforms | [Fang et al., 2021](https://doi.org/10.1038/s41587-021-00993-6)[^seqc2] |
| **MAQC / SEQC** | FDA | Original cross-platform RNA-seq comparison | [SEQC/MAQC-III Consortium, 2014](https://doi.org/10.1038/nbt.2957)[^maqc] |
| **CASP** | Community | Protein-structure prediction blinded eval | [Kryshtafovych et al., 2021](https://doi.org/10.1002/prot.26237)[^casp] |
| **DREAM Challenges** | Sage Bionetworks | Blinded prediction competitions | [Saez-Rodriguez et al., 2016](https://doi.org/10.1038/nrg.2016.69)[^dream] |

**Use it for**: precision / recall measurement before you publish a variant caller, calibration of a new RNA-seq pipeline against a known ground truth. If you didn't measure F1 against GIAB HG002 with the GA4GH stratifications, your caller paper won't get past methods review.

## Access tiers — what to expect

Three patterns dominate:

- **Open** — anonymous HTTPS / S3 download. Examples: ENCODE, GTEx summary stats, gnomAD AFs, TCGA Level-1 summary, CELLxGENE, GIAB, EMP, HMP. Start here for method development.
- **Data-use agreement (DUA) + controlled-access** — apply to a Data Access Committee, agree not to re-identify, deposit derivatives back. Examples: UKB, dbGaP-controlled (most TCGA WGS, TOPMed raw, MVP raw), EGA studies, All of Us Controlled Tier. Plan for 1-3 months from application to access.
- **Federated analysis** — data does not leave the host; you bring your code to the data. Examples: All of Us Researcher Workbench (Terra), UKB Research Analysis Platform (DNAnexus), FinnGen Sandbox (Google Cloud), AnVIL. This is the future of human-data analysis.

## Why use a reference dataset

- **Pipeline validation.** If your variant caller gets F1 < 0.99 on GIAB HG002 with default settings, something is wrong.
- **Generalisation tests.** Train on TCGA-BRCA, test on METABRIC. Publish both.
- **Baseline comparisons.** Almost every method paper benchmarks on TCGA, GTEx, gnomAD, or HCA — your reviewer will ask.
- **Annotation context.** gnomAD AF, GTEx tissue TPM, and ENCODE regulatory annotation are the standard side-tables in any variant report.

## References

[^tcga]: Weinstein JN, Collisson EA, Mills GB, et al. The Cancer Genome Atlas Pan-Cancer analysis project. *Nat Genet.* 2013;45(10):1113-1120.
[^pcawg]: ICGC/TCGA Pan-Cancer Analysis of Whole Genomes Consortium. Pan-cancer analysis of whole genomes. *Nature.* 2020;578:82-93.
[^argo]: Zhang J, Bajari R, Andric D, et al. The International Cancer Genome Consortium Data Portal. *Nat Biotechnol.* 2019;37(4):367-369.
[^cptac]: Edwards NJ, Oberti M, Thangudu RR, et al. The CPTAC Data Portal: a resource for cancer proteomics research. *J Proteome Res.* 2015;14(6):2707-2713.
[^genie]: AACR Project GENIE Consortium. AACR Project GENIE: Powering precision medicine through an international consortium. *Cancer Discov.* 2017;7(8):818-831.
[^impact]: Zehir A, Benayed R, Shah RH, et al. Mutational landscape of metastatic cancer revealed from prospective clinical sequencing of 10,000 patients. *Nat Med.* 2017;23(6):703-713.
[^gnomad4]: Chen S, Francioli LC, Goodrich JK, et al. A genomic mutational constraint map using variation in 76,156 human genomes. *Nature.* 2024;625:92-100.
[^topmed]: Taliun D, Harris DN, Kessler MD, et al. Sequencing of 53,831 diverse genomes from the NHLBI TOPMed Program. *Nature.* 2021;590(7845):290-299.
[^kgp]: 1000 Genomes Project Consortium. A global reference for human genetic variation. *Nature.* 2015;526(7571):68-74.
[^hgdp]: Bergström A, McCarthy SA, Hui R, et al. Insights into human genetic variation and population history from 929 diverse genomes. *Science.* 2020;367(6484):eaay5012.
[^hgsvc]: Ebert P, Audano PA, Zhu Q, et al. Haplotype-resolved diverse human genomes and integrated analysis of structural variation. *Science.* 2021;372(6537):eabf7117.
[^ukb]: Bycroft C, Freeman C, Petkova D, et al. The UK Biobank resource with deep phenotyping and genomic data. *Nature.* 2018;562(7726):203-209.
[^aou]: All of Us Research Program Investigators. The "All of Us" Research Program. *N Engl J Med.* 2019;381(7):668-676.
[^mvp]: Gaziano JM, Concato J, Brophy M, et al. Million Veteran Program: a mega-biobank to study genetic influences on health and disease. *J Clin Epidemiol.* 2016;70:214-223.
[^finngen]: Kurki MI, Karjalainen J, Palta P, et al. FinnGen provides genetic insights from a well-phenotyped isolated population. *Nature.* 2023;613(7944):508-518.
[^bbj]: Nagai A, Hirata M, Kamatani Y, et al. Overview of the BioBank Japan Project: study design and profile. *J Epidemiol.* 2017;27(3S):S2-S8.
[^est]: Leitsalu L, Haller T, Esko T, et al. Cohort profile: Estonian Biobank of the Estonian Genome Center. *Int J Epidemiol.* 2015;44(4):1137-1147.
[^gtex]: GTEx Consortium. The GTEx Consortium atlas of genetic regulatory effects across human tissues. *Science.* 2020;369(6509):1318-1330.
[^encode]: Moore JE, Purcaro MJ, Pratt HE, et al. Expanded encyclopaedias of DNA elements in the human and mouse genomes. *Nature.* 2020;583(7818):699-710.
[^roadmap]: Roadmap Epigenomics Consortium. Integrative analysis of 111 reference human epigenomes. *Nature.* 2015;518(7539):317-330.
[^fourdn]: Dekker J, Belmont AS, Guttman M, et al. The 4D nucleome project. *Nature.* 2017;549(7671):219-226.
[^psychencode]: Akbarian S, Liu C, Knowles JA, et al. The PsychENCODE project. *Nat Neurosci.* 2015;18(12):1707-1712.
[^hca]: Regev A, Teichmann SA, Lander ES, et al. The Human Cell Atlas. *eLife.* 2017;6:e27041.
[^tabula]: Tabula Sapiens Consortium. The Tabula Sapiens: a multiple-organ, single-cell transcriptomic atlas of humans. *Science.* 2022;376(6594):eabl4896.
[^hubmap]: HuBMAP Consortium. The Human Body at Cellular Resolution: the NIH Human Biomolecular Atlas Program. *Nature.* 2019;574(7777):187-192.
[^htan]: Rozenblatt-Rosen O, Regev A, Oberdoerffer P, et al. The Human Tumor Atlas Network: charting tumor transitions across space and time at single-cell resolution. *Cell.* 2020;181(2):236-249.
[^cellxgene]: CZI Single-Cell Biology Program, Abdulla S, Aevermann B, et al. CZ CELLxGENE Discover: a single-cell data platform for scalable exploration, analysis and modeling of aggregated data. *bioRxiv.* 2023.
[^allen]: Yao Z, van Velthoven CTJ, Kunst M, et al. A high-resolution transcriptomic and spatial atlas of cell types in the whole mouse brain. *Nature.* 2023;624(7991):317-332.
[^sra]: Leinonen R, Sugawara H, Shumway M; INSDC. The Sequence Read Archive. *Nucleic Acids Res.* 2011;39(Database):D19-D21.
[^ena]: Cummins C, Ahamed A, Aslam R, et al. The European Nucleotide Archive in 2022. *Nucleic Acids Res.* 2022;50(D1):D106-D110.
[^geo]: Barrett T, Wilhite SE, Ledoux P, et al. NCBI GEO: archive for functional genomics data sets — update. *Nucleic Acids Res.* 2013;41(D1):D991-D995.
[^ega]: Lappalainen I, Almeida-King J, Kumanduri V, et al. The European Genome-phenome Archive of human data consented for biomedical research. *Nat Genet.* 2015;47(7):692-695.
[^dbgap]: Mailman MD, Feolo M, Jin Y, et al. The NCBI dbGaP database of genotypes and phenotypes. *Nat Genet.* 2007;39(10):1181-1186.
[^pride]: Perez-Riverol Y, Bandla C, Kundu DJ, et al. The PRIDE database resources in 2022. *Nucleic Acids Res.* 2022;50(D1):D543-D552.
[^massive]: Wang M, Wang J, Carver J, et al. Assembling the community-scale discoverable human proteome. *Nat Biotechnol.* 2018;36(1):63-68.
[^px]: Deutsch EW, Bandeira N, Perez-Riverol Y, et al. The ProteomeXchange consortium at 10 years: 2023 update. *Nucleic Acids Res.* 2023;51(D1):D1539-D1548.
[^jpost]: Okuda S, Watanabe Y, Moriya Y, et al. jPOSTrepo: an international standard data repository for proteomes. *Nucleic Acids Res.* 2017;45(D1):D1107-D1111.
[^iprox]: Ma J, Chen T, Wu S, et al. iProX: an integrated proteome resource. *Nucleic Acids Res.* 2019;47(D1):D1211-D1217.
[^mw]: Sud M, Fahy E, Cotter D, et al. Metabolomics Workbench: an international repository for metabolomics data and metadata. *Nucleic Acids Res.* 2016;44(D1):D463-D470.
[^metabolights]: Yurekten O, Payne T, Tejera N, et al. MetaboLights: open data repository for metabolomics. *Nucleic Acids Res.* 2024;52(D1):D640-D646.
[^gnps]: Wang M, Carver JJ, Phelan VV, et al. Sharing and community curation of mass spectrometry data with GNPS. *Nat Biotechnol.* 2016;34(8):828-837.
[^hmp1]: Human Microbiome Project Consortium. Structure, function and diversity of the healthy human microbiome. *Nature.* 2012;486(7402):207-214.
[^ihmp]: Integrative HMP (iHMP) Research Network Consortium. The Integrative Human Microbiome Project: dynamic analysis of microbiome-host omics profiles during periods of human health and disease. *Cell Host Microbe.* 2014;16(3):276-289.
[^emp]: Thompson LR, Sanders JG, McDonald D, et al. A communal catalogue reveals Earth's multiscale microbial diversity. *Nature.* 2017;551(7681):457-463.
[^mgnify]: Richardson L, Allen B, Baldi G, et al. MGnify: the microbiome sequence data analysis resource in 2023. *Nucleic Acids Res.* 2023;51(D1):D753-D759.
[^gtdb]: Parks DH, Chuvochina M, Rinke C, et al. GTDB: an ongoing census of bacterial and archaeal diversity through a phylogenetically consistent, rank normalized and complete genome-based taxonomy. *Nucleic Acids Res.* 2022;50(D1):D785-D794.
[^giab1]: Zook JM, Chapman B, Wang J, et al. Integrating human sequence data sets provides a resource of benchmark SNP and indel genotype calls. *Nat Biotechnol.* 2014;32(3):246-251.
[^giab2]: Zook JM, McDaniel J, Olson ND, et al. An open resource for accurately benchmarking small variant and reference calls. *Nat Biotechnol.* 2019;37(5):561-566.
[^gabench]: Krusche P, Trigg L, Boutros PC, et al. Best practices for benchmarking germline small-variant calls in human genomes. *Nat Biotechnol.* 2019;37(5):555-560.
[^seqc2]: Fang LT, Zhu B, Zhao Y, et al. Establishing community reference samples, data and call sets for benchmarking cancer mutation detection using whole-genome sequencing. *Nat Biotechnol.* 2021;39(9):1151-1160.
[^maqc]: SEQC/MAQC-III Consortium. A comprehensive assessment of RNA-seq accuracy, reproducibility and information content. *Nat Biotechnol.* 2014;32(9):903-914.
[^casp]: Kryshtafovych A, Schwede T, Topf M, Fidelis K, Moult J. Critical assessment of methods of protein structure prediction (CASP)—Round XIV. *Proteins.* 2021;89(12):1607-1617.
[^dream]: Saez-Rodriguez J, Costello JC, Friend SH, et al. Crowdsourcing biomedical research: leveraging communities as innovation engines. *Nat Rev Genet.* 2016;17(8):470-486.

## Where to next

[Production pipelines](pipelines.md) — the tools that turn these raw datasets into derivatives.
