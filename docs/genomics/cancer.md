# Cancer genomics

> Somatic mutation, not inherited variation. Different biology, different statistics, different callers, different clinical framework — and a vocabulary of signatures, drivers, clonality, and tiers that is unique to oncology.

A germline variant is in every cell of the body and inherited. A somatic variant arose during the patient's lifetime and is in only some cells — typically the tumour. The same VCF file format describes both, but almost nothing about the analysis pipeline carries over from one to the other.

This chapter assumes the [Variant calling](variant-calling.md) chapter on Mutect2 / Strelka2-somatic. The job here is everything that happens between *we have a somatic call set* and *we issue a clinical report*.

## Somatic biology in one paragraph

A cancer is a clonal expansion of cells that accumulated mutations: most are passengers (carried along by the dividing lineage), a few are drivers (conferring growth advantage). The mutation spectrum and the burden carry information about *how* the tumour arose — UV damage in melanoma, tobacco in lung, mismatch-repair failure in colorectal — and *what* it might respond to (targeted therapy, immunotherapy). Heterogeneity is the norm: most tumours contain multiple sub-clones with overlapping but distinct mutation sets, and the dominant clone at presentation is often not the one that drives recurrence.

```mermaid
flowchart TD
    SAMPLE["Tumour DNA<br/>(+/- matched normal)"] --> CALL["Somatic SNV/indel<br/>(Mutect2, Strelka2)"]
    SAMPLE --> CNV["Somatic CNV<br/>(ASCAT, FACETS)"]
    SAMPLE --> SV["Somatic SV<br/>(Manta, GRIDSS, Severus)"]
    CALL --> SIG["Mutational signatures<br/>(SigProfiler)"]
    CALL --> DRV["Driver discovery<br/>(MutSig, OncodriveFML)"]
    CALL --> BIOM["TMB / MSI / HRD"]
    CALL --> CLONE["Clonality / phylogeny<br/>(PyClone-VI, SciClone)"]
    CALL --> KB["Knowledge bases<br/>(OncoKB, CIViC)"]
    KB --> REPORT["Clinical report<br/>(AMP/ASCO/CAP tiers)"]
    BIOM --> REPORT
    style REPORT fill:#cfe,stroke:#444
```

## Tumour-normal vs tumour-only

The single most important architectural choice in a cancer pipeline.

| Mode | When | Cost |
| --- | --- | --- |
| **Tumour-normal pair** | Always preferred. Matched blood (or buccal) sequenced alongside the tumour. | 2x sequencing cost; normal often available from CBC tube |
| **Tumour-only with PoN + germline resource** | Archival FFPE, ctDNA, samples without consent for germline | Loss of ~50% precision on rare variants; germline P/LP variants leak in |

In a tumour-normal pair, anything seen in the normal at appreciable VAF is by definition germline and is excluded. In tumour-only you instead intersect the calls with:

- A **panel of normals (PoN)** built from the same library prep / centre — captures recurrent artefacts.
- A **germline allele-frequency resource** (gnomAD) — flags variants likely inherited.
- Database lookups for known germline-only sites.

Tumour-only is the operationally messy default for FFPE archives; if a clinical decision rests on the result, the matched normal is worth the cost.

### Mutect2 + FilterMutectCalls — the canonical somatic pipeline

```bash
# 1. Call (tumour-normal example)
gatk Mutect2 \
  -R GRCh38.fa \
  -I tumor.bam --tumor-sample tumor_SM \
  -I normal.bam --normal-sample normal_SM \
  --germline-resource af-only-gnomad.hg38.vcf.gz \
  --panel-of-normals pon.vcf.gz \
  --f1r2-tar-gz tumor.f1r2.tar.gz \
  -O somatic.vcf.gz

# 2. Read orientation artifact model (FFPE OxoG bias)
gatk LearnReadOrientationModel \
  -I tumor.f1r2.tar.gz \
  -O tumor.read-orientation-model.tar.gz

# 3. Contamination estimation
gatk GetPileupSummaries \
  -I tumor.bam -V common_biallelic.vcf.gz -L common_biallelic.vcf.gz \
  -O tumor.pileups.table
gatk CalculateContamination -I tumor.pileups.table -O tumor.contamination.table

# 4. Filter — combines orientation, contamination, and per-call learned thresholds
gatk FilterMutectCalls \
  -R GRCh38.fa -V somatic.vcf.gz \
  --contamination-table tumor.contamination.table \
  --ob-priors tumor.read-orientation-model.tar.gz \
  -O somatic.filtered.vcf.gz
```

`FilterMutectCalls` is non-negotiable. Raw Mutect2 output is positively rife with sequencing artefacts; the filter brings precision into clinical territory.

For matched-normal pairs, intersecting Mutect2 with Strelka2-somatic improves precision; for tumour-only, the consensus of two callers (Mutect2 + VarScan or LoFreq) is the conservative pattern.

## Mutational signatures

A tumour's catalogue of single-base substitutions, in trinucleotide context (96-channel for SBS), encodes the mutation processes that shaped it. The COSMIC Mutational Signatures project[^cosmic_sigs] catalogues these as numbered signatures with proposed aetiologies:

| Signature | Aetiology | Cancers |
| --- | --- | --- |
| SBS1 | Spontaneous deamination of 5-methylcytosine | Universal, age-related |
| SBS4 | Tobacco smoking | Lung, head & neck |
| SBS7a/b | UV light | Melanoma, skin SCC |
| SBS3 | Homologous-recombination deficiency (HRD) | Breast (BRCA1/2), ovarian |
| SBS6, SBS15, SBS20, SBS26 | Mismatch-repair deficiency (MSI-H) | Colorectal, endometrial, gastric |
| SBS10a/b | POLE / POLD1 polymerase proofreading deficit | Colorectal, endometrial |
| SBS31 | Platinum chemotherapy exposure | Post-treatment tumours |
| SBS44 | dMMR (Lynch syndrome context) | Colorectal |

COSMIC v3.4 is the current version. There are also separate catalogues for doublet-base substitutions (DBS), small indels (ID), and copy-number signatures (CN).

### Tools

| Tool | Notes |
| --- | --- |
| **SigProfiler**[^sigprofiler] | The canonical analysis suite from the COSMIC team; *de novo* extraction + COSMIC matching |
| **deconstructSigs**[^deconstructsigs] | Older R package; fits a sample to a fixed reference signature catalogue; quick for single-sample analysis |
| **MutationalPatterns**[^mutpat] | R/Bioconductor; comprehensive, COSMIC-aware, well-documented |
| **SignatureAnalyzer** | Bayesian NMF; used in PCAWG and TCGA |

Single-sample signature deconvolution is noisy below ~50 mutations; combine across cohorts when possible.

## TMB, MSI, HRD — the three big biomarkers

| Biomarker | Measures | Clinical relevance |
| --- | --- | --- |
| **TMB (tumour mutational burden)** | Mutations / megabase coding | Predicts immunotherapy response; >= 10 muts/Mb is the FDA pembrolizumab threshold (KEYNOTE-158) |
| **MSI (microsatellite instability)** | Slippage at short tandem repeats | Predicts pembrolizumab response; defines Lynch-syndrome tumours; tested by MSIsensor, MSIsensor-pro, mSINGS |
| **HRD (homologous-recombination deficiency)** | Genomic scars from failed HR | Predicts PARP-inhibitor response; tested by HRDetect[^hrdetect], scarHRD, Myriad myChoice |

For TMB, use a coding-region denominator (Mb of analysed exome, not whole-genome). Sub-panel TMB (e.g. FoundationOne) is calibrated to whole-exome TMB by a published regression; cross-platform comparisons are not straightforward.

MSI from sequencing alone (vs the historical PCR/IHC) is reliable for MSI-high but less so for MSI-low; for clinical decisions, confirm with the assay validated for your jurisdiction.

HRD scores (HRDetect, the Myriad GIS) combine SBS3 contribution, copy-number features (LOH, TAI, LST), and indel signatures into one number; thresholds vary by product and tumour type.

## Driver mutation calling

Distinguishing a true driver from a passenger is statistical: genes mutated more often than the background expectation are likely drivers.

| Tool | Approach |
| --- | --- |
| **MutSig / MutSigCV**[^mutsig] | Background mutation model accounts for gene-specific covariates; the PCAWG and TCGA workhorse |
| **MuSE**[^muse] | Markov substitution model for SNVs in tumour |
| **OncodriveFML**[^oncodrivefml] | Identifies genes with mutations clustered in functionally important positions |
| **dNdScv**[^dndscv] | Ratio of non-synonymous to synonymous; under-rated; gives confident driver gene lists at single-cohort scale |
| **CHASMplus, CScape** | Per-variant driver prediction (vs gene-level) |

For a small cohort, the practical approach is to intersect calls against known driver lists (IntOGen[^intogen], COSMIC Cancer Gene Census) rather than rely on de-novo statistical discovery, which needs cohort sizes of >= 100 to be powered.

## Copy-number in tumours

Tumour CNV is harder than germline because of clonal heterogeneity and normal-cell contamination. The standard tools jointly estimate tumour purity, ploidy, and per-segment copy number:

| Tool | Notes |
| --- | --- |
| **ASCAT**[^ascat] | Allele-specific CNV; estimates purity + ploidy from B-allele frequency + log-R; widely used |
| **FACETS**[^facets] | Allele-specific; joint estimation; good on lower-purity samples |
| **Sequenza**[^sequenza] | Similar; popular in ICGC / TCGA pipelines |
| **PureCN**[^purecn] | Designed for hybrid-capture without matched normal; widely used in clinical labs |
| **ichorCNA** | Optimised for low-tumour-fraction WGS (ctDNA); also estimates tumour fraction |

The output of every one of these is a segmented profile with copy numbers (total + minor allele) per segment, plus purity and ploidy estimates. Cross-tool concordance is decent on high-purity samples and ugly on low-purity (< 30%) ones; report the purity estimate explicitly.

## Clonality and phylogeny

A single bulk-tumour sequencing run captures a mixture: tumour clones + normal contamination. Variant allele fractions (VAFs) cluster around the cellular prevalences of distinct sub-clones; clonality tools reconstruct that structure.

| Tool | Notes |
| --- | --- |
| **PyClone-VI**[^pyclone_vi] | Bayesian Dirichlet process; current default; handles multiple samples (longitudinal or multi-region) |
| **SciClone**[^sciclone] | Variational Bayes; widely cited |
| **CITUP, LICHeE, PhyloWGS** | Tumour phylogeny reconstruction across multiple samples |

Clonality analysis is most informative for multi-region or longitudinal sequencing; single-bulk-sample clonality is descriptive, not diagnostic. For single-cell tumour sequencing (10x scATAC, scWGS), purpose-built tools (Cardelino, COMPASS) exist.

## Liquid biopsy and ctDNA

Circulating tumour DNA (ctDNA) in plasma is shed by dying tumour cells and detectable at allele fractions of < 0.1% with current chemistry. The analysis differs from solid-tumour DNA in two ways: tumour fraction is unknown a priori (estimated by ichorCNA or per-fragment features), and per-mutation VAFs are tiny — requiring deeper sequencing (often 30,000x at known sites in MRD panels) and dedicated error-suppression chemistry (UMIs, duplex sequencing).

Use cases:

- **Treatment monitoring** — track known driver mutation VAF over time as a response biomarker.
- **MRD (minimal residual disease)** — detect post-treatment residual cancer before clinical relapse.
- **Resistance mutations** — identify *EGFR T790M*, *ESR1* mutations etc. driving progression.
- **Multi-cancer early detection (MCED)** — methylation + fragmentomics panels (Galleri, CancerSEEK).

Compared with solid-tumour analysis, ctDNA is mostly a quantification problem on a known mutation list, not a discovery problem.

## Knowledge bases for clinical interpretation

| KB | Scope | Notes |
| --- | --- | --- |
| **OncoKB**[^oncokb] | Therapy-actionable variants (FDA + investigational) | MSKCC; levels of evidence 1-4; widely used in clinical pipelines |
| **CIViC**[^civic] | Crowd-curated; open license | Community submissions; broader but less curated |
| **JAX-CKB (Clinical Knowledgebase)** | Driver + therapy + clinical trial | The Jackson Laboratory; integrated with their reporting |
| **MyCancerGenome** | Tumour-type-specific therapy implications | Vanderbilt |
| **Personalized Cancer Therapy** | Drug-by-drug | MD Anderson |

Most clinical pipelines use OncoKB + CIViC as the two-database overlay. The variant-level annotation feeds into the report's tier assignment.

## Reporting — the AMP/ASCO/CAP 2017 tier system

The standard for somatic-variant clinical reporting comes from the AMP/ASCO/CAP joint guideline[^li_2017]:

| Tier | Plain meaning |
| --- | --- |
| **Tier I — Strong clinical significance** | Variants with FDA-approved therapies in the tumour type, or in published professional guidelines |
| **Tier II — Potential clinical significance** | Therapies approved in other tumour types; investigational therapies with clinical trial data |
| **Tier III — Unknown clinical significance** | VUS; variants in cancer-related genes without published therapy associations |
| **Tier IV — Benign or likely benign** | Common population variants; clearly non-actionable |

Each variant in a clinical report is assigned a tier with the evidence supporting that assignment cited. The reporting pipeline is therefore: somatic call -> annotate (VEP + OncoKB + CIViC) -> classify germline status (matched normal or PoN) -> assign tier -> draft report -> physician sign-out.

## Pitfalls

- **FFPE artefact contamination.** Formalin causes C>T deamination at high rates; without orientation-bias filtering (Mutect2's read-orientation model), FFPE samples emit thousands of fake C>T calls.
- **Skipping FilterMutectCalls.** Raw Mutect2 output is unsuitable for any decision; the filter is mandatory.
- **Mixing builds.** OncoKB and CIViC default to one build; calling on the other; silent mismatches are common.
- **TMB across panels without recalibration.** Per-Mb TMB from a 0.8 Mb panel is not comparable with WES TMB.
- **MSI on small panels.** MSIsensor needs >= 25 microsatellite loci to be reliable. Smaller panels need dedicated calibration.
- **Treating purity-uncorrected VAF as cellular prevalence.** VAF = 0.4 in a 70%-pure tumour is heterozygous in ~95% of tumour cells; clonality math depends on dividing by purity.
- **Tumour-only without a PoN from the same lab.** Background artefacts are platform-specific; using a public PoN loses ~30% precision.
- **Reporting "VAF = 0%" from a panel with insufficient coverage.** A site not seen at depth 200 is not the same as a site not present. Report depth alongside VAF.

!!! warning "Incidental germline findings"
    A matched-normal cancer sequencing run can incidentally identify germline pathogenic variants in cancer-predisposition genes (BRCA1/2, TP53 Li-Fraumeni, Lynch syndrome MMR genes). Most labs have a published policy for return of these results to patients and a consent process to back it. Build the pipeline to flag them; build the workflow to handle them ethically.

## References

[^cosmic_sigs]: **Alexandrov LB, Kim J, Haradhvala NJ, et al.** The repertoire of mutational signatures in human cancer. *Nature.* 2020;578:94-101. [doi:10.1038/s41586-020-1943-3](https://doi.org/10.1038/s41586-020-1943-3)
[^sigprofiler]: **Islam SMA, Diaz-Gay M, Wu Y, et al.** Uncovering novel mutational signatures by *de novo* extraction with SigProfilerExtractor. *Cell Genom.* 2022;2(11):100179. [doi:10.1016/j.xgen.2022.100179](https://doi.org/10.1016/j.xgen.2022.100179)
[^deconstructsigs]: **Rosenthal R, McGranahan N, Herrero J, Taylor BS, Swanton C.** deconstructSigs: delineating mutational processes in single tumors. *Genome Biol.* 2016;17:31. [doi:10.1186/s13059-016-0893-4](https://doi.org/10.1186/s13059-016-0893-4)
[^mutpat]: **Manders F, Brandsma AM, de Kanter J, et al.** MutationalPatterns: the one stop shop for the analysis of mutational processes. *BMC Genomics.* 2022;23:134. [doi:10.1186/s12864-022-08357-3](https://doi.org/10.1186/s12864-022-08357-3)
[^hrdetect]: **Davies H, Glodzik D, Morganella S, et al.** HRDetect is a predictor of BRCA1 and BRCA2 deficiency based on mutational signatures. *Nat Med.* 2017;23:517-525. [doi:10.1038/nm.4292](https://doi.org/10.1038/nm.4292)
[^mutsig]: **Lawrence MS, Stojanov P, Polak P, et al.** Mutational heterogeneity in cancer and the search for new cancer-associated genes. *Nature.* 2013;499:214-218. [doi:10.1038/nature12213](https://doi.org/10.1038/nature12213)
[^muse]: **Fan Y, Xi L, Hughes DST, et al.** MuSE: accounting for tumor heterogeneity using a sample-specific error model improves sensitivity and specificity in mutation calling. *Genome Biol.* 2016;17:178. [doi:10.1186/s13059-016-1029-6](https://doi.org/10.1186/s13059-016-1029-6)
[^oncodrivefml]: **Mularoni L, Sabarinathan R, Deu-Pons J, Gonzalez-Perez A, López-Bigas N.** OncodriveFML: a general framework to identify coding and non-coding regions with cancer driver mutations. *Genome Biol.* 2016;17:128. [doi:10.1186/s13059-016-0994-0](https://doi.org/10.1186/s13059-016-0994-0)
[^dndscv]: **Martincorena I, Raine KM, Gerstung M, et al.** Universal patterns of selection in cancer and somatic tissues. *Cell.* 2017;171(5):1029-1041. [doi:10.1016/j.cell.2017.09.042](https://doi.org/10.1016/j.cell.2017.09.042)
[^intogen]: **Martínez-Jiménez F, Muiños F, Sentís I, et al.** A compendium of mutational cancer driver genes. *Nat Rev Cancer.* 2020;20:555-572. [doi:10.1038/s41568-020-0290-x](https://doi.org/10.1038/s41568-020-0290-x)
[^ascat]: **Van Loo P, Nordgard SH, Lingjærde OC, et al.** Allele-specific copy number analysis of tumors. *Proc Natl Acad Sci.* 2010;107(39):16910-16915. [doi:10.1073/pnas.1009843107](https://doi.org/10.1073/pnas.1009843107)
[^facets]: **Shen R, Seshan VE.** FACETS: allele-specific copy number and clonal heterogeneity analysis tool for high-throughput DNA sequencing. *Nucleic Acids Res.* 2016;44(16):e131. [doi:10.1093/nar/gkw520](https://doi.org/10.1093/nar/gkw520)
[^sequenza]: **Favero F, Joshi T, Marquard AM, et al.** Sequenza: allele-specific copy number and mutation profiles from tumor sequencing data. *Ann Oncol.* 2015;26(1):64-70. [doi:10.1093/annonc/mdu479](https://doi.org/10.1093/annonc/mdu479)
[^purecn]: **Riester M, Singh AP, Brannon AR, et al.** PureCN: copy number calling and SNV classification using targeted short read sequencing. *Source Code Biol Med.* 2016;11:13. [doi:10.1186/s13029-016-0060-z](https://doi.org/10.1186/s13029-016-0060-z)
[^pyclone_vi]: **Gillis S, Roth A.** PyClone-VI: scalable inference of clonal population structures using whole genome data. *BMC Bioinformatics.* 2020;21:571. [doi:10.1186/s12859-020-03919-2](https://doi.org/10.1186/s12859-020-03919-2)
[^sciclone]: **Miller CA, White BS, Dees ND, et al.** SciClone: inferring clonal architecture and tracking the spatial and temporal patterns of tumor evolution. *PLoS Comput Biol.* 2014;10(8):e1003665. [doi:10.1371/journal.pcbi.1003665](https://doi.org/10.1371/journal.pcbi.1003665)
[^oncokb]: **Chakravarty D, Gao J, Phillips SM, et al.** OncoKB: a precision oncology knowledge base. *JCO Precis Oncol.* 2017;1:1-16. [doi:10.1200/PO.17.00011](https://doi.org/10.1200/PO.17.00011)
[^civic]: **Griffith M, Spies NC, Krysiak K, et al.** CIViC is a community knowledgebase for expert crowdsourcing the clinical interpretation of variants in cancer. *Nat Genet.* 2017;49:170-174. [doi:10.1038/ng.3774](https://doi.org/10.1038/ng.3774)
[^li_2017]: **Li MM, Datto M, Duncavage EJ, et al.** Standards and Guidelines for the Interpretation and Reporting of Sequence Variants in Cancer. *J Mol Diagn.* 2017;19(1):4-23. [doi:10.1016/j.jmoldx.2016.10.002](https://doi.org/10.1016/j.jmoldx.2016.10.002)

20. **Cibulskis K, Lawrence MS, Carter SL, et al.** Sensitive detection of somatic point mutations in impure and heterogeneous cancer samples. *Nat Biotechnol.* 2013;31:213-219. [doi:10.1038/nbt.2514](https://doi.org/10.1038/nbt.2514)
21. **Benjamin D, Sato T, Cibulskis K, Getz G, Stewart C, Lichtenstein L.** Calling somatic SNVs and indels with Mutect2. *bioRxiv.* 2019. [doi:10.1101/861054](https://doi.org/10.1101/861054)
22. **Adalsteinsson VA, Ha G, Freeman SS, et al.** Scalable whole-exome sequencing of cell-free DNA reveals high concordance with metastatic tumors. *Nat Commun.* 2017;8:1324. [doi:10.1038/s41467-017-00965-y](https://doi.org/10.1038/s41467-017-00965-y)

## Where to next

[Rare disease & clinical genomics](rare-disease.md) — when the question is not which somatic mutation drives a cancer but which inherited variant explains a child's undiagnosed syndrome.
