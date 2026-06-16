# Metabolomics

> The smallest molecules, the messiest annotations. The phenotype the genome cannot give you.

The metabolome — small molecules under ~1500 Da: sugars, lipids, amino acids, nucleotides, hormones, drug metabolites, microbial products — is the closest thing to the cell's instantaneous phenotype. It is also the hardest of the major omics layers to annotate. The human metabolome database (HMDB) lists about 220,000 entries; a single untargeted LC-MS run records 20,000–60,000 chromatographic features; in practice you will *confidently* annotate 10–40% of them. Designing experiments around that fact is the difference between a usable metabolomics study and a beautiful figure with no biological claim.

## Targeted vs untargeted

Two operational modes, with completely different downstream statistics.

| Mode | Compounds | Quantification | When to use |
|---|---|---|---|
| **Targeted** | Pre-defined panel (10–300 metabolites) | Absolute concentration via authentic standards + stable-isotope internal standards | Hypothesis-driven, clinical assays, pharmacokinetics |
| **Untargeted** | Everything ionising in the m/z range | Relative peak area only | Discovery, biomarker screening, exposomics |

A respectable workflow often runs both: untargeted on the discovery cohort to nominate hits, targeted on the replication cohort to quantify them with proper standards.

## Platforms

No single platform sees the whole metabolome. The standard four:

| Platform | Compound class strength | Sensitivity | Quantitative | Caveats |
|---|---|---|---|---|
| **LC-MS (reversed-phase + HILIC, ESI+/ESI−)** | Polar primary metabolites, lipids, drugs | High | Semi-quant (untargeted), absolute (targeted) | Ion suppression; needs both polarities and both columns for coverage |
| **GC-MS** | Volatile + derivatised polar metabolites (sugars, organic acids, fatty acids) | High | Strong libraries (NIST, FiehnLib) | Requires derivatisation (TMS, methoximation) |
| **NMR (¹H, ¹³C)** | High-abundance polar metabolites | Lower (μM range) | Truly quantitative; non-destructive; reproducible across labs | Limited dynamic range and coverage (~50 metabolites/sample) |
| **CE-MS** | Highly polar / charged (phosphorylated sugars, nucleotides, energy metabolism) | High | Semi-quant | Difficult chromatography; specialist instrument |

For most discovery studies the workhorse is **LC-MS with positive *and* negative ESI** on a high-resolution analyser (Q Exactive HF, Orbitrap Astral, timsTOF Pro). NMR is the platform of choice for population-scale studies (UK Biobank ran NMR on 280,000 participants) precisely because it is reproducible across labs and decades.

## Lipidomics

Lipids are a metabolomics subset large enough to be its own field. The LIPID MAPS consortium[^1] organises them into eight categories — fatty acyls, glycerolipids, glycerophospholipids, sphingolipids, sterol lipids, prenol lipids, saccharolipids, polyketides — with a hierarchical shorthand notation (e.g. `PC 36:1` for a phosphatidylcholine with 36 carbons and 1 double bond across both acyl chains, vs `PC 18:0_18:1` for a known sn-1/sn-2 species).

Extraction protocol matters more than the instrument. Two standards:

- **Folch (1957)** — chloroform/methanol 2:1. Recovers most lipid classes; the historical reference.
- **MTBE (Matyash, 2008)** — methyl tert-butyl ether/methanol/water. Cleaner phase separation (organic on top); easier to automate and the modern default.

Lipidomics-specific tools: **LipidSearch**, **LipoStarMSI**, **LipidHunter**, **MS-DIAL** with the LipidBlast library, and **LipidMatch**. Reporting standards: **MS Lipidomics Standards Initiative** with shorthand notation at four levels (species, molecular species, sn-position, double-bond position) — only quote the level your data actually supports.

## Preprocessing

The chromatographic-feature pipeline is similar across tools.

```mermaid
flowchart LR
    RAW["Raw .mzML"] --> PEAK["Peak picking<br/>centWave / Gaussian"]
    PEAK --> ALIGN["Retention-time alignment<br/>(loess / obiwarp)"]
    ALIGN --> GROUP["Feature grouping<br/>across samples"]
    GROUP --> FILL["Gap filling /<br/>peak fill-in"]
    FILL --> ANN["Annotation"]
    ANN --> NORM["Normalisation +<br/>batch correction"]
    NORM --> STAT["Statistics"]
    style RAW fill:#fff,stroke:#888
    style STAT fill:#e0e0ff,stroke:#444
```

| Tool | Engine | Notes |
|---|---|---|
| **XCMS**[^2] | R / Bioconductor; centWave peak detection | The reference open-source pipeline. |
| **MZmine 3**[^3] | Java GUI + scripting | Strong for hobbyists; full pipeline with batch mode. |
| **MS-DIAL**[^4] | DDA + DIA, full lipidomics support | Excellent peak picking and LipidBlast integration. |
| **GNPS**[^5] | Cloud, molecular networking | The standard for spectral library matching and natural-product networks. |
| **OpenMS / KNIME** | Workflow engine | For building reproducible pipelines. |
| **El-MAVEN / IsoCorrectoR** | Targeted, isotope tracing | ¹³C flux experiments. |

A minimal XCMS preprocessing call in R:

```r
library(xcms)
files <- list.files("data/mzml", full.names = TRUE)
phenoData <- data.frame(sample = basename(files),
                        group  = c("ctrl","ctrl","ctrl","tx","tx","tx"))
raw <- readMSData(files, pdata = new("NAnnotatedDataFrame", phenoData),
                  mode = "onDisk")

# Peak picking
cwp <- CentWaveParam(ppm = 5, peakwidth = c(5, 30),
                     snthresh = 10, prefilter = c(3, 1000))
xdata <- findChromPeaks(raw, param = cwp)

# RT alignment
xdata <- adjustRtime(xdata, param = ObiwarpParam(binSize = 0.6))

# Group features across samples
xdata <- groupChromPeaks(xdata,
                         param = PeakDensityParam(sampleGroups = phenoData$group,
                                                  bw = 5, minFraction = 0.5))

# Fill missing peaks
xdata <- fillChromPeaks(xdata, param = ChromPeakAreaParam())

featureValues(xdata, value = "into")  # peak-area matrix
```

The non-obvious parameters: `ppm = 5` matches a high-resolution Orbitrap; you would relax this to 25 for a Q-TOF. `peakwidth = c(5, 30)` is in seconds — wrong for a 60-second-long peak from a slow gradient.

## Annotation — the hard part

A chromatographic feature is an `(m/z, RT, intensity)` tuple. Annotating it means resolving four nested ambiguities.

1. **m/z gives elemental composition only approximately.** At 5 ppm, dozens of formulas may be plausible for a given mass. Tools like **HR3** and **SIRIUS**[^6] use isotope-pattern matching to rank formulas.
2. **A given formula maps to many isomers.** Glucose / fructose / galactose are all C₆H₁₂O₆; only retention time or MS/MS distinguishes them.
3. **The MS1 peak may be an adduct or in-source fragment**, not the parent ion. Common ESI+ adducts: [M+H]⁺, [M+Na]⁺, [M+K]⁺, [M+NH₄]⁺. ESI−: [M−H]⁻, [M+Cl]⁻, [M+HCO₂]⁻. Tools like **CAMERA** group features that share a chromatographic peak into adduct families.
4. **The MS2 spectrum is the discriminating evidence**, matched against a spectral library (HMDB, MoNA, METLIN, NIST20, GNPS) or predicted *in silico* (CFM-ID, SIRIUS CSI:FingerID, MolDiscovery, MS2DeepScore).

The Metabolomics Standards Initiative defines annotation **confidence levels**:

| Level | Evidence | What you can claim |
|---|---|---|
| **1** | Authentic standard run on the same instrument | Identified metabolite |
| **2** | MS2 match to public library | Putatively annotated compound |
| **3** | Class match (e.g. "a glycerophosphocholine") | Putatively annotated compound class |
| **4** | m/z only | Unknown feature |

Most untargeted papers conflate levels 2 and 3 with level 1. The result is the literature's well-known reproducibility crisis in metabolite identification. Always quote the level explicitly per feature in supplementary tables.

## In-silico annotation

Three tools have changed the annotation rate over the last five years:

- **SIRIUS + CSI:FingerID**[^6] — combines isotope-pattern formula prediction with a kernel that maps MS2 fragments to molecular fingerprints, then searches PubChem.
- **CFM-ID** — generative model that predicts the MS2 spectrum given a structure, used for forward-matching candidate structures.
- **MolDiscovery** and **MS2DeepScore** — deep-learning models that score spectrum-structure pairs.

Combined with the GNPS molecular-networking framework[^5] (which clusters features sharing fragmentation patterns and propagates annotations across the cluster), a typical 2024 untargeted run now annotates **20–40%** of features at level 2 or better, up from < 10% a decade ago.

## Pathway and enrichment analysis

Once you have a list of annotated, differentially abundant metabolites, the question is what pathways they implicate.

- **MetaboAnalyst**[^7] is the most widely used web tool — pathway analysis, MSEA, biomarker analysis, joint pathway analysis with transcriptomics.
- **mummichog**[^8] is unusual and powerful: it operates on *m/z values* directly (skipping annotation) by mapping mass-matched features to a metabolic network and asking whether the network neighbourhood is enriched. The right choice when annotation rates are low.
- **Genome-scale metabolic models (GSMM)** — **COBRApy**, **Recon3D**, **Human-GEM** — let you constrain a stoichiometric network with measured fluxes (¹³C metabolic flux analysis) or expression data.

## Normalisation and confounder management

Untargeted metabolomics is exquisitely sensitive to confounders. The lab can hand you a 0.5 effect size that is entirely diurnal cortisol, fasting state, or yesterday's coffee.

- **Diurnal rhythm.** Sampling at 8 am vs 4 pm shifts hundreds of metabolites two-fold. Randomise sampling time across groups, or fix it.
- **Fasting state.** Triglycerides, glucose, amino acids all swing post-prandially. Standardise fast duration.
- **BMI / adiposity.** Lipid profiles are dominated by adiposity; adjust as a covariate or match cases and controls on BMI.
- **Medications.** Many drug metabolites and their phase-II conjugates show up as "biomarkers". Always collect medication lists.
- **Batch effects.** Inject pooled QC samples every 5–10 study samples; use them for **drift correction** (LOESS) and **batch normalisation** (ComBat or PQN). Discard features with QC %CV > 30%.

A defensible normalisation chain: log-transform → median-centre per sample → QC-LOESS drift correction → probabilistic quotient normalisation (PQN) → batch correction (ComBat or RUV-random) → statistical test.

## Multi-omics integration

Metabolomics integrates badly with the other omics layers because the dictionary is incomplete. Two practical bridges:

- **Genome-scale metabolic models** constrain transcriptomics-derived flux estimates against measured metabolite concentrations.
- **MOFA+** and **DIABLO** (see [Integration methods](integration.md)) treat metabolite intensities as just another modality, but only on the *annotated* features — including thousands of unknowns dilutes the joint signal.

For metabolite-genotype association, **genome-wide metabolite association studies** (mGWAS) have mapped hundreds of QTLs (mQTLs) — Suhre et al., 2011; Long et al., 2017. The mGWAS catalogue is the closest the field has to a curated reference for which genes regulate which metabolites in humans.

## Pitfalls

- **Annotating at level 2 and writing about it as level 1.** The single largest source of irreproducibility in the literature.
- **Running discovery and replication on different instruments without harmonisation.** Targeted with internal standards is the only way to cross-platform.
- **Ignoring adducts.** A "novel biomarker" at `m/z 203.0526` in ESI+ is glucose [M+Na]⁺ if you bothered to check.
- **Reporting fold-changes from log-transformed data as if they were linear.** State your transformation.
- **No pooled QC samples.** Without QC injections every 5–10 samples you cannot detect or correct drift.
- **Mistaking high feature counts for high coverage.** Most "features" are adducts, isotopes, in-source fragments, and noise. The relevant metric is annotated compounds, not features.
- **Bonferroni on 50,000 features.** Use FDR (Benjamini-Hochberg) with the *real* number of independent tests, recognising adducts collapse the effective number.

## References

1. **Fahy E, Subramaniam S, Murphy RC, et al.** Update of the LIPID MAPS comprehensive classification system for lipids. *J Lipid Res.* 2009;50(S):S9-S14. [doi:10.1194/jlr.R800095-JLR200](https://doi.org/10.1194/jlr.R800095-JLR200)
2. **Smith CA, Want EJ, O'Maille G, Abagyan R, Siuzdak G.** XCMS: processing mass spectrometry data for metabolite profiling using nonlinear peak alignment, matching, and identification. *Anal Chem.* 2006;78(3):779-787. [doi:10.1021/ac051437y](https://doi.org/10.1021/ac051437y)
3. **Pluskal T, Castillo S, Villar-Briones A, Orešič M.** MZmine 2: modular framework for processing, visualizing, and analyzing mass spectrometry-based molecular profile data. *BMC Bioinformatics.* 2010;11:395. [doi:10.1186/1471-2105-11-395](https://doi.org/10.1186/1471-2105-11-395)
4. **Tsugawa H, Cajka T, Kind T, et al.** MS-DIAL: data-independent MS/MS deconvolution for comprehensive metabolome analysis. *Nat Methods.* 2015;12:523-526. [doi:10.1038/nmeth.3393](https://doi.org/10.1038/nmeth.3393)
5. **Wang M, Carver JJ, Phelan VV, et al.** Sharing and community curation of mass spectrometry data with Global Natural Products Social Molecular Networking. *Nat Biotechnol.* 2016;34:828-837. [doi:10.1038/nbt.3597](https://doi.org/10.1038/nbt.3597)
6. **Dührkop K, Fleischauer M, Ludwig M, et al.** SIRIUS 4: a rapid tool for turning tandem mass spectra into metabolite structure information. *Nat Methods.* 2019;16:299-302. [doi:10.1038/s41592-019-0344-8](https://doi.org/10.1038/s41592-019-0344-8)
7. **Pang Z, Chong J, Zhou G, et al.** MetaboAnalyst 5.0: narrowing the gap between raw spectra and functional insights. *Nucleic Acids Res.* 2021;49(W1):W388-W396. [doi:10.1093/nar/gkab382](https://doi.org/10.1093/nar/gkab382)
8. **Li S, Park Y, Duraisingham S, et al.** Predicting network activity from high throughput metabolomics. *PLoS Comput Biol.* 2013;9(7):e1003123. [doi:10.1371/journal.pcbi.1003123](https://doi.org/10.1371/journal.pcbi.1003123)
9. **Matyash V, Liebisch G, Kurzchalia TV, Shevchenko A, Schwudke D.** Lipid extraction by methyl-tert-butyl ether for high-throughput lipidomics. *J Lipid Res.* 2008;49(5):1137-1146. [doi:10.1194/jlr.D700041-JLR200](https://doi.org/10.1194/jlr.D700041-JLR200)
10. **Sumner LW, Amberg A, Barrett D, et al.** Proposed minimum reporting standards for chemical analysis. *Metabolomics.* 2007;3:211-221. [doi:10.1007/s11306-007-0082-2](https://doi.org/10.1007/s11306-007-0082-2)

## Where to next

[Epigenomics](epigenomics.md) — methylation, accessibility, histone marks, and 3D genome organisation, the layer that wires gene regulation between genome and transcriptome.
