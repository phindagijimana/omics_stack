# Proteomics

> Proteins are what the cell actually does. Transcripts are a noisy proxy. Mass spectrometry is the workhorse; the analysis pipeline is its own discipline.

A bacterial cell holds roughly 3 million proteins, a mammalian cell roughly 10 billion. The dynamic range across abundances spans seven orders of magnitude. Mass spectrometry has to find them, identify them, and quantify them — and modern instruments do, but the chain from peptide spectra to a protein-level table is long and full of decisions that shape the conclusions.

This chapter assumes you have read [Fundamentals → The omics layers](../fundamentals/omics-layers.md).

## Bottom-up vs top-down

Two fundamentally different experimental designs:

- **Bottom-up (shotgun) proteomics.** Digest the protein mixture with a protease — almost always **trypsin** (cleaves C-terminal to Lys / Arg, not before Pro) — separate the resulting peptides by reversed-phase LC, ionise by electrospray, fragment in the mass spectrometer, infer peptide sequences from the MS/MS spectra, then *roll up* peptides to proteins. This is what 95% of the field does.
- **Top-down proteomics.** Ionise the intact protein, fragment it directly, read out the whole proteoform (sequence + PTMs) in one go. Mechanistically beautiful, technically punishing — limited to a few thousand proteoforms per experiment, mostly for small proteins (< 30 kDa). Used for histone PTM combinatorics and biologics characterisation, not whole-proteome surveys.

```mermaid
flowchart LR
    SAMP["Cell / tissue lysate"] --> DIG["Trypsin digest"]
    DIG --> LC["nano-LC separation"]
    LC --> MS1["MS1 survey scan<br/>(intact peptide m/z)"]
    MS1 --> SEL["Precursor selection"]
    SEL --> MS2["MS2 fragmentation<br/>(HCD / CID / ETD)"]
    MS2 --> DB["Database search<br/>peptide-spectrum match"]
    DB --> PROT["Protein inference + quant"]
    style SAMP fill:#fff,stroke:#888
    style PROT fill:#e0e0ff,stroke:#444
```

## DDA vs DIA

The MS2 stage runs in one of two modes:

| Mode | How precursors are picked | What you get | Where it wins |
|---|---|---|---|
| **DDA** (data-dependent) | Top-N most intense MS1 peaks fragmented per cycle | Sparse, biased to abundant peptides | Discovery, PTM mapping, deep coverage with long gradients |
| **DIA** (data-independent) | Fragment *every* precursor in a fixed m/z window | Comprehensive, reproducible quant, complex spectra | Large cohorts, quantitative biomarker work |

DIA — popularised by SWATH-MS[^1] in 2012 — was held back for a decade by spectral deconvolution. Library-free tools (DIA-NN[^2], Spectronaut directDIA, FragPipe-DIA) now match library-based pipelines on most datasets and have made DIA the modern default for clinical cohort work.

## Label-free vs labelled quantification

You can quantify either by **measuring peak areas across runs** (label-free) or by **mixing samples with stable-isotope tags** and quantifying within one run.

| Strategy | How it works | Plex | Strengths | Weaknesses |
|---|---|---|---|---|
| **LFQ** (label-free, MaxLFQ) | Match-between-runs + delayed normalisation | Unlimited | Cheap, scales to thousands of samples | Run-to-run drift; missing values |
| **iBAQ** | Sum peptide intensities ÷ number of theoretically observable tryptic peptides | Unlimited | Approximate absolute abundance | Heroically rough; useful for ranking |
| **SILAC** | Heavy Lys/Arg in cell culture medium | 2–3 | Highest precision; mixed at lysate stage | Cell culture only |
| **TMT** (10/11/16/**18-plex**) | Isobaric amine reagent; reporter ions in MS2/MS3 | 16–18 | Multiplexed; one run = one experiment | Ratio compression; reporter-ion interference; cost |
| **iTRAQ** | Isobaric, predates TMT | 4 / 8 | Historic | Largely superseded by TMT |

Modern TMT-18plex (TMTpro) plus an Orbitrap Eclipse with **SPS-MS3** quantification is the high-precision benchmark for differential studies. For cohort-scale work, label-free DIA on an Orbitrap Astral or Bruker timsTOF Ultra is more cost-effective per sample.

## Instruments

The instrument shapes everything downstream.

| Instrument | Analyser | Strength | Typical use |
|---|---|---|---|
| **Orbitrap Astral** (Thermo, 2023) | Orbitrap + Astral | 200 Hz MS2, 6× faster than tribrid | DIA cohort, deep single-cell |
| **Orbitrap Eclipse / Ascend** | Orbitrap tribrid | SPS-MS3 TMT, ETD | Phosphoproteomics, TMT 18-plex |
| **timsTOF Ultra / SCP** (Bruker, 2023) | TIMS + Q-TOF | PASEF, ion-mobility separation | Fast DIA, single-cell |
| **timsTOF Pro 2** | TIMS + Q-TOF | Workhorse PASEF | DDA / diaPASEF |
| **Q Exactive HF-X** | Quadrupole-Orbitrap | Long-standing benchmark | Legacy DDA pipelines |

Ion mobility (TIMS, FAIMS) adds a fourth separation dimension on top of LC, m/z, and intensity, which is what lets timsTOF and the Astral push depth into the 10,000-protein range from 100 ng of input.

## Search engines and quant pipelines

The peptide-spectrum match (PSM) is the heart of bottom-up proteomics. Five tools dominate.

| Tool | Engine | Quant mode | Notes |
|---|---|---|---|
| **MaxQuant**[^3] (+ Andromeda[^4]) | Andromeda | LFQ, SILAC, TMT | The original free reference. Slow on large datasets. |
| **FragPipe**[^5] (MSFragger) | MSFragger | LFQ, TMT, DIA | Fastest open-source pipeline. Default for new labs. |
| **DIA-NN**[^2] | Custom neural net | Library-based + library-free DIA | The DIA reference. Library-free works well. |
| **Spectronaut** (Biognosys, closed) | Pulsar | DIA-only | Industry standard for clinical DIA. |
| **Proteome Discoverer** (Thermo) | Sequest HT + others | TMT, LFQ | Lab default if you have a Thermo instrument. |

A minimal FragPipe LFQ-MBR config for a tryptic experiment looks like:

```yaml
# fragpipe.workflow
database.db-path: 2024-02_UP000005640_human_canonical_isoforms.fasta
database.decoy-tag: rev_
peptide.search-method: LFQ-MBR
msfragger.precursor_mass_lower: -20
msfragger.precursor_mass_upper: 20
msfragger.precursor_mass_units: 1   # ppm
msfragger.fragment_mass_tolerance: 20
msfragger.fragment_mass_units: 1
msfragger.enzyme_name: trypsin
msfragger.allowed_missed_cleavages: 2
msfragger.variable_mods: 15.9949 M, 42.0106 [^   # ox-M, N-term acetyl
msfragger.fixed_mods: 57.0215 C                  # carbamidomethyl
ionquant.mbr: 1
ionquant.normalization: 1
peptideprophet.enabled: 1
proteinprophet.enabled: 1
```

The non-obvious parameters: **a reversed decoy database** for FDR estimation, **carbamidomethyl-C as a fixed modification** (the iodoacetamide alkylation step), **methionine oxidation as variable**, and **match-between-runs** to recover missing values across samples by retention-time alignment.

## The quantification model

For a peptide $p$ observed in sample $s$ with raw intensity $I_{ps}$, MaxLFQ[^6] estimates a per-protein log-ratio by solving a robust least-squares problem over all pairwise sample ratios for peptides mapping to that protein. The protein-level intensity is then anchored such that the geometric mean across samples matches the median peptide intensity. Two consequences:

1. **You need at least 2 peptides per protein** for stable quantification. Single-peptide IDs are inherently noisier.
2. **Imputation of missing values is a research question, not a button.** Common approaches: left-shifted Gaussian (assume missing = below detection), kNN, **MSstats** mixed-effects models, **DEqMS** with peptide-count weighting. Always report what you did.

## Differential analysis

The standard workflow once you have a protein × sample matrix:

```python
import pandas as pd
import numpy as np
from scipy import stats

# Log2 transform, drop proteins with too many NAs
df = pd.read_csv("proteinGroups.tsv", sep="\t", index_col="Protein.IDs")
intens = np.log2(df.filter(like="LFQ intensity") + 1)
intens = intens.loc[intens.notna().sum(axis=1) >= 0.7 * intens.shape[1]]

# Median-centre per sample
intens = intens - intens.median(axis=0)

# Two-group t-test with Benjamini-Hochberg
disease = [c for c in intens.columns if "tumor" in c]
control = [c for c in intens.columns if "norm" in c]
log2fc = intens[disease].mean(axis=1) - intens[control].mean(axis=1)
pvals = intens.apply(lambda r: stats.ttest_ind(r[disease], r[control],
                                                nan_policy="omit").pvalue, axis=1)

from statsmodels.stats.multitest import multipletests
qvals = multipletests(pvals.fillna(1.0), method="fdr_bh")[1]
```

For published work, swap the t-test for **limma**'s moderated empirical-Bayes statistic — it borrows information across proteins and is the de-facto standard for proteomics differential expression.

## PTM-specific proteomics

Post-translational modifications drive most signalling biology. Each PTM has its own enrichment chemistry:

- **Phosphoproteomics.** TiO₂ or IMAC enrichment for phospho-peptides. Localisation scoring (Andromeda PTM-score, A-score, ptmRS) matters because phospho-sites within the same peptide may be confused.
- **Ubiquitinomics.** Anti-K-ε-GG antibody enrichment of tryptic peptides carrying the di-glycine remnant.
- **Acetylomics.** Anti-acetyl-lysine immunoaffinity enrichment.
- **Glycoproteomics.** HILIC or lectin enrichment; intact-glycopeptide identification with tools like Byonic, MSFragger-Glyco, pGlyco. Glycan heterogeneity makes this the hardest PTM problem.

For phosphoproteomics, **Class I sites** (localisation score > 0.75) are the only ones you should call site-specific; everything else is a peptide-level claim.

## Interactomes — AP-MS, BioID, proximity labelling

Three ways to map protein-protein interactions in cells:

| Method | What's tagged | Captures | Caveat |
|---|---|---|---|
| **AP-MS** | Bait protein with epitope tag | Stable complexes | Loses transient interactions in wash steps |
| **BioID / TurboID** | Bait fused to promiscuous biotin ligase | Proximal proteins (10 nm radius) | Biotinylation labels neighbours, not partners |
| **APEX2** | Bait fused to engineered peroxidase | Proximal proteins (~20 nm), short pulse | Toxic H₂O₂ pulse; transfection-only |

Curated background contaminant lists (CRAPome) are essential — keratins, trypsin, BSA, and the bait itself dominate every pulldown.

## Spatial proteomics

Mapping proteins back to tissue coordinates is the youngest sub-field.

- **CITE-seq antibody panels** (Stoeckius et al., 2017)[^7] use DNA-barcoded antibodies read out by sequencing — the bridge between proteomics and single-cell transcriptomics. See [Single-cell → Single-cell ATAC & multimodal](../single-cell/multiomics.md).
- **Pixelgen Molecular Pixelation** uses oligonucleotide-tagged antibodies on cell surfaces to reconstruct a 3D molecular pixel graph — a true single-cell, single-molecule surface proteome.
- **Imaging mass cytometry / IMC** and **CODEX / PhenoCycler** image 40–60 metal-tagged or fluorescent-tagged antibodies on the same tissue section.
- **MALDI imaging mass spectrometry** rasterises a tissue section, recording a full mass spectrum per pixel. Antibody-free.

## AlphaFold and structure-aware interpretation

AlphaFold 2[^8] and the multimer variant put a near-experimental structure on essentially every protein in the human proteome. AlphaFold 3[^9] (2024) extends this to protein-ligand, protein-nucleic-acid, and protein-PTM complexes.

For a proteomics result this changes the interpretation:

- A phospho-site can be checked against the predicted structure for surface accessibility and proximity to a kinase docking groove.
- A confidently scored AlphaFold-Multimer complex (ipTM > 0.85) is now a publishable line of evidence for an AP-MS hit, especially for orphan interactions without crystallographic support.
- A variant of unknown significance can be scored by its predicted disruption of a binding interface.

Foundation models for protein sequence (ESM-3, ProtT5) — covered in [AI/ML → Foundation models](../ai/foundation-models.md) — sit alongside AlphaFold as the second pillar of structure-aware proteomics.

## Pitfalls

- **Reporting peptide IDs as proteins.** A peptide that maps to ten paralogues is not "ten proteins detected"; it is one protein group.
- **Forgetting decoy FDR per sample tier.** Peptide FDR, protein FDR, and site FDR are different. Most experiments collapse this and over-report.
- **TMT ratio compression.** Co-isolated interfering peptides shrink fold-changes. SPS-MS3 fixes most of it; report which mode you used.
- **DIA library mismatched to sample type.** A library built on HEK293 will under-quantify liver-specific proteins. Use library-free or build a matched library.
- **Match-between-runs across batches.** MBR only works within batches with shared retention-time anchors; do not let it cross instrument runs months apart.
- **Imputing missing values then running t-tests.** Imputation that pretends missing means a number changes the test's null distribution. Use models (MSstats, limma + mixed-effects) that handle missing-at-random vs missing-not-at-random explicitly.

## References

1. **Gillet LC, Navarro P, Tate S, et al.** Targeted data extraction of MS/MS spectra by SWATH-MS. *Mol Cell Proteomics.* 2012;11(6):O111.016717. [doi:10.1074/mcp.O111.016717](https://doi.org/10.1074/mcp.O111.016717)
2. **Demichev V, Messner CB, Vernardis SI, Lilley KS, Ralser M.** DIA-NN: neural networks and interference correction enable deep proteome coverage in high throughput. *Nat Methods.* 2020;17:41-44. [doi:10.1038/s41592-019-0638-x](https://doi.org/10.1038/s41592-019-0638-x)
3. **Cox J, Mann M.** MaxQuant enables high peptide identification rates, individualized p.p.b.-range mass accuracies and proteome-wide protein quantification. *Nat Biotechnol.* 2008;26:1367-1372. [doi:10.1038/nbt.1511](https://doi.org/10.1038/nbt.1511)
4. **Cox J, Neuhauser N, Michalski A, et al.** Andromeda: a peptide search engine integrated into the MaxQuant environment. *J Proteome Res.* 2011;10(4):1794-1805. [doi:10.1021/pr101065j](https://doi.org/10.1021/pr101065j)
5. **Kong AT, Leprevost FV, Avtonomov DM, Mellacheruvu D, Nesvizhskii AI.** MSFragger: ultrafast and comprehensive peptide identification in mass spectrometry-based proteomics. *Nat Methods.* 2017;14:513-520. [doi:10.1038/nmeth.4256](https://doi.org/10.1038/nmeth.4256)
6. **Cox J, Hein MY, Luber CA, Paron I, Nagaraj N, Mann M.** Accurate proteome-wide label-free quantification by delayed normalization and maximal peptide ratio extraction, termed MaxLFQ. *Mol Cell Proteomics.* 2014;13(9):2513-2526. [doi:10.1074/mcp.M113.031591](https://doi.org/10.1074/mcp.M113.031591)
7. **Stoeckius M, Hafemeister C, Stephenson W, et al.** Simultaneous epitope and transcriptome measurement in single cells. *Nat Methods.* 2017;14:865-868. [doi:10.1038/nmeth.4380](https://doi.org/10.1038/nmeth.4380)
8. **Jumper J, Evans R, Pritzel A, et al.** Highly accurate protein structure prediction with AlphaFold. *Nature.* 2021;596:583-589. [doi:10.1038/s41586-021-03819-2](https://doi.org/10.1038/s41586-021-03819-2)
9. **Abramson J, Adler J, Dunger J, et al.** Accurate structure prediction of biomolecular interactions with AlphaFold 3. *Nature.* 2024;630:493-500. [doi:10.1038/s41586-024-07487-w](https://doi.org/10.1038/s41586-024-07487-w)
10. **Choi M, Chang C-Y, Clough T, et al.** MSstats: an R package for statistical analysis of quantitative mass spectrometry-based proteomic experiments. *Bioinformatics.* 2014;30(17):2524-2526. [doi:10.1093/bioinformatics/btu305](https://doi.org/10.1093/bioinformatics/btu305)

## Where to next

[Metabolomics](metabolomics.md) — the small-molecule layer, where MS is still the workhorse but the annotation problem is far harder.
