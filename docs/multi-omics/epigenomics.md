# Epigenomics

> Methylation, accessibility, histone marks, and the 3D folding of the genome. The instructions for how the same DNA reads differently in different cells.

The epigenome is the regulatory layer that sits between genotype and transcriptome. Three measurable axes — **DNA methylation**, **chromatin accessibility / histone modifications**, and **3D genome architecture** — each have their own chemistry, their own pipelines, and their own statistical pitfalls. This chapter walks through all three at the depth needed to read a paper critically and run a reasonable pipeline.

## DNA methylation chemistry

In mammals, methylation is overwhelmingly 5-methylcytosine (5mC) in a CpG context. There are roughly 28 million CpGs in the human genome; about 60–80% are methylated in any given cell type, the rest cluster in **CpG islands** at promoters which are usually unmethylated.

A handful of other marks matter:

- **5-hydroxymethylcytosine (5hmC)** — TET-oxidised 5mC, intermediate in active demethylation, enriched in brain.
- **6-methyladenine (6mA)** — abundant in bacteria and lower eukaryotes; rare and contested in mammals.
- **Non-CpG methylation (CpH)** — enriched in neurons and pluripotent cells.

The classical wet-lab problem: sequencing cannot directly distinguish C from 5mC because both base-pair with G. You have to convert one to the other chemically.

## Bisulfite, EM, and oxBS

Three conversion chemistries dominate.

| Method | Chemistry | Reads | What it sees | Caveats |
|---|---|---|---|---|
| **Bisulfite (WGBS, RRBS)** | Sodium bisulfite deaminates unmethylated C → U → T; 5mC is protected | C in reads = methylated; T = unmethylated | 5mC + 5hmC together | Harsh chemistry degrades DNA; 99%+ conversion efficiency required |
| **EM-seq** (NEB, 2019) | Enzymatic: TET2 + β-glucosyltransferase protect 5mC/5hmC; APOBEC deaminates unmodified C | Same readout as bisulfite | 5mC + 5hmC | Gentler, longer inserts, better coverage uniformity |
| **oxBS-seq** | Ox treatment first oxidises 5hmC → 5fC, then bisulfite | 5mC only when subtracted from WGBS | 5mC alone, 5hmC by difference | Requires paired runs |
| **Long-read direct (Nanopore, PacBio HiFi)** | Native current / kinetic signal differs at 5mC | Direct base-resolution call | 5mC, 5hmC, 6mA, in CpG and CpH | Higher per-read error; needs Remora / DeepSignal / DeepMod basecaller |

**WGBS** is the gold standard for genome-wide coverage but expensive (~30× per sample for confident calls). **RRBS** uses MspI digestion to enrich CpG-rich regions, covering ~10% of CpGs for a fraction of the cost. **EM-seq** is increasingly the default for new projects — it converts more cleanly and produces longer fragments, which improves alignment to repetitive regions.

## Methylation arrays

For population-scale work the Illumina methylation array is dominant.

| Array | CpGs | Use |
|---|---|---|
| **HumanMethylation27** (2008) | 27k | Largely retired; legacy datasets only |
| **HumanMethylation450** (2011) | 450k | Bulk of TCGA / EWAS catalogue |
| **EPIC v1** (2016) | 850k | Standard since ~2018 |
| **EPIC v2** (2023) | 935k | Probes redesigned, hg38-native, extended enhancer coverage |

The array reads two intensities per CpG (methylated and unmethylated probes) and reports a **β-value** (methylated / total, in `[0,1]`) or an **M-value** ($\log_2(\beta / (1-\beta))$, more Gaussian for statistics). Use β for biological interpretation, M for differential testing.

Tools: **minfi**[^1] for IDAT loading, normalisation (SWAN, funnorm, BMIQ), and probe-level QC; **ChAMP** as an alternative; **sesame** for v2 array support.

## Pipelines

```mermaid
flowchart LR
    FASTQ["FASTQ"] --> TRIM["Adapter / quality trim<br/>(TrimGalore)"]
    TRIM --> ALIGN["Bisulfite aligner<br/>(Bismark, bwa-meth, BSBolt)"]
    ALIGN --> EXTRACT["Methylation call<br/>per CpG"]
    EXTRACT --> COV["coverage / bedGraph"]
    COV --> DMP["Differential CpG<br/>(methylKit, DSS, bsseq)"]
    COV --> DMR["Differential region<br/>(metilene, dmrseq, BSmooth)"]
    style FASTQ fill:#fff,stroke:#888
    style DMP fill:#e0e0ff,stroke:#444
    style DMR fill:#e0e0ff,stroke:#444
```

| Tool | Role | Notes |
|---|---|---|
| **Bismark**[^2] | Bisulfite aligner | The reference; Bowtie2-based, handles paired-end |
| **bwa-meth** | Fast bisulfite alignment | Faster than Bismark on large genomes |
| **methylKit**[^3] | DMP / DMR in R | Logistic regression with overdispersion |
| **bsseq + BSmooth** | Smoothed methylation estimation | Better behaviour at low coverage |
| **DSS** | Bayesian DMR | Empirical-Bayes shrinkage |
| **metilene** | Segmentation-based DMR | Fast, no annotation prior needed |
| **minfi**[^1] | Array preprocessing + DMP/DMR | Standard for EPIC analysis |

## Differential analysis

Two conceptually distinct questions:

- **Differentially methylated positions (DMPs).** A single CpG with a methylation difference. Tested per CpG with FDR control across ~450k–900k tests.
- **Differentially methylated regions (DMRs).** A contiguous stretch of CpGs all shifting in the same direction. Biologically more interpretable (regulatory elements are regional), statistically harder (the test depends on a definition of "region").

For arrays:

```r
library(minfi)
rgSet  <- read.metharray.exp(targets = targets)
gmSet  <- preprocessFunnorm(rgSet)
betas  <- getBeta(gmSet)
mvals  <- getM(gmSet)

# Drop SNP-overlapping and cross-reactive probes
gmSet <- dropLociWithSnps(gmSet, snps = c("CpG", "SBE"), maf = 0.05)

# Surrogate-variable correction for unknown confounders
library(sva)
sv   <- sva(mvals, model.matrix(~ group, data = pheno))
design <- model.matrix(~ group + sv$sv, data = pheno)

library(limma)
fit  <- eBayes(lmFit(mvals, design))
dmps <- topTable(fit, coef = "groupcase", number = Inf, sort.by = "P")
```

The non-obvious steps: drop probes overlapping common SNPs (a SNP under the probe masquerades as differential methylation); **adjust for cell composition**. Whole blood is 60-70% neutrophils whose proportion varies with disease, so deconvolute with **Houseman** reference panels or the **EpiDISH** algorithm and put cell-type estimates in the model.

## Chromatin accessibility — ATAC-seq

ATAC-seq[^4] uses a hyperactive Tn5 transposase loaded with sequencing adapters to fragment open chromatin in a single cubic enzymatic step. From 50,000 cells (bulk) or single cells (scATAC; covered in [Single-cell → Single-cell ATAC & multimodal](../single-cell/multiomics.md)) you get a base-resolution map of accessible regulatory elements.

Standard pipeline:

1. **Adapter trim → bowtie2 / bwa align → MarkDuplicates.**
2. **Filter** chrM (mitochondrial reads dominate poorly-prepared libraries) and ENCODE blacklist regions.
3. **Shift +4 / −5 bp** to account for Tn5's offset insertion footprint.
4. **Peak call** with MACS3[^5] (`--nomodel --shift -75 --extsize 150`).
5. **Compute consensus peak set** across replicates with the **IDR** (irreproducible discovery rate) framework.
6. **Footprinting** — use TOBIAS or HINT-ATAC to detect transcription-factor binding sites within peaks.

Quality metrics that matter: **TSS enrichment score > 6** (signal-to-noise around transcription start sites), **fraction of reads in peaks (FRiP) > 0.3**, **library complexity** (PBC1 > 0.7), and a clear **nucleosomal fragment-size distribution** (mononucleosome peak around 200 bp).

## ChIP-seq, CUT&Tag, CUT&RUN

Three ways to map a specific protein-DNA interaction.

| Method | Chemistry | Cells needed | Resolution | Background |
|---|---|---|---|---|
| **ChIP-seq** | Crosslink + sonicate + IP | 10⁶+ | 200–500 bp | High; depends on antibody |
| **CUT&RUN** (Skene & Henikoff, 2017) | pA-MNase tethered to antibody, in nuclei | 10³–10⁵ | 50–200 bp | Low |
| **CUT&Tag** (Kaya-Okur, 2019) | pA-Tn5 tethered to antibody | 10²–10⁴ | 50–200 bp | Very low |

CUT&Tag is now the practical default for histone marks and abundant DNA-binding factors because of the cell-number savings and lower background. ChIP-seq remains necessary for low-abundance or sequence-specific factors where the antibody works only in crosslinked conditions.

Peak calling with MACS3:

```bash
macs3 callpeak \
  -t sample.dedup.bam \
  -c input.dedup.bam \
  -f BAMPE -g hs \
  --broad --broad-cutoff 0.1 \   # broad for H3K27me3, H3K9me3
  -n sample --outdir peaks/
```

Use `--broad` for repressive marks (H3K27me3, H3K9me3, H3K36me3) which spread over kilobases; default narrow-peak mode for sharp marks (H3K4me3, H3K27ac) and transcription factors.

## IDR — the reproducibility framework

For a published dataset you want peaks that **reproduce** across replicates. The **irreproducible discovery rate** framework[^6] ranks peaks by score in each replicate, fits a copula to the rank pairs, and reports the probability that each rank is consistent vs noise. ENCODE's standard is **IDR < 0.05** for consensus peaks across two true biological replicates.

## Histone-modification atlases

The Roadmap Epigenomics[^7] and ENCODE consortia have profiled the core histone marks (H3K4me1/3, H3K27ac, H3K27me3, H3K36me3, H3K9me3) across hundreds of tissues. The **ChromHMM** chromatin-state segmentation produces a per-tissue annotation (active TSS, weak enhancer, polycomb-repressed, …) that you can overlay on your own peak calls. For trait-mapping work, the **LDSC / S-LDSC partitioned heritability** framework lets you ask whether GWAS heritability for a disease concentrates in a specific cell type's open chromatin.

## 3D genome — Hi-C and Micro-C

The genome folds. Hi-C[^8] crosslinks proximal DNA, cuts it with a restriction enzyme (typically MboI or DpnII), ligates the proximal ends, and sequences the chimeric junctions. The result is a **contact matrix** at 1 kb–1 Mb resolution.

| Method | Resolution | Notes |
|---|---|---|
| **Hi-C** (original) | ~1 Mb (sub-kb at huge depth) | DSG + formaldehyde + 6-cutter |
| **In-situ Hi-C** | ~1 kb | The modern default |
| **Micro-C** | Sub-100 bp | Uses MNase instead of restriction enzyme; nucleosome-resolution contact maps |
| **Capture Hi-C** | Promoter–enhancer focused | Enriches contacts at a target set |
| **HiChIP / ChIA-PET** | Mark-specific | Hi-C + IP for H3K27ac, CTCF, etc. |

Tools: **HiC-Pro**[^9] (raw → cool/hic), **HiCUP** (alignment + filtering), **cooltools** (downstream analysis), **Juicer / juicer_tools**, **FAN-C**. Features called from contact matrices include **A/B compartments** (~Mb-scale), **topologically associating domains (TADs)** at sub-Mb scale, and **chromatin loops** (point contacts often at CTCF-bound anchors).

## Methylation age clocks

A surprising clinical application: methylation at a few hundred CpGs predicts chronological age within 2–4 years, and the residual ("epigenetic age acceleration") predicts mortality.

| Clock | Year | Inputs | Predicts | Notes |
|---|---|---|---|---|
| **Horvath**[^10] | 2013 | 353 CpGs from 450k array | Chronological age across tissues | Pan-tissue, the original |
| **Hannum** | 2013 | 71 CpGs (blood) | Chronological age in blood | Tissue-specific |
| **PhenoAge** (Levine 2018) | 2018 | 513 CpGs | "Biological age" calibrated to mortality | Better mortality prediction than Horvath |
| **GrimAge** (Lu 2019) | 2019 | 1030 CpGs + sex + chrono age | Lifespan, time-to-disease | Best mortality discriminator |
| **DunedinPACE** (Belsky 2022) | 2022 | 173 CpGs | Pace of biological ageing | Single-time-point estimate of rate |

These clocks are commodity tools — run them on any methylation dataset with **methylclock** or **methylCIPHER**. The interpretation needs care: "epigenetic age acceleration" is not a measurement of cellular ageing in any mechanistic sense, but it tracks chronic disease, smoking, and adiposity, and tracks responses to interventions in some trials.

## Pitfalls

- **Cell composition confounding.** Whole-blood methylation reflects neutrophil fraction more strongly than disease status. Deconvolute or sort.
- **SNP-overlapping probes.** A common SNP under a probe shifts apparent methylation up to 100%. Filter against dbSNP.
- **Reporting array CpGs by ID instead of coordinates.** EPIC v1 → v2 changed probe IDs; cross-version comparisons need coordinate-based mapping.
- **ATAC-seq dominated by chrM.** A library that is 80% mitochondrial is a Tn5 input problem, not biology.
- **Calling ChIP-seq peaks without input control.** Open chromatin shows up as peaks for any antibody; the input subtracts the background.
- **TAD boundaries reported from low-depth Hi-C.** You need ~1 billion contacts for confident TAD calls at 25 kb resolution; less is qualitative only.
- **Epigenetic clocks across array versions.** The Horvath clock's CpG list intersects only ~95% with EPIC v2. Use clocks calibrated for the array you actually ran.

## Pipelines worth knowing

| Pipeline | What | Why |
|---|---|---|
| **nf-core/methylseq** | WGBS / EM-seq | Production-grade Nextflow |
| **nf-core/atacseq** | ATAC-seq | Production-grade Nextflow |
| **nf-core/chipseq** | ChIP-seq | Production-grade Nextflow |
| **nf-core/hic** | Hi-C | HiC-Pro under the hood |
| **ENCODE pipelines** | All of the above | Reference implementations, WDL/Cromwell |

For Nextflow pipeline mechanics, see [Data engineering → Workflow languages](../data-engineering/workflows.md).

## References

1. **Aryee MJ, Jaffe AE, Corrada-Bravo H, et al.** Minfi: a flexible and comprehensive Bioconductor package for the analysis of Infinium DNA methylation microarrays. *Bioinformatics.* 2014;30(10):1363-1369. [doi:10.1093/bioinformatics/btu049](https://doi.org/10.1093/bioinformatics/btu049)
2. **Krueger F, Andrews SR.** Bismark: a flexible aligner and methylation caller for Bisulfite-Seq applications. *Bioinformatics.* 2011;27(11):1571-1572. [doi:10.1093/bioinformatics/btr167](https://doi.org/10.1093/bioinformatics/btr167)
3. **Akalin A, Kormaksson M, Li S, et al.** methylKit: a comprehensive R package for the analysis of genome-wide DNA methylation profiles. *Genome Biol.* 2012;13:R87. [doi:10.1186/gb-2012-13-10-r87](https://doi.org/10.1186/gb-2012-13-10-r87)
4. **Buenrostro JD, Giresi PG, Zaba LC, Chang HY, Greenleaf WJ.** Transposition of native chromatin for fast and sensitive epigenomic profiling of open chromatin, DNA-binding proteins and nucleosome position. *Nat Methods.* 2013;10:1213-1218. [doi:10.1038/nmeth.2688](https://doi.org/10.1038/nmeth.2688)
5. **Zhang Y, Liu T, Meyer CA, et al.** Model-based analysis of ChIP-Seq (MACS). *Genome Biol.* 2008;9:R137. [doi:10.1186/gb-2008-9-9-r137](https://doi.org/10.1186/gb-2008-9-9-r137)
6. **Li Q, Brown JB, Huang H, Bickel PJ.** Measuring reproducibility of high-throughput experiments. *Ann Appl Stat.* 2011;5(3):1752-1779. [doi:10.1214/11-AOAS466](https://doi.org/10.1214/11-AOAS466)
7. **Roadmap Epigenomics Consortium, Kundaje A, Meuleman W, et al.** Integrative analysis of 111 reference human epigenomes. *Nature.* 2015;518:317-330. [doi:10.1038/nature14248](https://doi.org/10.1038/nature14248)
8. **Lieberman-Aiden E, van Berkum NL, Williams L, et al.** Comprehensive mapping of long-range interactions reveals folding principles of the human genome. *Science.* 2009;326(5950):289-293. [doi:10.1126/science.1181369](https://doi.org/10.1126/science.1181369)
9. **Servant N, Varoquaux N, Lajoie BR, et al.** HiC-Pro: an optimized and flexible pipeline for Hi-C data processing. *Genome Biol.* 2015;16:259. [doi:10.1186/s13059-015-0831-x](https://doi.org/10.1186/s13059-015-0831-x)
10. **Horvath S.** DNA methylation age of human tissues and cell types. *Genome Biol.* 2013;14:R115. [doi:10.1186/gb-2013-14-10-r115](https://doi.org/10.1186/gb-2013-14-10-r115)
11. **Kaya-Okur HS, Wu SJ, Codomo CA, et al.** CUT&Tag for efficient epigenomic profiling of small samples and single cells. *Nat Commun.* 2019;10:1930. [doi:10.1038/s41467-019-09982-5](https://doi.org/10.1038/s41467-019-09982-5)
12. **Skene PJ, Henikoff S.** An efficient targeted nuclease strategy for high-resolution mapping of DNA binding sites. *eLife.* 2017;6:e21856. [doi:10.7554/eLife.21856](https://doi.org/10.7554/eLife.21856)

## Where to next

[Microbiomics](microbiomics.md) — the omics layer that lives outside the host genome.
