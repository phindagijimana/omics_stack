# Microbiomics

> Mostly someone else's genome — bacteria, archaea, viruses, fungi — measured *in situ*. The analysis is conceptually simple and statistically tricky.

A human gut contains ~10¹³ bacterial cells and >1000 species at >0.1% abundance. Microbiomics is the only omics layer where the units of measurement are themselves uncertain (which species? which strain? which gene?), the data are explicitly compositional, and the host-microbe boundary makes integration genuinely interdisciplinary. This chapter covers the three core technologies, the modern tool stack, the diversity statistics that the field cannot agree on, and the compositional pitfalls that catch every newcomer.

## Three core technologies

| Technology | What you sequence | Resolution | Use |
|---|---|---|---|
| **16S rRNA amplicon** | PCR-amplified ~250 bp from V3–V4 (or V4) of bacterial 16S | Genus, sometimes species | Cheap, fast taxonomic profiling at scale; *bacteria + archaea only* |
| **Shotgun metagenomics** | All DNA in the sample | Species, often strain | Functional + taxonomic profiling; viruses, fungi, eukaryotes; cost-scales |
| **Metatranscriptomics** | All RNA | Active gene expression | What the community is *doing*, not just present |

Other amplicons exist for non-bacterial domains: **ITS** (fungi), **18S** (eukaryotes), **rbcL / matK** (plants). Always pick the amplicon that hits your target domain.

```mermaid
flowchart LR
    SAMP["Sample<br/>(stool, swab, soil)"] --> DNA["DNA extraction"]
    DNA -->|PCR primers V3-V4| AMP["16S amplicon"]
    DNA -->|no PCR| SHOT["Shotgun WGS"]
    SAMP --> RNA["RNA extraction"]
    RNA --> META["Metatranscriptome"]
    AMP --> DADA["DADA2 / QIIME2<br/>ASVs"]
    SHOT --> TAX["MetaPhlAn / Kraken2"]
    SHOT --> FUNC["HUMAnN3 pathways"]
    META --> EXPR["Per-gene expression"]
    style SAMP fill:#fff,stroke:#888
    style DADA fill:#e0e0ff,stroke:#444
    style TAX fill:#e0e0ff,stroke:#444
    style FUNC fill:#e0e0ff,stroke:#444
```

## 16S — DADA2 and the end of OTUs

For two decades the field clustered 16S reads into **operational taxonomic units (OTUs)** at 97% identity. DADA2[^1] showed this was unnecessary — Illumina error profiles can be modelled and *exact* amplicon sequence variants (ASVs) inferred at single-nucleotide resolution. The benefits are large:

- ASVs are reproducible across studies (an ASV from your study is the same DNA string as an ASV from any other), OTUs are not.
- ASVs preserve sub-species variation that OTU clustering destroys.
- ASVs work with any reference taxonomy (SILVA, Greengenes2, GTDB).

DADA2 (R) or its QIIME2 plugin is now the default. A minimal DADA2 call:

```r
library(dada2)
# Quality-filter + truncate to where Phred drops
filtFs <- file.path("filt", paste0(sample.names, "_F.fastq.gz"))
filtRs <- file.path("filt", paste0(sample.names, "_R.fastq.gz"))
filterAndTrim(fnFs, filtFs, fnRs, filtRs,
              truncLen = c(240, 200), maxEE = c(2, 2), rm.phix = TRUE)

# Learn the error model from a subset of reads
errF <- learnErrors(filtFs)
errR <- learnErrors(filtRs)

# Infer ASVs
dadaFs <- dada(filtFs, err = errF)
dadaRs <- dada(filtRs, err = errR)
mergers <- mergePairs(dadaFs, filtFs, dadaRs, filtRs)
seqtab  <- makeSequenceTable(mergers)
seqtab.nochim <- removeBimeraDenovo(seqtab)

# Assign taxonomy against SILVA 138.1
taxa <- assignTaxonomy(seqtab.nochim, "silva_nr99_v138.1.fa.gz")
```

QIIME2[^2] wraps DADA2, vsearch, MAFFT, FastTree, and the diversity / differential-abundance machinery in a single reproducible-artefact framework. For new labs, **QIIME2** is the production default; raw DADA2 is for when you want full control of the pipeline.

## Shotgun taxonomic profiling

Three families of tool, each with a different speed/accuracy trade-off.

| Tool | Approach | Notes |
|---|---|---|
| **MetaPhlAn 4**[^3] | Clade-specific marker genes from ~26,000 species genomes | Species-level; quantitative; the modern default |
| **Kraken2**[^4] + Bracken | k-mer-based exact matching to NCBI; Bayesian re-estimation | Fast; sensitive but with false-positive species when k-mer reference is permissive |
| **MetaBuli** (2024) | k-mer with metabuli's taxonomy-aware scoring | Newest; good on contaminated references |
| **mOTUs3** | Marker genes including uncultured organisms | Captures dark microbiome better than MetaPhlAn |
| **Centrifuge / Kaiju / KMCP** | Various | Niche or legacy |

A common 2024 stack: **MetaPhlAn 4** for the headline species table, **Kraken2 + Bracken** as a sensitive complement, and **StrainPhlAn** for strain-level resolution when single-strain dominance matters (mother-infant transmission, persistence studies).

## Functional profiling — HUMAnN 3

Knowing *who* is present matters less for many questions than knowing *what they can do*. **HUMAnN 3**[^5] maps shotgun reads to UniRef gene families and then to MetaCyc pathways, producing per-sample pathway abundance and coverage. The pipeline stages:

1. **MetaPhlAn 4** identifies species present.
2. **Reads are mapped** to the pan-genomes of those species (nucleotide search) and to UniRef90 (protein search) for the leftovers.
3. **Gene-family abundance** is computed per organism and summed.
4. **MetaCyc / KEGG pathway abundance** is reconstructed from gene families.

The output `*_pathabundance.tsv` is what feeds downstream statistics. For an antibiotic-resistance angle, **CARD-RGI** or **AMRFinderPlus** map reads to resistance-gene databases.

## Diversity — α and β

The headline summaries of any community-ecology dataset.

| Metric | Question | Formula sketch |
|---|---|---|
| **Richness** | How many taxa? | Count of non-zero ASVs |
| **Chao1** | Richness with rare-taxa correction | $S_{obs} + f_1^2 / (2 f_2)$ |
| **Shannon $H'$** | Even or dominated? | $-\sum p_i \ln p_i$ |
| **Simpson $1-D$** | Concentration of dominance | $1 - \sum p_i^2$ |
| **Faith PD** | Phylogenetic breadth | Total branch length on a tree spanning the present taxa |

**β diversity** measures distance *between* samples:

- **Bray-Curtis** — abundance-weighted, no phylogeny. The most-used.
- **Jaccard** — presence/absence only.
- **UniFrac (weighted / unweighted)**[^6] — phylogeny-aware; counts shared branch length.
- **Aitchison distance** — Euclidean on centred-log-ratio-transformed (CLR) compositions; the principled choice for compositional data.

Rarefaction (subsampling all samples to a common depth) is the field's standard fix for unequal sequencing depth — controversial in statistics literature (McMurdie & Holmes, 2014, "rarefaction is inadmissible") but in practice nothing has replaced it for diversity calculations.

## PERMANOVA — testing community structure

The standard test for "do groups differ in community composition" is **PERMANOVA** (Anderson, 2001), implemented in `vegan::adonis2`. It partitions a distance matrix into within-group and between-group sums of squares and tests the F-statistic by permuting the group labels:

```r
library(vegan)
adonis2(braycurtis_dist ~ disease_status + age + sex,
        data = metadata, permutations = 9999, by = "margin")
```

The `by = "margin"` is important — without it, terms are tested sequentially and order matters. PERMANOVA is sensitive to **dispersion differences** as well as location differences; pair it with `betadisper` to disentangle.

## Compositionality — the elephant

Sequencing data are not abundances. They are *proportions* of a fixed read budget. If species A blooms 100-fold, every other species' read fraction shrinks even if its absolute abundance is unchanged. Aitchison (1986) showed that the right geometry for compositional data is the **simplex**, not Euclidean space — and that standard log-ratios are the only transformations that respect the simplex.

| Transform | Formula | Use |
|---|---|---|
| **ALR** (additive log-ratio) | $\log(x_i / x_D)$ for a chosen reference taxon $D$ | Choice of reference is arbitrary |
| **CLR** (centred log-ratio) | $\log(x_i / g(x))$ where $g$ is the geometric mean | Symmetric; the default |
| **ILR** (isometric log-ratio) | Orthonormal basis on the simplex | Statistically cleanest, hardest to interpret |

A practical workflow: **pseudo-count zeroes** (replace 0 with 0.5 or use Bayesian-multiplicative replacement via `zCompositions::cmultRepl`), then **CLR-transform**, then apply standard linear models. Tools that wrap this:

- **ANCOM**[^7] / **ANCOM-BC**[^8] — additive log-ratio tests with bias correction.
- **MaAsLin 2**[^9] — multivariable linear models on log-transformed abundances with random effects for repeated measures.
- **ALDEx2** — Monte-Carlo sampling from a Dirichlet prior for compositional inference.
- **Songbird / mmvec** — neural-network differential abundance.

If you publish a "differentially abundant taxon" without addressing compositionality, expect the reviewer to ask. **MaAsLin 2** is the practical default for cohort-scale work; **ANCOM-BC** for two-group comparisons with severe compositional confounding.

## Strain-level analysis

A species-level call misses real biology: gut commensals like *Bacteroides fragilis* have distinct strains with distinct toxin profiles. Two tools:

- **StrainPhlAn**[^3] reconstructs per-sample SNP profiles of MetaPhlAn marker genes and compares them across samples — useful for transmission and persistence studies.
- **inStrain**[^10] operates on assembled genomes or curated references, computing population-level metrics (nucleotide diversity, fixation, recombination signals) within and between samples.

## Host-microbiome integration

Once you have microbiome data alongside host genomics, transcriptomics, metabolomics, or clinical phenotypes, the integration problem is non-trivial because the modalities are compositional / count / continuous / categorical, and the samples are matched but the features are not.

| Tool | What it does |
|---|---|
| **HALLA** | Hierarchical all-against-all association across two omics tables with multiple-testing correction within blocks |
| **MMINP** | Microbiome-metabolome integration via cross-domain projection |
| **mmvec** | Neural network for microbe-metabolite co-occurrence |
| **MOFA+** | Factor model treating microbiome as a count modality (see [Integration methods](integration.md)) |
| **DIABLO / mixOmics** | Sparse multi-block PLS for matched cohorts |

For mechanistic claims (microbe X produces metabolite Y, which signals to host gene Z), **gnotobiotic mouse models** plus targeted metabolomics remain the gold standard.

## Body-site differences

Different niches need different analysis defaults.

| Site | Dominant phyla | Diversity | Caveats |
|---|---|---|---|
| **Gut** | Bacteroidetes, Firmicutes | High | Bristol stool score; sample-collection delay shifts community |
| **Oral** | Streptococcus, Prevotella, Veillonella | Moderate | Distinct sub-sites (saliva, plaque, tongue) cluster apart |
| **Skin** | Cutibacterium, Staphylococcus, Corynebacterium | Lower | Body site (palm vs scalp) > host individuality |
| **Vaginal** | Lactobacillus-dominated states | Low | Discrete community state types (CST I–V); pH-driven |
| **Lung** | Lower-biomass, easy contamination | Moderate | Critical to include reagent controls; "kit-ome" contamination dominates low-biomass samples |

For low-biomass body sites (lung, skin, blood), **include negative-control extractions and sequence them**; the kit and reagent microbiome ("kitome") otherwise contaminates the result. The **decontam** R package flags features whose prevalence is correlated with low DNA concentration.

## Pitfalls

- **OTU clustering in 2024.** Use ASVs.
- **Reporting relative abundances as "abundance".** They are proportions; absolute load requires qPCR or flow cytometry (Vandeputte et al., 2017).
- **Forgetting Bristol stool score** in gut studies — stool consistency is a strong covariate of community composition.
- **Low-biomass without contamination controls.** Decontam your inputs.
- **PERMANOVA on highly unbalanced groups.** The test is sensitive to dispersion; check with `betadisper`.
- **Differential abundance with Wilcoxon on relative abundances.** The compositional null is not the same as the marginal null. Use ANCOM-BC or MaAsLin 2.
- **Single primer pair.** V4 misses some clades; V1-V2 misses others. For cross-study comparability, use the primer set the reference cohort used.
- **Conflating species with strains.** "*E. coli* present" is not a strain-level claim.

## References

1. **Callahan BJ, McMurdie PJ, Rosen MJ, Han AW, Johnson AJA, Holmes SP.** DADA2: high-resolution sample inference from Illumina amplicon data. *Nat Methods.* 2016;13:581-583. [doi:10.1038/nmeth.3869](https://doi.org/10.1038/nmeth.3869)
2. **Bolyen E, Rideout JR, Dillon MR, et al.** Reproducible, interactive, scalable and extensible microbiome data science using QIIME 2. *Nat Biotechnol.* 2019;37:852-857. [doi:10.1038/s41587-019-0209-9](https://doi.org/10.1038/s41587-019-0209-9)
3. **Blanco-Míguez A, Beghini F, Cumbo F, et al.** Extending and improving metagenomic taxonomic profiling with uncharacterized species using MetaPhlAn 4. *Nat Biotechnol.* 2023;41:1633-1644. [doi:10.1038/s41587-023-01688-w](https://doi.org/10.1038/s41587-023-01688-w)
4. **Wood DE, Lu J, Langmead B.** Improved metagenomic analysis with Kraken 2. *Genome Biol.* 2019;20:257. [doi:10.1186/s13059-019-1891-0](https://doi.org/10.1186/s13059-019-1891-0)
5. **Beghini F, McIver LJ, Blanco-Míguez A, et al.** Integrating taxonomic, functional, and strain-level profiling of diverse microbial communities with bioBakery 3. *eLife.* 2021;10:e65088. [doi:10.7554/eLife.65088](https://doi.org/10.7554/eLife.65088)
6. **Lozupone C, Knight R.** UniFrac: a new phylogenetic method for comparing microbial communities. *Appl Environ Microbiol.* 2005;71(12):8228-8235. [doi:10.1128/AEM.71.12.8228-8235.2005](https://doi.org/10.1128/AEM.71.12.8228-8235.2005)
7. **Mandal S, Van Treuren W, White RA, et al.** Analysis of composition of microbiomes: a novel method for studying microbial composition. *Microb Ecol Health Dis.* 2015;26:27663. [doi:10.3402/mehd.v26.27663](https://doi.org/10.3402/mehd.v26.27663)
8. **Lin H, Peddada SD.** Analysis of compositions of microbiomes with bias correction. *Nat Commun.* 2020;11:3514. [doi:10.1038/s41467-020-17041-7](https://doi.org/10.1038/s41467-020-17041-7)
9. **Mallick H, Rahnavard A, McIver LJ, et al.** Multivariable association discovery in population-scale meta-omics studies. *PLoS Comput Biol.* 2021;17(11):e1009442. [doi:10.1371/journal.pcbi.1009442](https://doi.org/10.1371/journal.pcbi.1009442)
10. **Olm MR, Crits-Christoph A, Bouma-Gregson K, et al.** inStrain profiles population microdiversity from metagenomic data. *Nat Biotechnol.* 2021;39:727-736. [doi:10.1038/s41587-020-00797-0](https://doi.org/10.1038/s41587-020-00797-0)
11. **Gloor GB, Macklaim JM, Pawlowsky-Glahn V, Egozcue JJ.** Microbiome datasets are compositional: and this is not optional. *Front Microbiol.* 2017;8:2224. [doi:10.3389/fmicb.2017.02224](https://doi.org/10.3389/fmicb.2017.02224)

## Where to next

[Integration methods](integration.md) — once you have proteomics, metabolomics, epigenomics, and microbiomics tables for the same cohort, how do you analyse them together?
