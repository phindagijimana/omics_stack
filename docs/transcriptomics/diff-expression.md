# Differential expression

> Given a count matrix and a sample-level design, find the genes whose expression depends on the condition. Two decades of statistical work compressed into one `DESeq()` call.

The differential-expression problem looks like a t-test on log-expression and gets used like one in 90% of papers. The remaining 10% — small samples, heavy-tailed counts, batch confounding — is where the careful statistics matters and where most reproducibility crises originate.

## The negative-binomial model

RNA-seq counts are not Gaussian and not Poisson. They are **overdispersed** — for a gene with mean expression $\mu$, the variance is closer to $\mu + \alpha \mu^2$ than to $\mu$ itself. That extra $\alpha \mu^2$ is biological variation between replicates (Poisson noise alone is what you'd get from re-sequencing the same library).

The model that captures this is the **negative binomial**:

$$K_{ij} \sim \text{NB}(\mu_{ij}, \alpha_i)$$

where $K_{ij}$ is the count of gene $i$ in sample $j$, $\mu_{ij} = s_j q_{ij}$ with $s_j$ a sample-specific size factor (sequencing depth) and $q_{ij}$ modelled through a generalised linear model

$$\log_2(q_{ij}) = x_j^\top \beta_i$$

with $x_j$ the design (condition, batch, covariates) and $\beta_i$ the gene-specific coefficients. Differential expression is then a hypothesis test on one component of $\beta_i$.

The hard part is estimating $\alpha_i$ — the per-gene dispersion — when you only have 3–6 replicates. Modern tools all share the same trick: **borrow strength across genes** by shrinking each gene's dispersion estimate toward a mean-dispersion trend fit across the whole transcriptome.

```mermaid
flowchart LR
    A[Raw counts<br/>tximport / featureCounts] --> B[Size-factor<br/>normalisation]
    B --> C[Per-gene dispersion<br/>+ shrinkage]
    C --> D[NB GLM fit<br/>per gene]
    D --> E[Wald / LRT test]
    E --> F[lfcShrink<br/>posterior log-fold-change]
    F --> G[BH-adjusted p-values]
    G --> H[Volcano / MA / heatmap]
    style A fill:#fff,stroke:#888
    style H fill:#e0e0ff,stroke:#444
```

## The three tools you actually use

| Tool | Model | Test | Strength |
|---|---|---|---|
| **DESeq2**[^deseq2] | NB GLM with empirical-Bayes dispersion shrinkage | Wald (default) or LRT | Single-call API, best-documented; default for n = 3–10/group |
| **edgeR**[^edger] | NB GLM with quasi-likelihood F-test | QLF / LRT | More conservative; explicit dispersion control; good for n > 10 |
| **limma-voom**[^voom] | Linear model on log-CPM with precision weights | Moderated t-test (eBayes) | Fastest at scale; complex designs; preferred for n > 20/group |

The DESeq2 / edgeR distinction is mostly cultural — they agree on > 90% of called genes when run carefully. **limma-voom** wins when you have many samples or complex random-effects designs, because once you've estimated voom weights the rest is a standard linear model with the full power of `limma`'s contrasts and `duplicateCorrelation` machinery.

Rough rule of thumb: **DESeq2 for the standard small-cohort case-control comparison, limma-voom for cohorts > 30 samples or designs with repeated measures.**

## A complete DESeq2 recipe from tximport

```r
library(DESeq2)
library(tximport)
library(apeglm)

# (txi from previous chapter — Salmon → tximport)
coldata <- read.csv("metadata.csv", row.names = 1)
coldata$batch     <- factor(coldata$batch)
coldata$condition <- factor(coldata$condition, levels = c("control", "treated"))

dds <- DESeqDataSetFromTximport(txi, colData = coldata,
                                design = ~ batch + condition)

# Pre-filter low-count genes (helps multiple-testing power, not correctness)
keep <- rowSums(counts(dds) >= 10) >= 3
dds  <- dds[keep, ]

# Fit
dds <- DESeq(dds)

# Wald test on the contrast of interest
res <- results(dds, name = "condition_treated_vs_control", alpha = 0.05)

# Shrink the log2FC posterior for ranking/plotting
res_lfc <- lfcShrink(dds, coef = "condition_treated_vs_control",
                     type = "apeglm")

summary(res_lfc)
write.csv(as.data.frame(res_lfc), "DE_treated_vs_control.csv")
```

### Why each line matters

- **`design = ~ batch + condition`** — `condition` is last by convention; the coefficient of interest is whichever you query in `results()`. Always include known technical covariates (batch, RIN, sex, age) as additive terms.
- **`rowSums(counts(dds) >= 10) >= 3`** — filter genes detected in fewer samples than your smallest group. Lowly expressed genes inflate the multiple-testing burden without contributing power.
- **`DESeq()`** — wraps three steps: `estimateSizeFactors()`, `estimateDispersions()`, `nbinomWaldTest()`. The internals are diagnosable individually if something goes wrong.
- **`alpha = 0.05`** — the threshold for the independent-filtering step *inside* `results()`. Setting it correctly tightens the BH adjustment and gives you the most calls at your reporting threshold.
- **`lfcShrink(..., type = "apeglm")`**[^apeglm] — without shrinkage, low-count genes have absurdly wide log-fold-change estimates that dominate volcano plots. apeglm gives you a posterior-mean log2FC that is comparable across the dynamic range.

## Wald vs LRT — which to use

- **Wald test** (default) — single coefficient, "is condition_treated_vs_control different from zero?". Use for pairwise contrasts.
- **Likelihood-ratio test (LRT)** — "does this *set* of coefficients improve the fit?". Use for:
  - Categorical variables with more than two levels (one LRT per gene instead of multiple Wald tests).
  - Time-course designs (`~ batch + time` vs `~ batch`).
  - Interaction terms.

```r
dds_lrt <- DESeq(dds, test = "LRT", reduced = ~ batch)
res_lrt <- results(dds_lrt)
```

## Multiple-testing — Benjamini-Hochberg, not Bonferroni

For 20,000 genes, Bonferroni ($p < 2.5 \times 10^{-6}$) is brutally conservative. The community standard is **Benjamini-Hochberg FDR**, controlling the proportion of false positives among called genes at e.g. 5%. DESeq2's `padj` column is BH-adjusted on the genes that passed independent filtering.

For comparing many contrasts simultaneously (e.g. each of 8 cell types in a tissue), use **IHW**[^ihw] to incorporate a covariate (mean expression) into the BH procedure.

## Volcano and MA plots

```r
library(ggplot2)
library(EnhancedVolcano)

EnhancedVolcano(res_lfc,
                lab = rownames(res_lfc),
                x = "log2FoldChange",
                y = "padj",
                pCutoff = 0.05,
                FCcutoff = 1.0,
                title = "Treated vs control")

plotMA(res_lfc, ylim = c(-4, 4))
```

The MA plot (log-ratio vs mean expression) is the diagnostic plot for DESeq2 — a healthy run is symmetric around zero with no systematic bias at low expression. Asymmetry means a normalisation issue.

## Gene-set enrichment

A gene list is hard to interpret biologically. Project it onto known pathways.

| Method | What it does | When to use it |
|---|---|---|
| **Over-representation (Fisher's exact)** | "Are pathway X genes over-represented in my DE list?" | Quick, threshold-based; clusterProfiler, EnrichR[^enrichr], GOATools[^goatools] |
| **GSEA**[^gsea] | Rank all genes by signed statistic; enrichment-score across the ranked list | When the signal is broad-but-modest |
| **fgsea**[^fgsea] | Same idea, fast multilevel permutation | Modern default for ranked-list enrichment |
| **CAMERA / ROAST** | Account for inter-gene correlation in the set | Available in limma; conservative |

```r
library(fgsea)
library(msigdbr)

# Pull MSigDB Hallmark sets
hallmark <- msigdbr(species = "Homo sapiens", category = "H") |>
    split(x = _$gene_symbol, f = _$gs_name)

# Rank genes by signed -log10(p) * sign(log2FC)
stat <- res_lfc$log2FoldChange * -log10(res_lfc$pvalue)
names(stat) <- rownames(res_lfc)
stat <- stat[!is.na(stat)]

fgseaRes <- fgsea(pathways = hallmark, stats = stat,
                  minSize = 15, maxSize = 500)
```

### Pathway databases

| Database | Coverage | Best for |
|---|---|---|
| **GO (Gene Ontology)** | Biological process, molecular function, cellular component | Broad annotation; use the BP slim for figures |
| **KEGG** | Curated signalling and metabolic pathways | Clinical / disease pathways; licensing has gotten awkward |
| **Reactome** | Curated, hierarchical, well-maintained | Modern KEGG replacement, free |
| **MSigDB**[^msigdb] | Aggregates the lot (Hallmark, C2 curated, C5 GO, C7 immune, C8 cell-type) | The default for GSEA |
| **WikiPathways** | Community-curated | Niche pathways missing from KEGG/Reactome |

For a first pass, run fgsea on MSigDB Hallmark (50 well-curated sets). Hallmark hits are interpretable; GO BP hits are too broad to be actionable on their own.

## Pitfalls

- **Batch confounding.** If every "treated" sample was processed on Monday and every "control" on Tuesday, your DE list is technical. Diagnose with PCA *before* DE; if batch and condition are fully confounded, no statistical method can save you. Block on batch when possible.
- **Low-count filtering done wrong.** Filtering after DE (e.g. dropping non-significant low-count genes) inflates the apparent significance of survivors. Filter *before* `DESeq()` using count thresholds that don't reference the condition variable.
- **"Fold-change inflation" on lowly expressed genes.** A gene with counts (0, 0, 1) vs (0, 1, 0) is not biologically interesting but can show |log2FC| > 5 if you skip shrinkage. Always use `lfcShrink()` for ranking, volcano plots, and downstream GSEA inputs.
- **Reporting raw p-values.** `padj` is what you cite. Sort by `padj` *and* by `|log2FoldChange|` for a sensible top-N.
- **Sample swaps.** Run `salmon` or a simple `vcftools --gtcheck` against the matched DNA to catch label swaps. Two swapped samples in n = 6 can entirely flip the direction of the contrast.
- **Treating one comparison as the answer.** If your design is `disease × treatment × time`, the genes of interest live in interaction terms, not the main effects. Frame the biology first.
- **Comparing across studies without re-normalising.** TPM is not log-additive across batches. Joint analysis needs ComBat-seq or RUVseq plus re-fitting, not table-stitching.
- **Mistaking GSEA hits for causation.** A pathway is enriched because the genes it contains move together — that's correlation, not mechanism.

## Reporting checklist

For a manuscript:

- [ ] Reference release (GENCODE v45) and quantification tool (Salmon 1.10).
- [ ] DESeq2 / edgeR / limma-voom version (`sessionInfo()`).
- [ ] Pre-filter rule, exact design formula, contrast queried.
- [ ] Number of genes tested after filtering.
- [ ] FDR threshold used.
- [ ] How log-fold-change was shrunk (apeglm, normal, ashr).
- [ ] Pathway database release date.
- [ ] Code deposited (Zenodo / GitHub) with a `renv.lock` or `sessionInfo()`.

## References

1. **Love MI, Huber W, Anders S.** Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2. *Genome Biol.* 2014;15:550. [doi:10.1186/s13059-014-0550-8](https://doi.org/10.1186/s13059-014-0550-8) [^deseq2]
2. **Robinson MD, McCarthy DJ, Smyth GK.** edgeR: a Bioconductor package for differential expression analysis of digital gene expression data. *Bioinformatics.* 2010;26(1):139-140. [doi:10.1093/bioinformatics/btp616](https://doi.org/10.1093/bioinformatics/btp616) [^edger]
3. **Law CW, Chen Y, Shi W, Smyth GK.** voom: precision weights unlock linear model analysis tools for RNA-seq read counts. *Genome Biol.* 2014;15:R29. [doi:10.1186/gb-2014-15-2-r29](https://doi.org/10.1186/gb-2014-15-2-r29) [^voom]
4. **Zhu A, Ibrahim JG, Love MI.** Heavy-tailed prior distributions for sequence count data: removing the noise and preserving large differences. *Bioinformatics.* 2019;35(12):2084-2092. [doi:10.1093/bioinformatics/bty895](https://doi.org/10.1093/bioinformatics/bty895) [^apeglm]
5. **Subramanian A, Tamayo P, Mootha VK, et al.** Gene set enrichment analysis: A knowledge-based approach for interpreting genome-wide expression profiles. *PNAS.* 2005;102(43):15545-15550. [doi:10.1073/pnas.0506580102](https://doi.org/10.1073/pnas.0506580102) [^gsea]
6. **Korotkevich G, Sukhov V, Budin N, et al.** Fast gene set enrichment analysis. *bioRxiv.* 2021;060012. [doi:10.1101/060012](https://doi.org/10.1101/060012) [^fgsea]
7. **Liberzon A, Birger C, Thorvaldsdóttir H, et al.** The Molecular Signatures Database (MSigDB) hallmark gene set collection. *Cell Syst.* 2015;1(6):417-425. [doi:10.1016/j.cels.2015.12.004](https://doi.org/10.1016/j.cels.2015.12.004) [^msigdb]
8. **Klopfenstein DV, Zhang L, Pedersen BS, et al.** GOATOOLS: A Python library for Gene Ontology analyses. *Sci Rep.* 2018;8:10872. [doi:10.1038/s41598-018-28948-z](https://doi.org/10.1038/s41598-018-28948-z) [^goatools]
9. **Chen EY, Tan CM, Kou Y, et al.** Enrichr: interactive and collaborative HTML5 gene list enrichment analysis tool. *BMC Bioinformatics.* 2013;14:128. [doi:10.1186/1471-2105-14-128](https://doi.org/10.1186/1471-2105-14-128) [^enrichr]
10. **Ignatiadis N, Klaus B, Zaugg JB, Huber W.** Data-driven hypothesis weighting increases detection power in genome-scale multiple testing. *Nat Methods.* 2016;13:577-580. [doi:10.1038/nmeth.3885](https://doi.org/10.1038/nmeth.3885) [^ihw]
11. **Soneson C, Robinson MD.** Bias, robustness and scalability in single-cell differential expression analysis. *Nat Methods.* 2018;15:255-261. [doi:10.1038/nmeth.4612](https://doi.org/10.1038/nmeth.4612)

## Where to next

[Isoforms & alternative splicing](isoforms.md) — when "the gene is differential" hides that only one isoform changes.
