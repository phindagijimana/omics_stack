# Bulk RNA-seq differential expression

> FASTQ → Salmon counts → DESeq2 differential expression → GSEA → volcano + heatmap. The reference workflow for a wet-lab follow-up paper.

This tutorial walks the airway dataset (Himes et al. 2014) from raw reads to a publishable analysis. The dataset is small enough to finish on a laptop in 20 minutes.

## What we'll do

```mermaid
flowchart LR
    F[Airway FASTQs<br/>4 control + 4 treated] -->|nf-core/rnaseq<br/>Salmon| Q[Quants per sample]
    Q -->|tximport| C[Gene-level counts]
    C -->|DESeq2| D[DE table + shrunk LFC]
    D -->|fgsea on MSigDB Hallmark| G[Enriched pathways]
    D --> V[Volcano + heatmap]
    style F fill:#fff,stroke:#888
    style G fill:#e0fff0,stroke:#444
    style V fill:#e0fff0,stroke:#444
```

## Dataset — `airway`

Himes et al. (2014)[^himes] treated airway smooth-muscle cells from 4 donors with dexamethasone vs vehicle. The processed data is shipped in the Bioconductor `airway` package; the raw FASTQs are in GEO/SRA (GSE52778) at sub-sampled size in our fixtures.

```bash
mkdir -p ~/airway_demo && cd ~/airway_demo

# Sub-sampled FASTQs (~600 MB total)
wget https://github.com/phindagijimana/omics_stack/raw/main/fixtures/airway/samples.tar.gz
tar xzvf samples.tar.gz
# This unpacks 8 paired-end FASTQs + a samplesheet.csv
```

## Quantify with Salmon via nf-core/rnaseq

`nf-core/rnaseq`[^nfcore_rnaseq] takes raw FASTQs to gene-level counts via Salmon pseudoalignment[^salmon]. It handles QC (FastQC), trimming (Trim Galore), strandedness inference (RSeQC), and a MultiQC report.

```bash
cat > samplesheet.csv <<'EOF'
sample,fastq_1,fastq_2,strandedness
SRR1039508,fastq/SRR1039508_R1.fastq.gz,fastq/SRR1039508_R2.fastq.gz,reverse
SRR1039509,fastq/SRR1039509_R1.fastq.gz,fastq/SRR1039509_R2.fastq.gz,reverse
SRR1039512,fastq/SRR1039512_R1.fastq.gz,fastq/SRR1039512_R2.fastq.gz,reverse
SRR1039513,fastq/SRR1039513_R1.fastq.gz,fastq/SRR1039513_R2.fastq.gz,reverse
SRR1039516,fastq/SRR1039516_R1.fastq.gz,fastq/SRR1039516_R2.fastq.gz,reverse
SRR1039517,fastq/SRR1039517_R1.fastq.gz,fastq/SRR1039517_R2.fastq.gz,reverse
SRR1039520,fastq/SRR1039520_R1.fastq.gz,fastq/SRR1039520_R2.fastq.gz,reverse
SRR1039521,fastq/SRR1039521_R1.fastq.gz,fastq/SRR1039521_R2.fastq.gz,reverse
EOF

nextflow run nf-core/rnaseq -r 3.14.0 \
    -profile test,singularity \
    --input samplesheet.csv \
    --outdir results \
    --genome GRCh38 \
    --pseudo_aligner salmon \
    --skip_alignment \
    -resume
```

This produces `results/salmon/SRR*/quant.sf` per sample plus a `results/multiqc/` report.

## DESeq2 in R

```r
suppressPackageStartupMessages({
    library(tximport)
    library(DESeq2)
    library(apeglm)
    library(fgsea)
    library(msigdbr)
    library(ggplot2)
    library(pheatmap)
})

# 1. Sample metadata
samples <- read.csv("samplesheet.csv")
samples$condition <- ifelse(samples$sample %in%
    c("SRR1039509", "SRR1039513", "SRR1039517", "SRR1039521"),
    "treated", "control")
samples$condition <- factor(samples$condition, levels = c("control", "treated"))
samples$donor    <- factor(rep(c("d1", "d2", "d3", "d4"), each = 2))

# 2. Aggregate transcript-level Salmon output to gene-level
files <- file.path("results/salmon", samples$sample, "quant.sf")
names(files) <- samples$sample

tx2gene <- read.table("results/salmon/tx2gene.tsv",
                      sep = "\t", header = FALSE,
                      col.names = c("TXNAME", "GENEID", "GENENAME"))

txi <- tximport(files, type = "salmon", tx2gene = tx2gene[, 1:2])

# 3. DESeqDataSet
dds <- DESeqDataSetFromTximport(txi,
                                 colData = samples,
                                 design  = ~ donor + condition)

# Filter very low-count genes
dds <- dds[rowSums(counts(dds) >= 10) >= 4, ]

# 4. Fit
dds <- DESeq(dds)

# 5. Shrunken LFC for ranking
res <- lfcShrink(dds, coef = "condition_treated_vs_control", type = "apeglm")
summary(res)

# 6. Volcano
res_df <- as.data.frame(res)
res_df$gene <- rownames(res_df)
res_df$sig  <- res_df$padj < 0.05 & abs(res_df$log2FoldChange) > 1

ggplot(res_df, aes(x = log2FoldChange, y = -log10(padj), colour = sig)) +
    geom_point(alpha = 0.6, size = 0.6) +
    scale_colour_manual(values = c("grey70", "firebrick")) +
    geom_hline(yintercept = -log10(0.05), linetype = "dashed") +
    geom_vline(xintercept = c(-1, 1), linetype = "dashed") +
    theme_classic() +
    labs(title = "Dexamethasone vs vehicle in airway smooth muscle")
ggsave("volcano.png", width = 6, height = 5, dpi = 200)

# 7. Heatmap of top genes
top <- head(order(res_df$padj), 30)
vsd <- vst(dds, blind = FALSE)
mat <- assay(vsd)[top, ]
mat <- mat - rowMeans(mat)
pheatmap(mat, annotation_col = samples[, c("condition", "donor"), drop = FALSE],
         filename = "heatmap.png", width = 6, height = 8)
```

Expected: ~3,800 DE genes at padj < 0.05; classic glucocorticoid-response signature (DUSP1, PER1, KLF15, FKBP5 strongly up; pro-inflammatory genes down).

## Gene-set enrichment with fgsea

```r
# 1. MSigDB Hallmark
h_sets <- msigdbr(species = "Homo sapiens", category = "H")
pathways <- split(h_sets$gene_symbol, h_sets$gs_name)

# 2. Ranked gene list (use shrunk LFC for stability)
res_df$gene_symbol <- tx2gene$GENENAME[match(res_df$gene, tx2gene$GENEID)]
ranks <- res_df$log2FoldChange
names(ranks) <- res_df$gene_symbol
ranks <- ranks[!is.na(names(ranks)) & !duplicated(names(ranks))]
ranks <- sort(ranks, decreasing = TRUE)

# 3. fgsea
fgsea_res <- fgsea(pathways = pathways, stats = ranks, minSize = 15, maxSize = 500)
fgsea_res[order(padj)][1:10, ]
```

Expected top: `HALLMARK_TNFA_SIGNALING_VIA_NFKB` (down), `HALLMARK_INFLAMMATORY_RESPONSE` (down), `HALLMARK_INTERFERON_GAMMA_RESPONSE` (down) — the canonical anti-inflammatory glucocorticoid signature.

## Pitfalls

- **No donor adjustment.** The airway design has 4 donors × 2 conditions paired. Forgetting `+ donor` in the design halves your power; donor variation dominates.
- **Wrong reference level.** `factor(condition, levels = c("control", "treated"))` ensures `treated_vs_control` LFC is positive when expression goes *up* with treatment. Always set explicitly.
- **Unshrunken LFC.** Raw LFC for lowly-expressed genes is enormous and meaningless. Always rank by `lfcShrink` output.
- **fgsea on padj-filtered genes.** GSEA wants the *full* ranking, not just the significant tail.
- **GSEA without setting a seed.** Permutation-based methods are stochastic; `set.seed()` before `fgsea`.

## Reproducibility

Pin: `nf-core/rnaseq` 3.14.0, `Bioconductor 3.18`, `DESeq2 1.42`, `fgsea 1.28`, `msigdbr 7.5.1`. Commit your `samplesheet.csv` and analysis script; capture the MultiQC HTML. See [Computing → Reproducibility](../computing/reproducibility.md).

## What you just did

- Ran a clinical-grade transcriptomics pipeline (FASTQ → Salmon quants).
- Aggregated transcript-level quants to gene level with `tximport`.
- Fitted a paired (donor-adjusted) DESeq2 model.
- Generated a volcano, a heatmap, and an MSigDB-Hallmark enrichment list.

You could swap the airway dataset for any case-control RNA-seq design with no pipeline changes; only the metadata table and the design formula change.

## References

[^himes]: Himes BE, Jiang X, Wagner P, et al. RNA-Seq transcriptome profiling identifies CRISPLD2 as a glucocorticoid responsive gene that modulates cytokine function in airway smooth muscle cells. *PLoS One*. 2014;9:e99625. [doi:10.1371/journal.pone.0099625](https://doi.org/10.1371/journal.pone.0099625)
[^nfcore_rnaseq]: Patel H, Espinosa-Carrasco J, Garcia MU, et al. nf-core/rnaseq: nf-core/rnaseq v3.14.0 — Hassium Honey Badger. *Zenodo*. 2024. [doi:10.5281/zenodo.1400710](https://doi.org/10.5281/zenodo.1400710)
[^salmon]: Patro R, Duggal G, Love MI, Irizarry RA, Kingsford C. Salmon provides fast and bias-aware quantification of transcript expression. *Nat Methods*. 2017;14:417-419. [doi:10.1038/nmeth.4197](https://doi.org/10.1038/nmeth.4197)

1. **Love MI, Huber W, Anders S.** Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2. *Genome Biol.* 2014;15:550. [doi:10.1186/s13059-014-0550-8](https://doi.org/10.1186/s13059-014-0550-8)
2. **Zhu A, Ibrahim JG, Love MI.** Heavy-tailed prior distributions for sequence count data: removing the noise and preserving large differences. *Bioinformatics*. 2019;35:2084-2092. [doi:10.1093/bioinformatics/bty895](https://doi.org/10.1093/bioinformatics/bty895)
3. **Korotkevich G, Sukhov V, Sergushichev A.** Fast gene set enrichment analysis. *bioRxiv*. 2021. [doi:10.1101/060012](https://doi.org/10.1101/060012)

## Where to next

[Single-cell clustering & annotation](scrnaseq.md) — the single-cell equivalent of this workflow.
