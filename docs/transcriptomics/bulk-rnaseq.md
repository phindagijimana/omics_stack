# Bulk RNA-seq

> Sequencing the pooled mRNA of a sample. The workhorse of functional genomics — cheap, mature, and the default for "what genes change between these two conditions?"

A bulk RNA-seq experiment turns ~100 ng of tissue RNA into 20–40 million short reads, which become a `gene × sample` count matrix, which becomes a list of differentially expressed genes. Each step has decisions that change the answer.

```mermaid
flowchart LR
    A[Tissue / cells] -->|RNA extraction| B[Total RNA]
    B -->|polyA selection<br/>or rRNA depletion| C[mRNA-enriched RNA]
    C -->|fragmentation + RT + adapters| D[cDNA library]
    D -->|Illumina<br/>NovaSeq / NextSeq| E[Paired-end FASTQ]
    E -->|Salmon / kallisto<br/>or STAR / HISAT2| F[Transcript or gene counts]
    F -->|tximport + DESeq2| G[Differential expression]
    style A fill:#fff,stroke:#888
    style G fill:#e0e0ff,stroke:#444
```

## Library types — what part of the transcriptome you actually capture

The wet-lab choice upstream of any bioinformatics dictates what you can detect.

| Library | What it captures | When to use it | Caveats |
|---|---|---|---|
| **polyA selection** (oligo-dT) | Mature mRNA with poly(A) tails | Healthy, high-RIN samples; the default for differential expression | Misses lncRNAs without poly(A), histone mRNAs, degraded RNA |
| **rRNA depletion** (RiboZero, RiboCop) | All RNA species except rRNA | FFPE, degraded RNA (RIN < 7), bacterial samples, lncRNA studies | More reads needed; intronic contamination higher |
| **Total RNA** (no depletion) | Everything | Almost never — rRNA dominates 80–90% of reads | Wastes sequencing budget |
| **3′-end (Lexogen QuantSeq, BRB-seq)** | Only the 3′ UTR of each transcript | High-throughput screens, hundreds of samples | No isoform info, no splicing |
| **Stranded** (dUTP, Illumina TruSeq Stranded) | Same as above, with strand of origin preserved | Always prefer stranded — disambiguates overlapping genes | Slightly more involved prep |

The single biggest factor in interpretability is **strandedness**. An unstranded library cannot tell which of two overlapping genes contributed a read. In 2026, "stranded polyA for fresh tissue, stranded ribo-depletion for FFPE" is the default and you should fight to get it.

## Sequencer choices and read depth

| Platform | Output per run | Typical use | Cost-per-Gb (2025 ballpark) |
|---|---|---|---|
| **Illumina NovaSeq X** | Up to 16 Tb | Large cohorts, bulk + scRNA + WGS | Lowest |
| **Illumina NextSeq 2000** | 360 Gb | Medium projects, the core-facility workhorse | Mid |
| **Illumina NextSeq 550** | 120 Gb | Smaller labs, legacy | Higher |
| **AVITI (Element Biosciences)** | 1 Tb | Illumina alternative, sometimes cheaper | Competitive |
| **MGI / DNBSEQ** | Up to 7 Tb | Common outside North America | Lowest in some markets |

For bulk RNA-seq, the empirical rule is **20–30 million paired-end reads per sample** for differential expression at the gene level, **50–80 million** if you want isoform-level inference (see [Isoforms](isoforms.md)). Read length 75–150 bp paired-end is standard; longer helps splice-aware alignment but matters less for pseudoalignment.

## The two quantification paradigms

### Spliced alignment — STAR, HISAT2

Map each read to a position on the genome, allowing it to cross splice junctions.

- **STAR**[^star] — the de facto standard; very fast, memory-hungry (~30 GB RAM for human).
- **HISAT2**[^hisat2] — graph-aware (incorporates known SNPs), lower memory.

You get a BAM file with per-read genomic coordinates, which you then count into genes using `featureCounts` or `HTSeq-count`. The BAM is also what you need for splicing analysis, variant calling from RNA, or visualisation in IGV.

### Pseudoalignment — Salmon, kallisto

Don't assign reads to positions. Instead, infer which *transcripts* are compatible with each read using a hashed transcriptome index, and use an EM algorithm to allocate ambiguous reads across isoforms.

- **Salmon**[^salmon] — selective alignment + EM; the most accurate option in head-to-head benchmarks.
- **kallisto**[^kallisto] — pure pseudoalignment; the original, still very fast.

You get a per-transcript estimated count and TPM — no BAM, no genomic coordinates.

### Which to use

For the question *"which genes are differentially expressed?"*, **pseudoalignment is the modern default**. It is:

- ~10× faster than STAR.
- Comparably or more accurate at the gene level after `tximport` aggregation (see [Soneson 2015](https://doi.org/10.12688/f1000research.7563.2)).
- Honest about isoform ambiguity by giving you posterior bootstraps you can feed to `swish` or `fishpond`.

You still want spliced alignment for:

- Detecting novel splicing events ([Isoforms](isoforms.md)).
- Variant calling from RNA-seq (e.g. allele-specific expression).
- IGV-style visualisation of coverage.
- ChIP-seq-style peak counting on intronic / intergenic windows.

In practice many cohorts run *both* — Salmon for DE, STAR for everything else.

## A minimal Salmon recipe

```bash
# 1. Build the transcript index (once per reference release)
salmon index \
    -t gencode.v45.transcripts.fa.gz \
    -d decoys.txt \
    -i salmon_index_gencode_v45 \
    -k 31 \
    --gencode

# 2. Quantify each sample
for fq1 in fastq/*_R1.fastq.gz; do
    sample=$(basename "$fq1" _R1.fastq.gz)
    fq2=${fq1/_R1/_R2}
    salmon quant \
        -i salmon_index_gencode_v45 \
        -l A \
        -1 "$fq1" \
        -2 "$fq2" \
        -p 16 \
        --validateMappings \
        --gcBias --seqBias \
        --numBootstraps 30 \
        -o quants/"$sample"
done
```

Two flags you should always set:

- **`--gcBias`** — corrects fragment GC composition bias; cheap, dramatically reduces false positives in DE.
- **`--seqBias`** — corrects random-hexamer priming bias at read starts.

`--numBootstraps 30` gives you per-transcript uncertainty estimates that `fishpond / swish` can exploit downstream.

## Aggregating to gene-level with tximport

`tximport` is the gluing-layer that turns Salmon's transcript-level quants into a count matrix suitable for DESeq2 or edgeR.

```r
library(tximport)
library(GenomicFeatures)

# Map transcripts to genes from the GTF
txdb  <- makeTxDbFromGFF("gencode.v45.annotation.gtf.gz", format = "gtf")
k     <- keys(txdb, keytype = "TXNAME")
tx2gene <- select(txdb, k, "GENEID", "TXNAME")

files <- list.files("quants", "quant.sf", recursive = TRUE, full.names = TRUE)
names(files) <- basename(dirname(files))

txi <- tximport(files, type = "salmon", tx2gene = tx2gene,
                countsFromAbundance = "lengthScaledTPM")

# Hand off to DESeq2 directly
library(DESeq2)
coldata <- read.csv("metadata.csv", row.names = 1)
dds <- DESeqDataSetFromTximport(txi, colData = coldata, design = ~ batch + condition)
```

The argument **`countsFromAbundance = "lengthScaledTPM"`** is the option you want for DE — it preserves the count-like distribution DESeq2 expects while correcting for transcript-length differences across samples that arise when isoform usage shifts. See [Love 2018](https://doi.org/10.12688/f1000research.15398.3) for the rationale.

## Quality control — what to actually look at

QC at the read, alignment, and library level. Run **MultiQC**[^multiqc] over the lot to get one HTML report.

| Metric | Where to find it | Healthy range | What it means if bad |
|---|---|---|---|
| **% rRNA reads** | Salmon `lib_format_counts.json` / SortMeRNA / RSeQC | < 10% (polyA) ; < 30% (ribo-depletion) | Failed depletion; library swap |
| **% intronic reads** | RSeQC `read_distribution.py` | < 25% (polyA fresh) ; up to 60% (FFPE) | Pre-mRNA contamination, degradation |
| **5′-3′ coverage bias** | Picard `CollectRnaSeqMetrics` (`MEDIAN_5PRIME_TO_3PRIME_BIAS`) | 0.7–1.3 | 3′ bias = degraded RNA; 5′ bias = priming artefact |
| **Library complexity / duplication** | Picard `MarkDuplicates`, Preseq | < 30% duplicates at 30M reads | Low complexity = over-amplified / low input |
| **Read mapping rate** | STAR `Log.final.out` / Salmon `meta_info.json` | > 85% | Contamination, wrong reference, adapter not trimmed |
| **Per-sample gene-detection saturation** | RSeQC `RPKM_saturation.py` | Plateaus by 20M reads | Under-sequenced |
| **rin / DV200** | Bioanalyzer (wet-lab) | RIN > 7 (fresh) ; DV200 > 30% (FFPE) | Choose ribo-depletion |

A single bad sample is usually fine to drop. A pattern across a batch — all samples from one prep day showing 60% intronic — is a confound that *will* bite differential expression.

## What can go wrong

- **Mixing polyA and ribo-depletion libraries in one analysis.** The intronic/intergenic fraction differs systematically; you'll see thousands of "DE" lncRNAs that are just library-type artefacts.
- **Forgetting strandedness.** Misspecifying `-l A` (autodetect) is usually safe; hard-coding the wrong strand can drop half your reads.
- **Aligning to the wrong reference release.** GENCODE v40 vs v45 differs in ~5000 genes. Document the release in the manuscript.
- **Counting reads with `featureCounts` after pseudoalignment.** Pseudoalignment doesn't emit a BAM with genomic coordinates; `tximport` is the right glue.
- **Per-lane processing without combining.** A sample sequenced across four lanes is *one* biological replicate. Merge the FASTQs (or `salmon quant` with multiple `-1` / `-2`).
- **Ignoring rRNA bleed-through in supposedly polyA-selected libraries.** Old polyA beads lose efficiency; check the rRNA fraction every batch.

## References

1. **Dobin A, Davis CA, Schlesinger F, et al.** STAR: ultrafast universal RNA-seq aligner. *Bioinformatics.* 2013;29(1):15-21. [doi:10.1093/bioinformatics/bts635](https://doi.org/10.1093/bioinformatics/bts635) [^star]
2. **Kim D, Paggi JM, Park C, Bennett C, Salzberg SL.** Graph-based genome alignment and genotyping with HISAT2 and HISAT-genotype. *Nat Biotechnol.* 2019;37:907-915. [doi:10.1038/s41587-019-0201-4](https://doi.org/10.1038/s41587-019-0201-4) [^hisat2]
3. **Patro R, Duggal G, Love MI, Irizarry RA, Kingsford C.** Salmon provides fast and bias-aware quantification of transcript expression. *Nat Methods.* 2017;14:417-419. [doi:10.1038/nmeth.4197](https://doi.org/10.1038/nmeth.4197) [^salmon]
4. **Bray NL, Pimentel H, Melsted P, Pachter L.** Near-optimal probabilistic RNA-seq quantification. *Nat Biotechnol.* 2016;34:525-527. [doi:10.1038/nbt.3519](https://doi.org/10.1038/nbt.3519) [^kallisto]
5. **Soneson C, Love MI, Robinson MD.** Differential analyses for RNA-seq: transcript-level estimates improve gene-level inferences. *F1000Res.* 2015;4:1521. [doi:10.12688/f1000research.7563.2](https://doi.org/10.12688/f1000research.7563.2)
6. **Love MI, Soneson C, Hickey PF, et al.** Tximeta: Reference sequence checksums for provenance identification in RNA-seq. *PLoS Comput Biol.* 2020;16(2):e1007664. [doi:10.1371/journal.pcbi.1007664](https://doi.org/10.1371/journal.pcbi.1007664)
7. **Ewels P, Magnusson M, Lundin S, Käller M.** MultiQC: summarize analysis results for multiple tools and samples in a single report. *Bioinformatics.* 2016;32(19):3047-3048. [doi:10.1093/bioinformatics/btw354](https://doi.org/10.1093/bioinformatics/btw354) [^multiqc]
8. **Conesa A, Madrigal P, Tarazona S, et al.** A survey of best practices for RNA-seq data analysis. *Genome Biol.* 2016;17:13. [doi:10.1186/s13059-016-0881-8](https://doi.org/10.1186/s13059-016-0881-8)
9. **Wang L, Wang S, Li W.** RSeQC: quality control of RNA-seq experiments. *Bioinformatics.* 2012;28(16):2184-2185. [doi:10.1093/bioinformatics/bts356](https://doi.org/10.1093/bioinformatics/bts356)

## Where to next

[Differential expression](diff-expression.md) — once you have a count matrix, fit a negative-binomial GLM and pull out the gene list.
