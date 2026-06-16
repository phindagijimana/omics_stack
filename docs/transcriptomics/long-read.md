# Long-read transcriptomics

> When the read is as long as the transcript, isoform ambiguity disappears. PacBio Iso-Seq and Oxford Nanopore direct-RNA turn isoform discovery from an inference problem into a sequencing problem.

Short reads quantify *known* isoforms reasonably well and discover *novel* ones poorly. Long reads do both — every read covers most or all of a transcript, so the assembly step that short-read pipelines rely on disappears. The price is throughput, error rate (historically), and a more elaborate processing pipeline.

```mermaid
flowchart LR
    A[Total RNA] -->|polyA select<br/>or cap-trap| B[Full-length cDNA<br/>or native RNA]
    B -->|PacBio Iso-Seq<br/>or ONT direct-RNA| C[Long reads<br/>500 bp – 10 kb]
    C -->|alignment<br/>minimap2| D[Spliced BAM]
    D -->|IsoQuant / FLAIR / FLAMES| E[Transcript models<br/>and counts]
    E -->|SQANTI3| F[FSM / ISM / NIC / NNC<br/>quality categories]
    F --> G[Novel-isoform discovery<br/>poly-A length<br/>m6A modification]
    style A fill:#fff,stroke:#888
    style G fill:#e0e0ff,stroke:#444
```

## The two platforms

| Platform | Read length | Accuracy | Throughput | Direct-RNA? |
|---|---|---|---|---|
| **PacBio Iso-Seq (Revio)** | 1–15 kb HiFi CCS | Q30+ (consensus) | ~25 M reads / SMRT cell | No (cDNA only) |
| **ONT cDNA (PromethION)** | 500 bp – 50 kb | Q20–25 (R10.4.1 + dorado sup) | 30–80 M reads / flow cell | No (PCR cDNA) |
| **ONT direct-RNA (PromethION)** | Native RNA, full transcript | Q15–20 | 1–5 M reads / flow cell | Yes |

**PacBio Iso-Seq** is the high-accuracy isoform-discovery workhorse. Each read is a circular-consensus (CCS) read of an entire cDNA, so a single read says "this exact isoform exists in this sample". You build transcript models with very high confidence.

**ONT cDNA** trades accuracy for throughput and read length. Modern basecallers (dorado sup) bring per-read accuracy to ~Q25, which is enough for isoform-level work after polishing.

**ONT direct-RNA** sequences the native RNA molecule, no reverse transcription. This is the only way to:

- Measure poly(A) tail length per molecule.
- Detect RNA base modifications (m6A, m5C, pseudoU) without orthogonal chemistry.
- Avoid RT-induced template switching and PCR bias.

The tradeoff: lower accuracy, lower throughput, and 3′-end-biased coverage because translocation starts at the poly(A) tail and motors sometimes fall off before reaching the 5′ end.

## The Iso-Seq pipeline (PacBio)

PacBio ships an opinionated stack:

```bash
# 1. CCS / HiFi reads
ccs movie.subreads.bam movie.ccs.bam --min-rq 0.9

# 2. Primer removal and orientation
lima movie.ccs.bam barcoded_primers.fasta movie.fl.bam --isoseq --peek-guess

# 3. Refine (polyA trim, concatemer removal)
isoseq3 refine movie.fl.primer_5p--primer_3p.bam primers.fasta movie.flnc.bam --require-polya

# 4. Cluster into transcript-isoform calls
isoseq3 cluster movie.flnc.bam clustered.bam --use-qvs

# 5. Align to genome
pbmm2 align hg38.mmi clustered.hq.bam clustered.aligned.bam --preset ISOSEQ --sort

# 6. Collapse redundant isoforms with reference annotation
isoseq3 collapse clustered.aligned.bam collapsed.gff
```

The output `collapsed.gff` is a sample-specific transcript catalogue. Run it through SQANTI3 for quality classification.

## The ONT pipeline

Basecalling with **dorado** (or guppy on older infrastructure), alignment with **minimap2 -ax splice**, then a long-read isoform tool. Three contenders dominate:

| Tool | Strength | Best for |
|---|---|---|
| **IsoQuant**[^isoquant] | Robust transcript discovery + quantification; both PacBio and ONT | The 2025 default for either platform |
| **FLAIR**[^flair] | Splice-correction with short reads; mature ONT pipeline | Cohorts with matched ONT + Illumina |
| **FLAMES**[^flames] | Single-cell ONT (10x long-read); also bulk | scONT and 10x Visium HD long-read |
| **StringTie2**[^stringtie2] | Long-read transcript assembly; integrates with short reads | Hybrid short+long assemblies |
| **TALON / LAPA** | Polya-aware quantification | TSS / TES studies |

A minimal ONT direct-RNA recipe:

```bash
# 1. Basecall (live during the run, or offline)
dorado basecaller rna004_130bps_sup@v5.0.0 pod5/ \
    --emit-fastq > basecalled.fastq

# 2. Spliced alignment to the genome
minimap2 -ax splice -uf -k14 -t 16 \
    --MD --secondary=no \
    hg38.fa basecalled.fastq | \
    samtools sort -@ 8 -o aligned.bam -

samtools index aligned.bam

# 3. Discover and quantify transcripts
isoquant.py \
    --reference hg38.fa \
    --genedb gencode.v45.annotation.gtf \
    --bam aligned.bam \
    --data_type nanopore \
    --output isoquant_out \
    --complete_genedb
```

`isoquant_out/transcript_grouped_counts.tsv` is a transcript × sample count table you can pass to DESeq2 / DRIMSeq for downstream DE / DTU exactly as in the short-read pipeline.

## SQANTI3 — quality classification of novel transcripts

A long-read pipeline produces a list of transcripts including many novel calls. **SQANTI3**[^sqanti3] classifies each into one of:

| Category | Meaning | When to trust it |
|---|---|---|
| **FSM** (Full Splice Match) | Matches a reference transcript at every junction | High — reference confirmed |
| **ISM** (Incomplete Splice Match) | Subset of reference junctions; possibly truncated | Check for 5′ degradation |
| **NIC** (Novel In Catalog) | Novel combination of *known* splice junctions | Real but combinatorial |
| **NNC** (Novel Not in Catalog) | Contains at least one *novel* splice junction | The most exciting and most error-prone |
| **Genic genomic / Intergenic / Fusion / Antisense** | Misalignment, fusion, or non-coding regions | Inspect carefully |

SQANTI3 also runs filtering — `sqanti3_RulesFilter.py` (machine-learning–assisted) keeps high-confidence calls and removes likely RT artefacts (intra-priming on internal poly-A stretches, switching).

A rough rule from cancer transcriptome work: of the NNC calls in a sample, expect ~30–60% to be real novel isoforms after SQANTI3 filtering. The rest are RT artefacts or alignment errors.

## Poly(A) tail length — directly measured

ONT direct-RNA measures the time the poly(A) tail spends translocating through the pore, which is proportional to its length. Two tools:

- **Nanopolish polya**[^nanopolish] — the original implementation, validated against orthogonal assays.
- **dorado polya** — modern equivalent, faster, integrated into dorado.

```bash
dorado basecaller rna004_130bps_sup@v5.0.0 pod5/ \
    --emit-fastq --estimate-poly-a > basecalled.fastq
# poly-A lengths land in the @pt: tag of each read
```

Poly(A) length matters for translation efficiency, RNA stability, and is dynamically regulated during the cell cycle, in oocytes, and in stress responses ([Subtelny 2014](https://doi.org/10.1038/nature13007)).

## RNA modifications via direct-RNA

m6A, m5C, pseudouridine, and others alter the raw ionic current as the RNA translocates the pore. With careful basecalling models you can call modifications at per-molecule, single-base resolution.

| Tool | Modification | Status (2026) |
|---|---|---|
| **m6Anet**[^m6anet] | m6A | Mature; site-level posteriors |
| **dorado modified bases (RNA004)** | m6A, m5C (via specific models) | Integrated into dorado basecalling |
| **xPore** | Comparative m6A between conditions | Stable |
| **EpiNano / Tombo / MINES** | Various; mostly superseded | Legacy |

This is the killer app for direct-RNA. Bisulfite for m5C and orthogonal MeRIP-seq for m6A are population-level and lossy; direct-RNA gives you single-molecule, per-site stoichiometry in one experiment.

## When long reads change the answer

Three regimes where the long-read result genuinely differs from short-read:

1. **Novel isoforms in cancer.** Tumour-specific exon-skipping events, novel splice sites, and chromatin-driven cryptic transcripts are routinely visible in Iso-Seq and missed by short-read pipelines. Aberrant splicing is a class of cancer neoantigen target ([Smart 2018](https://doi.org/10.1038/s41587-018-0007-9)).
2. **Fusion-gene transcripts.** Reading across a fusion junction in one molecule resolves the exact breakpoint at transcript level — useful for TCR / BCR rearrangements, oncogenic fusions (BCR-ABL, EML4-ALK), and immune-receptor diversity.
3. **Repetitive / segmentally duplicated genes.** Genes like SMN1/SMN2, HLA, and KIR are essentially un-quantifiable from short reads but cleanly resolved by long reads.

And one regime where long reads *don't* change the answer: routine differential expression of well-annotated genes in well-characterised tissue. Short-read Salmon is faster, cheaper, and equally accurate.

## A senior cost-benefit

Cost as of 2025: a PacBio Iso-Seq SMRT cell is ~$1,500 and yields one sample at ~30 M HiFi reads. ONT PromethION direct-RNA is ~$800 / flow cell at ~3 M reads. Illumina NovaSeq X amortises to ~$30/sample at 30 M reads.

When to spend the money on long reads:

- **You suspect novel isoforms** (cancer, developmental tissue, non-model organism).
- **You need allele-specific or haplotype-resolved transcript phasing.**
- **You care about poly(A) length or RNA modifications.**
- **You're building a reference annotation for a new organism or tissue.**

When not to:

- Standard case-control comparisons of well-annotated tissue — short-read Salmon will give you the answer faster.
- Anything where library cost dominates (large cohorts, screens).

A common modern compromise: short-read at scale for cohort-wide DE, long-read on a handful of representative samples to build a sample-specific reference annotation that the short-read quantification then uses.

## Pitfalls

- **Iso-Seq looks beautiful in IGV but FSM-bias your novel-isoform calls.** SQANTI3 filtering and an internal-priming check are mandatory.
- **ONT 3′-bias.** Direct-RNA reads start at the poly(A) tail; reads that fall off before the 5′ end create apparent 5′-truncated isoforms. Combine with cap-trap library prep for 5′-resolved studies.
- **Low throughput per sample.** A direct-RNA flow cell gives 1–5 M reads; this is enough for highly expressed isoforms but not for the long tail of low-expressed transcripts.
- **Sample multiplexing complicates the EM-style quantification.** Per-sample barcoding has a small per-read error cost that matters at deep multiplexing (> 24 samples / flow cell).
- **Reference annotation drift.** A 2026 long-read transcript catalogue will contain isoforms not in GENCODE v45. Decide whether you augment the reference or restrict analyses to annotated.

## References

1. **Cheng B, Furtado A, Henry RJ.** Long-read sequencing of the coffee bagasse inulin-like fructan-rich genome. *PLoS One.* 2017;12(11):e0186592. (general Iso-Seq applications)
2. **Prjibelski AD, Mikheenko A, Joglekar A, et al.** Accurate isoform discovery with IsoQuant using long reads. *Nat Biotechnol.* 2023;41:915-918. [doi:10.1038/s41587-022-01565-y](https://doi.org/10.1038/s41587-022-01565-y) [^isoquant]
3. **Tang AD, Soulette CM, van Baren MJ, et al.** Full-length transcript characterization of SF3B1 mutation in chronic lymphocytic leukemia reveals downregulation of retained introns. *Nat Commun.* 2020;11:1438. [doi:10.1038/s41467-020-15171-6](https://doi.org/10.1038/s41467-020-15171-6) [^flair]
4. **Tian L, Jabbari JS, Thijssen R, et al.** Comprehensive characterization of single-cell full-length isoforms in human and mouse with long-read sequencing. *Genome Biol.* 2021;22:310. [doi:10.1186/s13059-021-02525-6](https://doi.org/10.1186/s13059-021-02525-6) [^flames]
5. **Kovaka S, Zimin AV, Pertea GM, et al.** Transcriptome assembly from long-read RNA-seq alignments with StringTie2. *Genome Biol.* 2019;20:278. [doi:10.1186/s13059-019-1910-1](https://doi.org/10.1186/s13059-019-1910-1) [^stringtie2]
6. **Tardaguila M, de la Fuente L, Marti C, et al.** SQANTI: extensive characterization of long-read transcript sequences for quality control in full-length transcriptome identification and quantification. *Genome Res.* 2018;28:396-411. [doi:10.1101/gr.222976.117](https://doi.org/10.1101/gr.222976.117) [^sqanti3]
7. **Workman RE, Tang AD, Tang PS, et al.** Nanopore native RNA sequencing of a human poly(A) transcriptome. *Nat Methods.* 2019;16:1297-1305. [doi:10.1038/s41592-019-0617-2](https://doi.org/10.1038/s41592-019-0617-2) [^nanopolish]
8. **Hendra C, Pratanwanich PN, Wan YK, et al.** Detection of m6A from direct RNA sequencing using a multiple instance learning framework. *Nat Methods.* 2022;19:1590-1598. [doi:10.1038/s41592-022-01666-1](https://doi.org/10.1038/s41592-022-01666-1) [^m6anet]
9. **Subtelny AO, Eichhorn SW, Chen GR, Sive H, Bartel DP.** Poly(A)-tail profiling reveals an embryonic switch in translational control. *Nature.* 2014;508:66-71. [doi:10.1038/nature13007](https://doi.org/10.1038/nature13007)
10. **Garalde DR, Snell EA, Jachimowicz D, et al.** Highly parallel direct RNA sequencing on an array of nanopores. *Nat Methods.* 2018;15:201-206. [doi:10.1038/nmeth.4577](https://doi.org/10.1038/nmeth.4577)
11. **Smart AC, Margolis CA, Pimentel H, et al.** Intron retention is a source of neoepitopes in cancer. *Nat Biotechnol.* 2018;36:1056-1058. [doi:10.1038/nbt.4239](https://doi.org/10.1038/nbt.4239)

## Where to next

[Single-cell RNA-seq](../single-cell/scrnaseq.md) — same biology, one cell at a time, where droplet-based barcoding turns each transcript into a per-cell measurement.
