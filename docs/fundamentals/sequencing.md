# Sequencing technologies

> How DNA and RNA become FASTQs. Read length, error mode, throughput, and the design choices that propagate into every downstream call.

The sequencer is the upstream of every omics pipeline. Picking it wrong means short reads where you needed long ones, or paying for HiFi when stranded short-read was enough. This chapter is the cheat sheet.

```mermaid
flowchart LR
    SAMPLE["Sample<br/>(blood, tumour, swab, cells)"] --> EX["DNA / RNA extraction"]
    EX --> LIB["Library prep<br/>(fragment, adapt, barcode, amplify)"]
    LIB --> SEQ["Sequencer"]
    SEQ -->|short-read| ILL["Illumina / Element / Ultima<br/>~50–600 bp"]
    SEQ -->|long-read| LONG["PacBio HiFi / ONT<br/>1 kb – multi-Mb"]
    ILL --> FQ_SHORT["FASTQ"]
    LONG --> FQ_LONG["FASTQ + per-base mods<br/>(BAM with MM/ML tags)"]
    style SAMPLE fill:#fff,stroke:#888
    style FQ_SHORT fill:#e0fff0,stroke:#444
    style FQ_LONG fill:#e0fff0,stroke:#444
```

*<small>The path from sample to FASTQ is the same shape regardless of vendor; the sequencing step differs in chemistry, read length, and error mode. Original figure.</small>*

## The platforms

| Platform | Read length | Error mode | Throughput / run | Cost / Gb (2026) | Pick when |
| --- | --- | --- | --- | --- | --- |
| **Illumina NovaSeq X Plus**[^illumina] | 150 bp PE (up to 300) | Substitution-dominated, ~Q35 | 16 Tb / 48 h | ~$2 | WGS at scale, exome, panel, bulk + scRNA, ChIP, ATAC |
| **Illumina NextSeq / MiSeq** | 75–600 bp | Q30+ | 30–120 Gb | $20–$100 | Small projects, amplicon, validation |
| **Element AVITI** | 150 bp PE | Q40+ at peak, distinct error profile | 1 Tb / run | ~$5 | Cost-competitive Illumina alternative, higher accuracy |
| **Ultima UG100** | ~300 bp single-end, mostly-natural chemistry | Q30+ but indel-prone | 1 Tb / 20 h | ~$1 | Ultra-cheap WGS, high-volume screening |
| **PacBio Revio (HiFi)**[^hifi] | 15–25 kb consensus | Q30+ random | 360 Gb / 24 h (4 SMRT cells) | ~$15 | SVs, repeats, phasing, isoform discovery, methylation |
| **Oxford Nanopore PromethION**[^ont] | 1 kb – multi-Mb | Q20–Q30+ in 2026; mostly random + small biased indels in homopolymers | ~10 Tb / week (24 flow cells) | ~$10 | Ultra-long reads, real-time, low-resource settings, direct RNA, methylation |

The numbers move every six months. The *order* — Illumina cheapest per base for short reads, PacBio most accurate long reads, ONT longest reads with real-time output — has been stable for years.

## Illumina — the workhorse

Sequencing-by-synthesis with reversible terminator chemistry. Reads are typically 150 bp paired-end (R1 and R2 from opposite ends of a ~350 bp fragment). NovaSeq X Plus is the 2024+ flagship; older NovaSeq 6000 instruments are still everywhere.

What you actually get: high-quality, mostly-substitution errors, near-uniform coverage in most contexts, struggles on long homopolymers, GC-extremes, and repetitive regions. The de facto standard for WGS, exome, RNA-seq, ChIP-seq, ATAC-seq, scRNA-seq (the 10x-style 3'-tagged variants), and most amplicon work.

For variant calling, depth target is **~30× WGS, ~100× exome** for germline; **~80× tumour / 40× normal** for somatic; **~500–1000×** for ctDNA. RNA-seq targets are different: ~20–30 M reads for bulk DE, ~50 M+ for splicing, ~100 M+ for fusion discovery.

## Element AVITI and Ultima — the cost-competitive challengers

Element's avidity chemistry achieves Q40 accuracy at much lower reagent cost than Illumina. Read length and run mode are largely Illumina-compatible. Ultima's mostly-natural-chemistry approach gives unusually cheap WGS but with a higher indel rate that requires platform-aware callers. Both are eating into Illumina's market share for population-scale projects (UK Biobank, gnomAD v5).

Both share Illumina's substitution-dominated error mode at the high level. Your aligner and caller pipeline rarely needs changes; the QC thresholds do.

## PacBio HiFi — accurate long reads

PacBio's HiFi mode (circular consensus sequencing, CCS) reads a 15–25 kb DNA molecule many times around a circular template, then collapses the rounds into a Q30+ consensus. Errors are nearly random across the read, with no systematic bias.

What HiFi gives you that short reads cannot:

- **Structural variants** end-to-end, including inversions and tandem duplications.
- **Phasing** across megabases; whole haplotypes for CYP, HLA, KIR, MHC.
- **Repeat-expansion sizing** for *HTT*, *FMR1*, *C9orf72*.
- **Isoform-level transcriptomics** (Iso-Seq) — full-length cDNA reads.
- **Methylation** (5mC, 6mA) called directly from the polymerase kinetics, no bisulfite needed.

Cost per Gb is higher than Illumina but falling fast (Revio dropped it ~3×). The Q30+ accuracy makes HiFi increasingly competitive even for small-variant calling, especially in repeats short reads cannot tile.

## Oxford Nanopore — long reads, real-time, anywhere

A nanopore measures the change in ionic current as a single DNA / RNA strand passes through it. The basecaller (today, a CTC-loss transformer or RNN) maps the squiggle to nucleotides. Reads can be a few kilobases or — with optimised prep — multi-megabase ("ultra-long").

ONT's strengths:

- **Real-time output** — you can adaptively sample (Read Until) or call early.
- **Ultra-long reads** for full-chromosome assembly and complex SVs.
- **Direct RNA sequencing** — RNA goes through the pore as RNA, including m6A.
- **Direct modification calling** — 5mC, 5hmC, 6mA without bisulfite.
- **Portable** — MinION on a laptop, Flongle in the field.

Per-base accuracy in 2026 is platform-dependent: simplex Q20+ on R10.4.1, duplex Q30+ on dual-strand reads, R10.5 pushing further. Errors are still slightly enriched in homopolymers and certain k-mer contexts. Aligners (minimap2[^minimap]) and callers (Clair3, DeepVariant ONT mode) handle this well but you cannot drop in a short-read pipeline.

## Single-cell variants

The "library" in single-cell defines what you measure. Cells are partitioned (into droplets, wells, or nanowells), lysed, and each cell's transcripts are tagged with a **cell barcode** and a **UMI** before pooling and sequencing.

| Platform | Throughput | Read structure | Strength |
| --- | --- | --- | --- |
| **10x Chromium (3'/5')**[^10x] | ~10k cells/run, scalable to ~100k | R1: cell BC + UMI; R2: cDNA | Industry standard, broad reagent ecosystem |
| **Parse Evercode** | ~1M cells, no microfluidics (combinatorial barcoding) | Multi-round split-pool | Scales to atlases, plate-based |
| **BD Rhapsody** | ~10k cells, nanowell-based | Bead capture | Targeted panels, surface protein |
| **Smart-seq2 / Smart-seq3**[^smartseq] | 96–384 cells per plate | Full-length cDNA | Isoforms, low-input, deep per-cell |
| **Fluent BioSciences PIPseq** | ~100k cells | Vortex-based encapsulation | Lower per-cell cost |

3'-tagged libraries (most 10x) cannot resolve full-length isoforms. Smart-seq3 and PacBio MAS-Seq can. Pick by question: "what cells are there" → 10x; "which isoforms in those cells" → Smart-seq3 or long-read scRNA.

## Spatial transcriptomics

Spatial methods preserve tissue coordinates. Two families:

**Sequencing-based** (whole-transcriptome, lower resolution):

| Platform | Resolution | Throughput |
| --- | --- | --- |
| **10x Visium** | 55 µm spots, ~5k spots / capture area | Whole transcriptome on FF or FFPE |
| **10x Visium HD** | 2 µm bins | Near-single-cell whole transcriptome |
| **Stereo-seq**[^stereoseq] | 500 nm capture, cm-scale | Whole-mouse-embryo papers possible |
| **Slide-seq v2**[^slideseq] | 10 µm beads | Earlier academic platform |

**Imaging-based** (targeted, single-molecule, higher resolution):

| Platform | Probes | Resolution |
| --- | --- | --- |
| **10x Xenium**[^xenium] | 300–5000 genes | True single-cell, sub-cellular |
| **Vizgen MERSCOPE / MERFISH**[^merfish] | 500–1000 genes | Sub-cellular |
| **NanoString CosMx** | 1000–6000 genes, 100+ proteins | Sub-cellular |

Sequencing-based is unbiased but coarse; imaging-based is precise but limited to a panel. Pair them when budget allows. See [Spatial transcriptomics](../single-cell/spatial.md).

## Library prep — the unsexy step that decides everything

Five steps, every platform:

1. **Fragmentation** — sonication (Covaris), enzymatic (NEBNext), tagmentation (Nextera). Tagmentation is fast but introduces a small insertion bias.
2. **Size selection** — usually 200–600 bp for short-read, 8–25 kb for HiFi, 30 kb–Mb for ONT ultra-long.
3. **Adapter ligation** — Illumina P5/P7 adapters with indexes; PacBio SMRTbell; ONT motor + tether.
4. **(Optional) PCR enrichment** — amplifies the library. Introduces duplicates and GC bias; PCR-free preps avoid both at the cost of more input DNA.
5. **Indexing / barcoding** — sample-level (i5+i7 indexes) and, for single-cell, cell-level barcodes.

Choices propagate. PCR-amplified WGS gives spurious duplicates that *look* like real variants if you skip `MarkDuplicates`. RNA-seq without rRNA depletion (oligo-dT pulldown) gives you mostly rRNA reads from FFPE samples. Stranded vs unstranded RNA-seq changes how you interpret antisense transcription. See [Preprocessing overview](preprocessing.md).

## A decision aid

| Question | Platform |
| --- | --- |
| WGS at population scale | Illumina NovaSeq X, Element AVITI, or Ultima |
| Clinical exome / panel | Illumina (validated pipelines) |
| SV-rich disease, repeat expansions | PacBio HiFi or ONT |
| Pathogen surveillance, real-time | ONT (MinION / GridION) |
| Whole-bacterial-genome assembly | ONT + Illumina hybrid (or HiFi alone) |
| Bulk RNA-seq for DE | Illumina, 30 M PE reads/sample |
| Isoform discovery | PacBio Iso-Seq or ONT direct cDNA |
| scRNA, broad survey | 10x Chromium 3' v3 |
| scRNA, deep per-cell, isoforms | Smart-seq3 or 10x + MAS-Seq |
| Spatial, whole-tx, low resolution | Visium / Visium HD |
| Spatial, panel, single-cell | Xenium / MERSCOPE / CosMx |
| Methylation | EM-seq + Illumina, or direct HiFi / ONT |

## Pitfalls

- **Picking read length by habit.** A 150 bp PE library cannot phase a 5 kb haplotype no matter how deep you sequence it.
- **Skipping a no-template control.** Index hopping and contamination only become visible against a true blank.
- **Assuming Q40 is "perfect".** Q40 is 1 in 10,000; across a 30× human genome that is still ~9 M base-level errors. Filtering and downstream calibration still matter.
- **Mixing flowcells / chemistries within a cohort.** Treat as a batch effect; randomise samples across runs.
- **Forgetting the barcode read.** Single-cell pipelines that re-use the original FASTQs without preserving the barcode FASTQ silently lose all cell identity.
- **Long-read with too-short fragments.** Library shears during prep; the read N50 you publish is decided in the lab, not in the basecaller.

## References

1. **Bentley DR, Balasubramanian S, Swerdlow HP, et al.** Accurate whole human genome sequencing using reversible terminator chemistry. *Nature.* 2008;456:53-59. [doi:10.1038/nature07517](https://doi.org/10.1038/nature07517)[^illumina]
2. **Wenger AM, Peluso P, Rowell WJ, et al.** Accurate circular consensus long-read sequencing improves variant detection and assembly of a human genome. *Nat Biotechnol.* 2019;37:1155-1162. [doi:10.1038/s41587-019-0217-9](https://doi.org/10.1038/s41587-019-0217-9)[^hifi]
3. **Jain M, Koren S, Miga KH, et al.** Nanopore sequencing and assembly of a human genome with ultra-long reads. *Nat Biotechnol.* 2018;36:338-345. [doi:10.1038/nbt.4060](https://doi.org/10.1038/nbt.4060)[^ont]
4. **Li H.** Minimap2: pairwise alignment for nucleotide sequences. *Bioinformatics.* 2018;34:3094-3100. [doi:10.1093/bioinformatics/bty191](https://doi.org/10.1093/bioinformatics/bty191)[^minimap]
5. **Zheng GXY, Terry JM, Belgrader P, et al.** Massively parallel digital transcriptional profiling of single cells. *Nat Commun.* 2017;8:14049. [doi:10.1038/ncomms14049](https://doi.org/10.1038/ncomms14049)[^10x]
6. **Hagemann-Jensen M, Ziegenhain C, Chen P, et al.** Single-cell RNA counting at allele and isoform resolution using Smart-seq3. *Nat Biotechnol.* 2020;38:708-714. [doi:10.1038/s41587-020-0497-0](https://doi.org/10.1038/s41587-020-0497-0)[^smartseq]
7. **Janesick A, Shelansky R, Gottscho AD, et al.** High resolution mapping of the tumor microenvironment using integrated single-cell, spatial and in situ analysis. *Nat Commun.* 2023;14:8353. [doi:10.1038/s41467-023-43458-x](https://doi.org/10.1038/s41467-023-43458-x)[^xenium]
8. **Chen A, Liao S, Cheng M, et al.** Spatiotemporal transcriptomic atlas of mouse organogenesis using DNA nanoball-patterned arrays. *Cell.* 2022;185:1777-1792.e21. [doi:10.1016/j.cell.2022.04.003](https://doi.org/10.1016/j.cell.2022.04.003)[^stereoseq]
9. **Stickels RR, Murray E, Kumar P, et al.** Highly sensitive spatial transcriptomics at near-cellular resolution with Slide-seqV2. *Nat Biotechnol.* 2021;39:313-319. [doi:10.1038/s41587-020-0739-1](https://doi.org/10.1038/s41587-020-0739-1)[^slideseq]
10. **Chen KH, Boettiger AN, Moffitt JR, Wang S, Zhuang X.** Spatially resolved, highly multiplexed RNA profiling in single cells (MERFISH). *Science.* 2015;348:aaa6090. [doi:10.1126/science.aaa6090](https://doi.org/10.1126/science.aaa6090)[^merfish]

[^illumina]: Bentley et al. 2008.
[^hifi]: Wenger et al. 2019.
[^ont]: Jain et al. 2018.
[^minimap]: Li 2018.
[^10x]: Zheng et al. 2017.
[^smartseq]: Hagemann-Jensen et al. 2020.
[^xenium]: Janesick et al. 2023.
[^stereoseq]: Chen et al. 2022.
[^slideseq]: Stickels et al. 2021.
[^merfish]: Chen et al. 2015.

## Where to next

[Preprocessing overview](preprocessing.md) — what to do with the FASTQs once the sequencer hands them over.
