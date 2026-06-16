# Central dogma & molecular biology

> The biology that every omics file format encodes. Skim if you have a wet-lab background; read carefully if you came in through CS or stats.

Every line in a VCF, every column in a count matrix, every peak in a mass spectrum is ultimately a measurement of one of four molecules: DNA, RNA, protein, or metabolite. You cannot interpret the file without knowing what the molecule does, so we start here.

## The central dogma

```mermaid
flowchart LR
    DNA["DNA<br/>(genome, ~3.1 Gb)"] -->|transcription<br/>RNA polymerase II| RNA["pre-mRNA"]
    RNA -->|5' capping, splicing,<br/>3' polyadenylation| mRNA["mature mRNA"]
    mRNA -->|translation<br/>ribosome + tRNA| PROT["Protein"]
    PROT -->|folding, PTMs| FUNC["Functional protein"]
    DNA -.->|replication| DNA
    RNA -.->|reverse transcription<br/>(retroviruses, LINE-1)| DNA
    EPI["Epigenetic marks<br/>(5mC, H3K4me3, ...)"] -.->|modulate| DNA
    style DNA fill:#fff,stroke:#888
    style FUNC fill:#e0fff0,stroke:#444
    style EPI fill:#fffae0,stroke:#888
```

*<small>The central dogma with the modulators that the textbook version of 1958 left out: splicing, post-translational modification, reverse transcription, and the epigenetic layer that decides which genes are accessible in the first place. Original figure.</small>*

The arrows are causal but not deterministic. The same DNA produces different RNA in different cell types because chromatin and transcription factors decide what is read. The same mRNA produces different protein isoforms because splicing is regulated. The same protein behaves differently after phosphorylation. Every omics modality samples one layer of this cascade.

## DNA — the substrate

DNA is a double helix of two antiparallel strands, each a polymer of four nucleotides (A, C, G, T) linked by a phosphate-deoxyribose backbone. Base pairing is A–T and G–C, held together by hydrogen bonds (two for A–T, three for G–C — the reason GC-rich regions melt at higher temperatures and the reason GC content matters for PCR).

The human genome is ~3.1 Gb haploid, organised into 22 autosomes plus X/Y plus a 16.6 kb circular mitochondrial chromosome. About 1.5% of it codes for protein. The rest is regulatory sequence, non-coding RNA, repeats, transposable elements, and segments whose function we still argue about.

## Gene structure

A protein-coding gene is a stretch of DNA with a stereotyped layout:

```text
  5'  [promoter] [5' UTR][exon1][intron1][exon2][intron2]...[exonN][3' UTR][poly-A signal]  3'
                                      ^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^
                                      transcribed region
```

- **Promoter** — upstream sequence (TATA box, GC box, transcription-factor binding sites) where RNA polymerase II is recruited.
- **5' UTR** — transcribed but untranslated; contains ribosome-loading sequences (Kozak context).
- **Exons** — retained in the mature mRNA. Numbered 5' to 3'.
- **Introns** — spliced out. Almost always begin with `GT` and end with `AG` (the canonical splice sites).
- **3' UTR** — regulatory landing zone for miRNAs and RNA-binding proteins; controls mRNA stability and localisation.
- **Poly-A signal** — usually `AATAAA`, marks where the transcript is cleaved and polyadenylated.

GENCODE[^gencode] and RefSeq are the two reference annotations you will use. They disagree on edge cases — pick one and stay consistent across a project.

## Transcription, splicing, translation

**Transcription** copies one DNA strand into pre-mRNA. The strand actually read by polymerase is the *template* (antisense); the resulting RNA matches the *coding* (sense) strand, with U replacing T. Strandedness matters for RNA-seq library prep (see [Preprocessing overview](preprocessing.md)) and for variant calling on overlapping genes.

**Splicing** removes introns and joins exons. The spliceosome recognises the 5' splice site (`GT`), the 3' splice site (`AG`), and the branch point. Alternative splicing — exon skipping, mutually exclusive exons, alternative 5'/3' sites, intron retention — explains why ~20,000 genes produce >100,000 protein isoforms. See [Isoforms & alternative splicing](../transcriptomics/isoforms.md).

**Translation** reads mature mRNA in 3-nt codons. The ribosome starts at the AUG inside the Kozak context, walks 5' to 3', and stops at UAA / UAG / UGA. tRNAs deliver amino acids; the redundancy of the genetic code is why synonymous mutations exist.

## Post-translational modifications

A finished polypeptide is not a finished protein. Common PTMs:

- **Phosphorylation** on Ser/Thr/Tyr — the dominant signalling switch.
- **Ubiquitination** — flags proteins for proteasomal degradation.
- **Glycosylation** — adds sugar chains on Asn (N-linked) or Ser/Thr (O-linked); critical for secreted and membrane proteins.
- **Acetylation, methylation** — on histones and many other targets; central to chromatin regulation.
- **Proteolytic cleavage** — pro-proteins become active (insulin, caspases).

PTMs are where proteomics adds information that transcriptomics cannot see. See [Proteomics](../multi-omics/proteomics.md).

## Types of mutation

Variants are the bread and butter of clinical genomics. The taxonomy you need to know:

| Class | What changes | Example | Typical effect |
| --- | --- | --- | --- |
| **SNV** (single-nucleotide variant) | One base | `chr7:117559590 G>A` | Depends on context (see below) |
| **Indel** | 1–~50 bp insertion or deletion | `c.508_510delTTT` | Often frameshifts unless multiple of 3 |
| **MNV** | Multi-nucleotide block | `GA>CT` | Counted as adjacent SNVs in many tools |
| **CNV** | Copy-number gain or loss, kb–Mb | `del(22q11.2)` | Dosage effects on many genes |
| **SV** | Inversion, translocation, large indel | `BCR-ABL1 t(9;22)` | Often gene fusions, regulatory disruption |
| **STR / repeat expansion** | Tandem-repeat count | *HTT* CAG | Dynamic; threshold-dependent disease |
| **Aneuploidy** | Whole-chromosome gain or loss | trisomy 21 | Massive dosage effect |

A coding-SNV in turn falls into:

- **Synonymous** — codon changes but amino acid does not. Often (not always) silent.
- **Missense** — one amino acid swap. Effect ranges from neutral to catastrophic.
- **Nonsense** — introduces a premature stop. Truncates the protein; often triggers nonsense-mediated decay.
- **Frameshift** (indels not multiple of 3) — every downstream codon is wrong; usually loss of function.
- **Splice-site** — disrupts the canonical `GT.../...AG`; often skips an exon or retains an intron.
- **Start-loss / stop-loss** — destroys the initiator AUG or termination codon.

Non-coding variants matter too: promoter, enhancer, 5'/3' UTR, splice-region, deep intronic. Most GWAS hits land outside coding sequence; see [GWAS & polygenic risk](../genomics/gwas-prs.md).

The pathogenicity-classification grammar that turns a variant into a clinical call is ACMG/AMP 2015[^acmg], covered in [Variant interpretation](../genomics/interpretation.md).

## Inheritance modes

Mendelian disease segregates in patterns you can spot on a pedigree:

- **Autosomal dominant (AD)** — one copy is enough. Affected individuals in every generation; ~50% transmission. Examples: *BRCA1*, *NF1*, Huntington.
- **Autosomal recessive (AR)** — both copies needed. Often skips generations; consanguinity raises risk. Examples: cystic fibrosis (*CFTR*), sickle cell (*HBB*).
- **X-linked recessive** — males affected, females usually carriers. Examples: Duchenne muscular dystrophy (*DMD*), haemophilia A (*F8*).
- **X-linked dominant** — affected males and females; males often more severely affected. Example: Rett syndrome (*MECP2*).
- **Mitochondrial** — maternal inheritance only (sperm mitochondria are degraded). Heteroplasmy makes severity continuous. Example: MELAS (*MT-TL1*).
- **Y-linked** — exclusively father-to-son.
- **Imprinted** — expressed only from the maternal or paternal allele; mutations cause disease depending on parent-of-origin. Examples: Prader-Willi vs Angelman at 15q11.2.

Many "Mendelian" disorders are in fact oligogenic or modified by polygenic background. The clean textbook patterns are a starting point, not the whole story[^claussnitzer].

## Epigenetics — the regulatory layer

Same DNA, different cells. The mechanism:

- **DNA methylation** — 5-methylcytosine at CpG dinucleotides. CpG-island methylation generally silences promoters. Measured by bisulfite sequencing, EM-seq, or methylation arrays. Long-read platforms now call 5mC directly without conversion. See [Epigenomics](../multi-omics/epigenomics.md).
- **Histone modifications** — methylation, acetylation, phosphorylation of histone tails. H3K4me3 marks active promoters, H3K27ac marks active enhancers, H3K27me3 marks Polycomb-repressed regions. Measured by ChIP-seq, CUT&RUN, CUT&Tag.
- **Chromatin accessibility** — measured by ATAC-seq[^atac], DNase-seq. Open chromatin marks where transcription factors can land.
- **3D genome organisation** — Hi-C, Micro-C, Pore-C reveal topologically-associating domains and enhancer–promoter loops.

The ENCODE[^encode], Roadmap Epigenomics[^roadmap], and 4D Nucleome consortia produced reference maps; you will use them whenever you need to interpret a non-coding variant.

## Pitfalls newcomers hit

- **Confusing "gene" and "transcript"** — a gene has many transcripts. Quantify at the transcript level if isoforms matter, at the gene level if they don't.
- **Mixing reference annotations** — GENCODE and RefSeq use different exon coordinates for the same gene; don't merge results across them silently.
- **Ignoring strand** — RNA-seq, ChIP-seq, and ATAC-seq libraries can be stranded or unstranded. Misreporting it inflates noise and miscalls antisense transcripts.
- **Treating non-coding variants as "junk"** — most disease-associated variants live in regulatory DNA.
- **Forgetting the mitochondrial genome** — it is haploid-ish (heteroplasmic), uses a slightly different genetic code, and is excluded from most pipelines unless you re-enable it.

## References

1. **Crick F.** Central dogma of molecular biology. *Nature.* 1970;227:561-563. [doi:10.1038/227561a0](https://doi.org/10.1038/227561a0)
2. **International Human Genome Sequencing Consortium.** Initial sequencing and analysis of the human genome. *Nature.* 2001;409:860-921. [doi:10.1038/35057062](https://doi.org/10.1038/35057062)
3. **Frankish A, Diekhans M, Jungreis I, et al.** GENCODE 2021. *Nucleic Acids Res.* 2021;49(D1):D916-D923. [doi:10.1093/nar/gkaa1087](https://doi.org/10.1093/nar/gkaa1087)[^gencode]
4. **Richards S, Aziz N, Bale S, et al.** Standards and guidelines for the interpretation of sequence variants: a joint consensus recommendation of the ACMG and AMP. *Genet Med.* 2015;17:405-424. [doi:10.1038/gim.2015.30](https://doi.org/10.1038/gim.2015.30)[^acmg]
5. **Claussnitzer M, Cho JH, Collins R, et al.** A brief history of human disease genetics. *Nature.* 2020;577:179-189. [doi:10.1038/s41586-019-1879-7](https://doi.org/10.1038/s41586-019-1879-7)[^claussnitzer]
6. **Buenrostro JD, Giresi PG, Zaba LC, Chang HY, Greenleaf WJ.** Transposition of native chromatin for fast and sensitive epigenomic profiling of open chromatin, DNA-binding proteins and nucleosome position. *Nat Methods.* 2013;10:1213-1218. [doi:10.1038/nmeth.2688](https://doi.org/10.1038/nmeth.2688)[^atac]
7. **ENCODE Project Consortium.** An integrated encyclopedia of DNA elements in the human genome. *Nature.* 2012;489:57-74. [doi:10.1038/nature11247](https://doi.org/10.1038/nature11247)[^encode]
8. **Roadmap Epigenomics Consortium, Kundaje A, Meuleman W, et al.** Integrative analysis of 111 reference human epigenomes. *Nature.* 2015;518:317-330. [doi:10.1038/nature14248](https://doi.org/10.1038/nature14248)[^roadmap]

[^gencode]: Frankish et al. 2021.
[^acmg]: Richards et al. 2015.
[^claussnitzer]: Claussnitzer et al. 2020.
[^atac]: Buenrostro et al. 2013.
[^encode]: ENCODE Project Consortium 2012.
[^roadmap]: Roadmap Epigenomics Consortium 2015.

## Where to next

[The omics layers](omics-layers.md) — now that you know what the molecules are, see what each omics modality actually measures and what it cannot.
