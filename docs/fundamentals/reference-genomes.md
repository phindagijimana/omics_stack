# Reference genomes & coordinates

> Which genome you aligned to is half of your analysis. Get it wrong and every coordinate you publish is wrong.

A "variant at chr1:1000000" is meaningless without a reference assembly. Different assemblies give the same physical locus different coordinates, different contig names, and sometimes different sequence content. Two labs comparing variant lists across assemblies are talking past each other unless they liftover first.

```mermaid
flowchart LR
    HG19["GRCh37 / hg19<br/>(2009)"] -->|liftOver / CrossMap| HG38["GRCh38 / hg38<br/>(2013, patched)"]
    HG38 -->|complete<br/>centromeres + acrocentric arms| T2T["T2T-CHM13<br/>(2022)"]
    T2T --> PAN["Pangenome graph<br/>HPRC v1 (2023)"]
    style HG19 fill:#fff,stroke:#888
    style PAN fill:#e0fff0,stroke:#444
```

*<small>Lineage of human references. Each step adds biology the previous one could not represent. Original figure.</small>*

## The three assemblies you will see

| Assembly | Released | What it adds | Status in 2026 |
| --- | --- | --- | --- |
| **GRCh37 / hg19** | 2009 | First widely-adopted human reference | Legacy. Still ubiquitous in clinical genomics, ClinVar links, and pre-2020 cohorts |
| **GRCh38 / hg38** | 2013 (patched annually) | Better gap closure, alt loci, decoy contigs, corrected MT | Current default for new projects |
| **T2T-CHM13** | 2022[^t2t] | Telomere-to-telomere; centromeres, rDNA arrays, acrocentric short arms — ~200 Mb of new sequence | Research; clinical adoption underway |

The naming is annoying. `GRCh38` is the Genome Reference Consortium's name; `hg38` is UCSC's name for the same assembly but with `chr` prefixes and a few small contig-naming differences. They are not byte-identical even though they are biologically equivalent.

## Contig naming — `chr1` vs `1`

The single most common compatibility issue in a pipeline. Two conventions:

- **UCSC / hg-style:** `chr1, chr2, ..., chrX, chrY, chrM`
- **Ensembl / GRC-style:** `1, 2, ..., X, Y, MT`

A BAM aligned to one will not be queried by a VCF written against the other. Convert with `bcftools annotate --rename-chrs` or with a sed one-liner you will inevitably write a dozen times:

```bash
# Add chr prefix to a VCF
bcftools annotate --rename-chrs chr_name_map.tsv input.vcf.gz -Oz -o output.vcf.gz
# Where chr_name_map.tsv is:
# 1<TAB>chr1
# 2<TAB>chr2
# ...
```

The mitochondrial contig is `chrM` (UCSC, length 16,571 in hg19, **16,569 in hg38**) versus `MT` (Ensembl). The hg19 MT is **not** rCRS; hg38 uses rCRS. Variant calls on MT between hg19 and hg38 will not lift over cleanly.

## Alt loci and decoy contigs

GRCh38 ships with three classes of non-primary contig:

- **Primary assembly** — the 22+X+Y+MT you actually publish about.
- **Alternate loci** (`chr6_GL000252v2_alt`, etc.) — known polymorphic regions (HLA, KIR) represented as alternative sequences alongside the primary. A read that fits perfectly to an alt may also fit imperfectly to the primary; BWA-MEM in `-M` mode tags these as secondary.
- **Decoy contigs** (the `hs38d1` patch) — sequences not part of the assembly added so reads from EBV, retroviruses, and other contaminants stick there instead of being force-aligned to a wrong place in the primary. Always include the decoy in clinical pipelines.

The GATK Resource Bundle distributes the canonical GRCh38 with alts + decoys as `Homo_sapiens_assembly38.fasta`. Use it.

## Sex chromosomes and pseudo-autosomal regions

The X and Y chromosomes share two short homologous tracts where they recombine:

- **PAR1** on Xp22.33 / Yp11.2 — about 2.78 Mb, hg38 chrX:10,001–2,781,479.
- **PAR2** on Xq28 / Yq12 — about 0.33 Mb, hg38 chrX:155,701,383–156,030,895.

A read from PAR can equally well be assigned to X or Y. Most pipelines hard-mask the Y PARs in the reference for variant calling (`PAR-masked Y`) so the diploid X coordinates are used. Otherwise you double-count heterozygous calls and confuse downstream callers.

Sex-chromosome ploidy is sample-specific: XX females call X as diploid, XY males as haploid (outside PARs). Make sure your caller knows the sample's karyotype — pass a ploidy file to DeepVariant or use `--sample-ploidy` in GATK. Missing this is the most common reason "all my male samples have weird X heterozygosity".

## 0-based vs 1-based — the off-by-one that ate your weekend

| Convention | Used by | Half-open or inclusive |
| --- | --- | --- |
| **0-based** | BED, BAM (internal), Python ranges, UCSC tables | half-open `[start, end)` |
| **1-based** | VCF, GFF / GTF, SAM POS field, HGVS, samtools view region, UCSC browser display | inclusive `[start, end]` |

The same SNV at the 100th base of `chr1` is:

- **VCF:** `chr1 100 . A G`
- **BED:** `chr1 99 100 my_snv`
- **HGVS** (genomic): `NC_000001.11:g.100A>G`

The same exon spanning bases 200–250 is:

- **GTF:** `chr1 . exon 200 250 . + .`
- **BED:** `chr1 199 250 exon1 0 +`

When in doubt, sanity-check on a known variant whose coordinate you've looked up in UCSC. Use the canonical `bedtools` and `bcftools` conversions rather than rolling your own arithmetic.

## Liftover — moving coordinates between assemblies

You will need to liftover when:

- Merging an old hg19 cohort with new hg38 data.
- Re-using a published BED of regulatory regions on a new assembly.
- Comparing GWAS summary statistics across releases.

The tools:

| Tool | Input | Notes |
| --- | --- | --- |
| **UCSC liftOver**[^liftover] | BED / VCF / GFF | Original. Uses UCSC chain files. Fast, occasionally drops records. |
| **CrossMap**[^crossmap] | BED, VCF, BAM, GFF, BigWig | Python, supports more formats, handles VCF REF/ALT swaps. |
| **Picard LiftoverVcf** | VCF | Re-checks REF allele against target FASTA; rejects mismatches. Best for VCFs. |
| **bcftools +liftover** plugin | VCF | Modern, fast, integrates with bcftools workflows. |

Chain files describe the syntenic blocks between assemblies and are downloadable from UCSC (`hg19ToHg38.over.chain.gz`, etc.). Liftover **always** loses something — regions in the source that have no equivalent in the target, regions that inverted, regions where the reference allele changed. Always log and inspect the rejected file.

```bash
CrossMap.py vcf hg19ToHg38.chain.gz \
    input.hg19.vcf.gz \
    GRCh38.fa \
    output.hg38.vcf
```

For genome-wide-association summary statistics that are too big to liftover row-by-row, use `gwaslab` or `MungeSumstats` which batch the work and re-check effect alleles.

## Multi-assembly issues in clinical labs

Clinical genetics workflows are years behind research. As of 2026, many CLIA/CAP-accredited labs still report on hg19 because:

- The variant databases they reference (ClinVar, HGMD, LOVD) carry historical hg19 coordinates.
- Validated panels were built and approved on hg19.
- EHR-integrated reporting tools encode hg19 positions.

If you are a translational researcher publishing on hg38 and your collaborator's clinical team works on hg19, you need a documented liftover SOP. Otherwise the variant in your paper at `chr17:43,094,464` (BRCA1, hg38) and their clinical report at `chr17:41,246,481` (BRCA1, hg19) look like different variants.

!!! warning "Always store the assembly with every coordinate"
    A bare `chr17:43094464` is not a valid variant call. The minimum metadata is assembly + coordinate + ref/alt. Reject any file that does not.

## T2T-CHM13 — what is actually new

The T2T-CHM13 v2.0 assembly[^t2t] is the first complete human haploid genome. It adds roughly 200 Mb of sequence GRCh38 was missing:

- **Centromeric satellite arrays** — previously gaps. Critical for studying repeat-mediated disorders and centromere evolution.
- **Acrocentric short arms** (chrs 13, 14, 15, 21, 22) — rDNA arrays and satellite repeats.
- **Segmental duplications** — corrects errors in GRCh38's collapsed duplications. Important for clinically-relevant genes (*SMN1/2*, *SRGAP2*, *RHD*).
- **No alternate haplotypes** (it is a single haploid from a hydatidiform mole) — clean for variant calling.

Variant calling against T2T recovers thousands of "new" variants per genome — most are mis-mapped duplication artefacts from GRCh38, not new biology. The conversion of annotation databases (GENCODE, ClinVar) to T2T coordinates is ongoing.

## Pangenome graph references

A single linear reference cannot represent human diversity. The Human Pangenome Reference Consortium (HPRC) released its first draft graph in 2023[^hprc], representing 47 diverse individuals as a graph where SNVs, indels, and SVs are alternative paths rather than coordinates on one sequence.

Graph alignment tools: `vg`[^vg], `Giraffe`, `minigraph-cactus`. The output is GFA (Graphical Fragment Assembly) plus per-sample GAM (Graph Alignment / Map). Variant calling against a pangenome reduces reference bias for non-European samples and recovers structural variation that linear references miss.

Pangenomes are not (yet) the default for clinical labs but are rapidly being adopted in research, particularly for diverse-ancestry cohorts and SV-heavy disease studies.

## A quick decision aid

| Situation | Use |
| --- | --- |
| New research project, short-read | GRCh38 + decoys (GATK bundle) |
| Clinical reporting | Match your lab's validated pipeline (usually hg19 or hg38) |
| Long-read, comprehensive SVs | T2T-CHM13 |
| Non-European cohort, SV-heavy | HPRC pangenome via Giraffe or minigraph-cactus |
| Re-analysis of old data | Stay on the original assembly, liftover for cross-comparison only |

## Pitfalls

- **Mixing `chr1` and `1`** between BAM and VCF. Convert one, document which.
- **Forgetting decoy contigs** in clinical WGS — EBV / HHV reads end up mis-mapped to chr19 alts.
- **Calling the Y chromosome diploid** in XY samples. Specify ploidy.
- **Liftover without checking the reject file.** Real biology can hide in the discarded rows.
- **Reporting coordinates without assembly.** Every coordinate in a paper, every variant in a clinical letter must specify GRCh37 or GRCh38.
- **Assuming MT works across assemblies.** It does not.

## References

1. **Schneider VA, Graves-Lindsay T, Howe K, et al.** Evaluation of GRCh38 and de novo haploid genome assemblies demonstrates the enduring quality of the reference assembly. *Genome Res.* 2017;27:849-864. [doi:10.1101/gr.213611.116](https://doi.org/10.1101/gr.213611.116)
2. **Nurk S, Koren S, Rhie A, et al.** The complete sequence of a human genome. *Science.* 2022;376:44-53. [doi:10.1126/science.abj6987](https://doi.org/10.1126/science.abj6987)[^t2t]
3. **Liao W-W, Asri M, Ebler J, et al.** A draft human pangenome reference. *Nature.* 2023;617:312-324. [doi:10.1038/s41586-023-05896-x](https://doi.org/10.1038/s41586-023-05896-x)[^hprc]
4. **Hickey G, Heller D, Monlong J, et al.** Genotyping structural variants in pangenome graphs using the vg toolkit. *Genome Biol.* 2020;21:35. [doi:10.1186/s13059-020-1941-7](https://doi.org/10.1186/s13059-020-1941-7)[^vg]
5. **Zhao H, Sun Z, Wang J, et al.** CrossMap: a versatile tool for coordinate conversion between genome assemblies. *Bioinformatics.* 2014;30:1006-1007. [doi:10.1093/bioinformatics/btt730](https://doi.org/10.1093/bioinformatics/btt730)[^crossmap]
6. **Kuhn RM, Haussler D, Kent WJ.** The UCSC genome browser and associated tools. *Brief Bioinform.* 2013;14:144-161. [doi:10.1093/bib/bbs038](https://doi.org/10.1093/bib/bbs038)[^liftover]
7. **Aganezov S, Yan SM, Soto DC, et al.** A complete reference genome improves analysis of human genetic variation. *Science.* 2022;376:eabl3533. [doi:10.1126/science.abl3533](https://doi.org/10.1126/science.abl3533)
8. **Rhie A, Nurk S, Cechova M, et al.** The complete sequence of a human Y chromosome. *Nature.* 2023;621:344-354. [doi:10.1038/s41586-023-06457-y](https://doi.org/10.1038/s41586-023-06457-y)

[^t2t]: Nurk et al. 2022.
[^hprc]: Liao et al. 2023.
[^vg]: Hickey et al. 2020.
[^crossmap]: Zhao et al. 2014.
[^liftover]: Kuhn et al. 2013.

## Where to next

[Sequencing technologies](sequencing.md) — how the FASTQs you are about to align to these references actually get made.
