# Structural & copy-number variants

> The variants small-variant callers ignore. Bigger than 50 bp, dominated by repeats, and the place where short reads still lose to long reads.

A *structural variant* (SV) is any rearrangement of at least 50 bp: deletions, duplications, insertions, inversions, translocations, and the complex events that combine them. *Copy-number variants* (CNVs) are a subset — deletions or duplications observed as changes in dosage. Both classes are clinically critical, both are under-detected on short-read sequencing, and both have a fundamentally different toolchain from SNV / indel calling.

This chapter assumes you've read [Variant calling](variant-calling.md). The format on disk is still VCF (SVs use `INFO/SVTYPE`, `INFO/END`, `INFO/SVLEN` per VCFv4.2); the inference machinery is entirely different.

## Why short-read SV calling is hard

A 150 bp read aligned uniquely to GRCh38 sees a window 150 bp wide. A deletion 1 kb long, an insertion 500 bp long, or an inversion spanning a low-copy repeat is invisible to base-by-base pileup. The signal must come from indirect evidence:

```mermaid
flowchart LR
    READ["150 bp read pair"] --> SR["Split read<br/>(part maps left,<br/>part maps right)"]
    READ --> DP["Discordant pair<br/>(insert size or orientation<br/>differs from library)"]
    READ --> DOC["Depth of coverage<br/>(drop or gain across region)"]
    READ --> ASM["Local assembly<br/>(de novo contig spans breakpoint)"]
    SR --> CALL["SV call"]
    DP --> CALL
    DOC --> CALL
    ASM --> CALL
    style CALL fill:#cfe,stroke:#444
```

Each of those signal types is noisy on its own. Reliable callers combine at least two, and most do all four. The fundamental limits:

- **Insertions** of more than ~100 bp are invisible to split reads (the read can't span them) and to depth (no copy-number change). Sensitivity collapses; published numbers around 25-50% are typical.
- **Repeat-mediated SVs** — deletions / duplications mediated by SINE, LINE, segmental-duplication, or VNTR sequence — give ambiguous breakpoint mapping. Multiple plausible alignments compete.
- **Heterozygous SVs at low VAF** in mixed samples are hard to distinguish from misalignment.

The empirical result: GIAB benchmarks show short-read SV F1 around 0.6-0.7; long-read SV F1 above 0.9.

## Short-read SV callers

| Caller | Approach | Strengths | Notes |
| --- | --- | --- | --- |
| **Manta**[^manta] | Local assembly + paired-end + split-read | Fast, robust, integrates well with Strelka2 | Default for many clinical pipelines |
| **Delly**[^delly] | Paired-end + split-read + read-depth + small-event re-assembly | Strong on translocations and inversions | Older but well-validated |
| **GRIDSS**[^gridss] | Genome-wide breakend assembly | Highest sensitivity for complex / chained events; excellent for cancer | Slower, heavier infrastructure |
| **smoove** | Wraps LUMPY + svtyper + duphold | Easy single-command pipeline; widely used in population studies | Inherits LUMPY's underlying model |
| **dysgu**[^dysgu] | Pileup + ML re-genotyper | Modern, fast, good indel-vs-SV boundary | Less ecosystem maturity |

The honest default for short-read SV is **Manta** for germline single-sample / small-cohort, **GRIDSS** when sensitivity matters (cancer rearrangements, complex disease loci), and a multi-caller consensus when stakes are high.

## Long-read SV callers

Long reads change the regime: a 15 kb HiFi or 30 kb ONT read either spans a structural breakpoint or aligns wholly on one side. The signal is direct. The result is the SV calls that short-read sequencing struggled with — particularly insertions, repeat-expansions, and balanced rearrangements — become routine.

| Caller | Tech | Notes |
| --- | --- | --- |
| **Sniffles2**[^sniffles2] | ONT, PacBio | Modern default; population-scale joint calling |
| **cuteSV**[^cutesv] | ONT, PacBio | Often paired with Sniffles for consensus |
| **pbsv** | PacBio HiFi | PacBio's own caller; well-integrated with their tools |
| **SVIM** | ONT, PacBio | Older; strong baseline |
| **Severus** | ONT, PacBio | Somatic SV in cancer |

Long-read SV calls on GIAB HG002 with ~30x HiFi exceed 95% F1 on insertions and deletions and approach 90% on more complex classes. The recommendation for any project where SVs matter and budget allows is unambiguous: sequence long reads.

## Copy-number variants

CNV calling sits in an awkward place. It can be performed:

- **From the same WGS/WES BAM** as the small variants, using depth-of-coverage segmentation.
- **From array data** (SNP arrays, CGH) — historically the clinical default.
- **From off-target reads** of capture sequencing (a clever trick that turns "wasted" reads into CNV signal).

The standard tools:

| Tool | Designed for | Notes |
| --- | --- | --- |
| **GATK gCNV**[^gcnv] | WES, large cohorts | Hierarchical model with batch effects; current GATK best-practice for germline exome CNV |
| **XHMM**[^xhmm] | WES | HMM over depth z-scores; older but still cited |
| **exomeDepth** | WES | R package; HMM with reference panel from same batch |
| **CNVkit**[^cnvkit] | Tumour WES / panel | Workhorse for cancer CNV; handles on-target + off-target reads |
| **ichorCNA**[^ichorcna] | Low-pass ctDNA WGS | Tumour-fraction estimation + CNV from sparse coverage; the standard for circulating tumour DNA |
| **PennCNV / QuantiSNP** | SNP arrays | Legacy; still used in CMA workflows |

For WGS germline CNV the practical answer is usually to let an SV caller (Manta, Delly) handle the breakpoint-anchored events and let a depth-based tool handle the long, repeat-anchored ones; merge. For exome the answer is **GATK gCNV** with a batch of at least 30 same-capture samples as a reference panel.

## Merging callers — SURVIVOR, svdb, Jasmine

No single SV caller catches everything, and naive VCF intersection won't work because two callers will place the same deletion at slightly different breakpoints. You need a merge tool that allows fuzzy coordinates.

| Tool | Notes |
| --- | --- |
| **SURVIVOR**[^survivor] | Original; merges by distance + type + length tolerance |
| **svdb** | Faster, better at preserving sample-level genotype calls |
| **Jasmine**[^jasmine] | Designed for long-read calls; preserves per-sample evidence in cohorts |

A typical consensus pattern for short-read SV:

```bash
# Call with two tools
manta --bam sample.bam --referenceFasta GRCh38.fa --runDir manta_run
delly call -g GRCh38.fa -o sample.delly.bcf sample.bam

# Normalise (consistent representation)
bcftools view manta_run/results/variants/diploidSV.vcf.gz \
  | bcftools sort -Oz -o sample.manta.vcf.gz

bcftools view sample.delly.bcf | bcftools sort -Oz -o sample.delly.vcf.gz

# Merge with SURVIVOR (50 bp slack, same type, same strand)
ls sample.manta.vcf.gz sample.delly.vcf.gz > vcf_list.txt
SURVIVOR merge vcf_list.txt 50 2 1 1 0 30 sample.consensus.vcf
```

Two-caller agreement is usually a strong precision filter; require three callers if you need very high precision (the population-scale call sets of gnomAD-SV and 1000 Genomes use multi-caller consensus).

## Benchmarking — HG002 and GIAB

The Genome in a Bottle (GIAB) consortium publishes the most-used SV truth set on HG002, derived from PacBio HiFi + ONT + Bionano optical maps + 10x Genomics linked reads + Strand-seq[^giab_sv]. It covers ~12,000 confidently called insertions and deletions in defined Tier-1 regions.

The evaluation tool is **Truvari**[^truvari], which performs SV-aware comparison (sequence similarity for insertions, breakpoint slack for deletions). Always evaluate on a defined region (the Tier-1 BED) and report SV-type-stratified F1.

```bash
# Compare your callset against GIAB truth
truvari bench \
  -b HG002_SVs_Tier1_v0.6.vcf.gz \
  -c your_sv_calls.vcf.gz \
  --includebed HG002_SVs_Tier1_v0.6.bed \
  -o truvari_output \
  --reference GRCh38.fa
```

For copy-number specifically, the GIAB CNV truth set is sparser; cancer CN benchmarks more often use simulated tumour mixtures.

## A practical recipe

A reasonable default for a project where SVs need to be reliable but only short-read data is available:

```bash
# 1. Manta — assembly-based, fast
configManta.py \
  --bam sample.md.bam \
  --referenceFasta GRCh38.fa \
  --runDir manta_run
manta_run/runWorkflow.py -j 16

# 2. Delly — paired-end + split-read
delly call -g GRCh38.fa -o sample.delly.bcf sample.md.bam
bcftools view sample.delly.bcf -Oz -o sample.delly.vcf.gz
tabix sample.delly.vcf.gz

# 3. SURVIVOR merge
ls manta_run/results/variants/diploidSV.vcf.gz sample.delly.vcf.gz > vcfs.txt
SURVIVOR merge vcfs.txt 500 2 1 1 0 30 sample.sv.vcf

# 4. Annotate with AnnotSV (gene overlap, ClinVar, OMIM)
AnnotSV -SVinputFile sample.sv.vcf -outputFile sample.sv.annotated.tsv

# 5. Filter — SURVIVOR_support >= 2, length >= 50, region quality
```

For long-read the equivalent is **Sniffles2 + cuteSV with Jasmine** — same idea, much higher precision and recall.

## Where SVs hide and why it matters

Recent population-scale resources have caught up to SVs. The 1000 Genomes Project Phase 3 SV release[^1kg_sv], gnomAD-SV[^gnomad_sv], and the Human Pangenome Reference Consortium's long-read panel[^hprc] together establish that a typical human genome carries ~10,000 SVs (most small, most in repeats) and that some clinically important loci (the alpha-globin cluster, the SMN1/SMN2 paralogs, the MHC, HLA, KIR loci) are essentially invisible to short reads. The HPRC pangenome reference is the modern long-term answer; short-read pipelines that ignore it will continue to miss real variation in these regions.

For clinical work the practical implication: any negative result on a short-read pipeline at a clinically relevant SV-rich locus (DMD, SMN, F8 inversion, RPGR ORF15) requires a confirmatory MLPA, long-read assay, or optical-map result before being reported.

## Pitfalls

- **Reporting breakpoints as if they were base-precise.** Most short-read SV breakpoints have ±5 bp to ±50 bp uncertainty. Round in the report.
- **Comparing SV call sets without region intersection.** Two callers may have different blacklist regions; raw counts mislead.
- **Calling SVs from a BAM with unmarked duplicates.** PCR duplicates fake split-read clusters.
- **Trusting one CNV tool's exact breakpoints.** Depth segmentation is smooth; exon boundaries are not. Always intersect against the gene model and report by exon coverage.
- **Calling CNV from a coverage-uneven WES batch.** GATK gCNV needs a batch of >= 30 same-capture samples for the noise model. Smaller batches give unreliable calls.
- **Mixing SVs from different references.** SVs use coordinates in the reference; lifting them with `liftOver` between GRCh37 and GRCh38 fails silently on repeat regions.

## References

[^manta]: **Chen X, Schulz-Trieglaff O, Shaw R, et al.** Manta: rapid detection of structural variants and indels for germline and cancer sequencing applications. *Bioinformatics.* 2016;32(8):1220-1222. [doi:10.1093/bioinformatics/btv710](https://doi.org/10.1093/bioinformatics/btv710)
[^delly]: **Rausch T, Zichner T, Schlattl A, Stütz AM, Benes V, Korbel JO.** DELLY: structural variant discovery by integrated paired-end and split-read analysis. *Bioinformatics.* 2012;28(18):i333-i339. [doi:10.1093/bioinformatics/bts378](https://doi.org/10.1093/bioinformatics/bts378)
[^gridss]: **Cameron DL, Schröder J, Penington JS, et al.** GRIDSS: sensitive and specific genomic rearrangement detection using positional de Bruijn graph assembly. *Genome Res.* 2017;27(12):2050-2060. [doi:10.1101/gr.222109.117](https://doi.org/10.1101/gr.222109.117)
[^dysgu]: **Cleal K, Baird DM.** Dysgu: efficient structural variant calling using short or long reads. *Nucleic Acids Res.* 2022;50(9):e53. [doi:10.1093/nar/gkac039](https://doi.org/10.1093/nar/gkac039)
[^sniffles2]: **Smolka M, Paulin LF, Grochowski CM, et al.** Detection of mosaic and population-level structural variants with Sniffles2. *Nat Biotechnol.* 2024;42:1571-1580. [doi:10.1038/s41587-023-02024-y](https://doi.org/10.1038/s41587-023-02024-y)
[^cutesv]: **Jiang T, Liu Y, Jiang Y, et al.** Long-read-based human genomic structural variation detection with cuteSV. *Genome Biol.* 2020;21:189. [doi:10.1186/s13059-020-02107-y](https://doi.org/10.1186/s13059-020-02107-y)
[^gcnv]: **Babadi M, Fu JM, Lee SK, et al.** GATK-gCNV enables the discovery of rare copy-number variants from exome sequencing data. *Nat Genet.* 2023;55:1589-1597. [doi:10.1038/s41588-023-01449-0](https://doi.org/10.1038/s41588-023-01449-0)
[^xhmm]: **Fromer M, Moran JL, Chambert K, et al.** Discovery and statistical genotyping of copy-number variation from whole-exome sequencing depth. *Am J Hum Genet.* 2012;91(4):597-607. [doi:10.1016/j.ajhg.2012.08.005](https://doi.org/10.1016/j.ajhg.2012.08.005)
[^cnvkit]: **Talevich E, Shain AH, Botton T, Bastian BC.** CNVkit: genome-wide copy number detection and visualization from targeted DNA sequencing. *PLoS Comput Biol.* 2016;12(4):e1004873. [doi:10.1371/journal.pcbi.1004873](https://doi.org/10.1371/journal.pcbi.1004873)
[^ichorcna]: **Adalsteinsson VA, Ha G, Freeman SS, et al.** Scalable whole-exome sequencing of cell-free DNA reveals high concordance with metastatic tumors. *Nat Commun.* 2017;8:1324. [doi:10.1038/s41467-017-00965-y](https://doi.org/10.1038/s41467-017-00965-y)
[^survivor]: **Jeffares DC, Jolly C, Hoti M, et al.** Transient structural variations have strong effects on quantitative traits and reproductive isolation in fission yeast. *Nat Commun.* 2017;8:14061. [doi:10.1038/ncomms14061](https://doi.org/10.1038/ncomms14061)
[^jasmine]: **Kirsche M, Prabhu G, Sherman R, et al.** Jasmine and Iris: population-scale structural variant comparison and analysis. *Nat Methods.* 2023;20:408-417. [doi:10.1038/s41592-022-01753-3](https://doi.org/10.1038/s41592-022-01753-3)
[^giab_sv]: **Zook JM, Hansen NF, Olson ND, et al.** A robust benchmark for detection of germline large deletions and insertions. *Nat Biotechnol.* 2020;38:1347-1355. [doi:10.1038/s41587-020-0538-8](https://doi.org/10.1038/s41587-020-0538-8)
[^truvari]: **English AC, Menon VK, Gibbs RA, Metcalf GA, Sedlazeck FJ.** Truvari: refined structural variant comparison preserves allelic diversity. *Genome Biol.* 2022;23:271. [doi:10.1186/s13059-022-02840-6](https://doi.org/10.1186/s13059-022-02840-6)
[^1kg_sv]: **Byrska-Bishop M, Evani US, Zhao X, et al.** High-coverage whole-genome sequencing of the expanded 1000 Genomes Project cohort including 602 trios. *Cell.* 2022;185(18):3426-3440. [doi:10.1016/j.cell.2022.08.004](https://doi.org/10.1016/j.cell.2022.08.004)
[^gnomad_sv]: **Collins RL, Brand H, Karczewski KJ, et al.** A structural variation reference for medical and population genetics. *Nature.* 2020;581:444-451. [doi:10.1038/s41586-020-2287-8](https://doi.org/10.1038/s41586-020-2287-8)
[^hprc]: **Liao W-W, Asri M, Ebler J, et al.** A draft human pangenome reference. *Nature.* 2023;617:312-324. [doi:10.1038/s41586-023-05896-x](https://doi.org/10.1038/s41586-023-05896-x)

## Where to next

[Variant annotation](annotation.md) — once the variants are called, attaching biological meaning to each row of the VCF.
