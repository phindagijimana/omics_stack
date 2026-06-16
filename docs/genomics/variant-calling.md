# Variant calling

> Turning a stack of short reads into a list of differences from the reference, without believing every difference is real.

A variant caller's job is deceptively simple. Look at the reads piled up at a position; decide whether the differences from the reference are noise or signal. Everything interesting happens in *how* that decision is made, and the major callers disagree enough that the choice matters.

This chapter covers germline short-read calling (the workhorse), somatic calling (different statistics, different filtering), and long-read calling (different error profile). For where the FASTQ comes from and what the reference is, see [Sequencing technologies](../fundamentals/sequencing.md) and [Reference genomes & coordinates](../fundamentals/reference-genomes.md).

## The standard pipeline

```mermaid
flowchart LR
    FQ["FASTQ (raw reads)"] -->|bwa-mem2 / minimap2| BAM["Sorted, indexed BAM"]
    BAM -->|mark duplicates| DBAM["Dedup BAM"]
    DBAM -->|BQSR (optional)| RBAM["Recal BAM"]
    RBAM -->|caller| VCF["Sample VCF / gVCF"]
    VCF -->|joint genotyping| COHORT["Cohort VCF"]
    COHORT -->|VQSR / hard filters| FINAL["Filtered VCF"]
    style FQ fill:#fff,stroke:#888
    style FINAL fill:#cfe,stroke:#444
```

The four steps that matter:

1. **Align** the reads (`bwa-mem2` for Illumina; `minimap2` for long-read or as a faster Illumina option). Output a coordinate-sorted, indexed BAM with proper read groups.
2. **Mark duplicates** (`samtools markdup`, `picard MarkDuplicates`, `sambamba`). PCR duplicates inflate allele evidence at the variant sites where libraries had bottlenecks.
3. **Call variants** (DeepVariant, GATK HaplotypeCaller, Strelka2). This is where the disagreement lives.
4. **Joint-genotype + filter** for cohorts. Single-sample VCFs are misleading at the population scale; sites called "no variant" must be distinguished from sites called "no coverage".

## DeepVariant vs GATK HaplotypeCaller vs Strelka2

The three production callers represent three different statistical views of the same pileup.

| Caller | Model | Training data | Strengths | Weaknesses |
| --- | --- | --- | --- | --- |
| **GATK HaplotypeCaller**[^haplotype] | Local de Bruijn re-assembly + PairHMM + Bayesian genotype likelihoods | Hand-engineered priors, GATK best-practices for filtering | Mature, well-documented joint-genotyping with gVCF | Tuned for Illumina; brittle on hard regions; VQSR needs truth set |
| **DeepVariant**[^deepvariant] | CNN classifier on pileup image (channel-encoded reads, bases, mapping qualities) | Trained on PrecisionFDA / GIAB truth sets | Highest F1 on benchmarks for SNVs and small indels; works across Illumina, PacBio HiFi, ONT | Black-box; out-of-distribution failures on unusual chemistries; per-sample only without GLnexus |
| **Strelka2**[^strelka2] | Tiered haplotype model + logistic-regression filter | Empirically calibrated | Fastest of the three; strong indel performance; both germline + somatic modes | Less popular in clinical pipelines; smaller ecosystem |

The honest summary: **DeepVariant wins on benchmark accuracy**, **HaplotypeCaller wins on ecosystem depth** (gVCF, VQSR, joint genotyping, VCFtools-everything compatibility), and **Strelka2 wins when speed matters**. Most clinical labs still run HaplotypeCaller because the validation paperwork is done; most large biobanks have migrated to DeepVariant.

## The gVCF + joint-genotyping pattern

For cohorts above a few dozen samples, calling each sample independently and then merging VCFs is wrong. A sample called *0/0* could mean "homozygous reference with high coverage" or "no reads at this position"; downstream you can't tell.

The gVCF format records *every* position with its evidence — reference blocks for runs of unambiguous reference, full records at variant sites. Joint genotyping then re-estimates genotypes across the cohort with shared priors, distinguishing the two cases.

The canonical GATK pattern:

```bash
# Per sample
gatk HaplotypeCaller \
  -R GRCh38.fa -I sample.bam -O sample.g.vcf.gz \
  -ERC GVCF

# Combine across cohort (use GenomicsDB for > 100 samples)
gatk GenomicsDBImport \
  -V sample1.g.vcf.gz -V sample2.g.vcf.gz \
  --genomicsdb-workspace-path cohort_db \
  -L intervals.bed

# Joint genotyping
gatk GenotypeGVCFs \
  -R GRCh38.fa -V gendb://cohort_db -O cohort.vcf.gz
```

The DeepVariant equivalent uses **GLnexus**[^glnexus] for joint calling. The pattern (per-sample gVCF, joint genotyping at cohort scale) is the same; the implementation differs.

## Somatic calling

Somatic variants are present in a subset of cells in a tumour, often at low allele fraction (VAF). The statistics that work for germline (expect 0.5 or 1.0 VAF at a true het / hom site) are wrong. You need a caller that estimates a continuous VAF and tests it against a model of error + contamination.

**Mutect2**[^mutect2] is the default. It calls somatic SNVs and indels from a tumour BAM, optionally paired with a matched normal BAM (recommended; otherwise tumour-only with a panel-of-normals).

```bash
# Tumour-normal pair
gatk Mutect2 \
  -R GRCh38.fa \
  -I tumor.bam -I normal.bam \
  --normal-sample normal_SM \
  --germline-resource af-only-gnomad.vcf.gz \
  --panel-of-normals pon.vcf.gz \
  -O somatic.vcf.gz

# Then filter
gatk FilterMutectCalls -R GRCh38.fa -V somatic.vcf.gz -O somatic.filtered.vcf.gz
```

`FilterMutectCalls` applies a learned threshold (sequencing artifacts, orientation bias, contamination, germline leakage) — do not skip it.

**Strelka2-somatic** is the alternative; it shares Strelka2's logistic-regression filter and runs in matched-pair mode only. For matched tumour-normal, Mutect2 and Strelka2 give different call sets that are typically intersected (see [Cancer genomics](cancer.md) for the consensus pattern).

### Tumour-normal vs tumour-only

| Mode | When | Risk |
| --- | --- | --- |
| **Tumour-normal** | Always preferred. Matched normal blood for solid tumours. | None; this is the gold standard. |
| **Tumour-only** with PoN + gnomAD | Archival FFPE, no normal available, ctDNA. | Many germline rare variants leak into the somatic call set; you must filter aggressively. PoN must be from the same library prep / centre. |

## Long-read variant calling

Long reads (PacBio HiFi, ONT) have different errors. HiFi is highly accurate (~Q30) but reads are kilobases long. ONT is noisier per base but exceeds 10 kb routinely and recent R10 chemistries push base accuracy past Q20. Short-read callers assume Illumina-style error profiles; they break on long reads.

The two modern long-read SNV/indel callers:

| Caller | Designed for | Notes |
| --- | --- | --- |
| **Clair3**[^clair3] | ONT (R9, R10), PacBio HiFi | Two-stage pileup + full-alignment CNN; fastest |
| **PEPPER-Margin-DeepVariant**[^pmdv] | ONT | Polishes haplotypes then runs DeepVariant; high accuracy on ONT |
| **DeepVariant** (HiFi mode) | PacBio HiFi | Native support; near-Illumina accuracy on SNVs |

For structural variants, long reads change the game entirely — see [Structural & copy-number variants](structural-variants.md).

## A practical short-read germline recipe

A reproducible end-to-end command sequence for one sample.

```bash
# 1. Align (bwa-mem2 ~2x faster than bwa for the same output)
bwa-mem2 mem -t 16 \
  -R "@RG\tID:sample1.lane1\tSM:sample1\tLB:lib1\tPL:ILLUMINA" \
  GRCh38.fa sample1_R1.fq.gz sample1_R2.fq.gz \
  | samtools sort -@ 8 -o sample1.bam -

samtools index sample1.bam

# 2. Mark duplicates
samtools markdup -@ 8 sample1.bam sample1.md.bam
samtools index sample1.md.bam

# 3. (Optional) BQSR — only if you have known-sites and want GATK best-practices
gatk BaseRecalibrator -R GRCh38.fa -I sample1.md.bam \
  --known-sites dbsnp.vcf.gz -O sample1.recal.table
gatk ApplyBQSR -R GRCh38.fa -I sample1.md.bam \
  --bqsr-recal-file sample1.recal.table -O sample1.recal.bam

# 4. Call with DeepVariant (singularity / docker container)
singularity exec -B "$PWD" deepvariant_1.6.sif \
  /opt/deepvariant/bin/run_deepvariant \
  --model_type=WGS \
  --ref=GRCh38.fa \
  --reads=sample1.md.bam \
  --output_vcf=sample1.vcf.gz \
  --output_gvcf=sample1.g.vcf.gz \
  --num_shards=16
```

The result is a single-sample VCF (immediately usable) and a gVCF (ready for joint-genotyping with GLnexus). For the cohort version, see the [variant calling walkthrough](../tutorials/variant-calling-walkthrough.md).

## Choosing a caller — quick table

| Scenario | Recommended caller | Reason |
| --- | --- | --- |
| WGS, one or a few samples | DeepVariant | Best F1; no joint-genotyping needed |
| WGS, cohort 100-100,000 | DeepVariant + GLnexus or HaplotypeCaller + GenomicsDB | gVCF + joint genotyping is the only honest pattern |
| Exome, clinical | HaplotypeCaller | Ecosystem, VQSR, accreditation paperwork done |
| Targeted panel | HaplotypeCaller or DeepVariant | Either works; check panel boundaries |
| Somatic tumour-normal | Mutect2 + (optionally) Strelka2-somatic | Intersect for high-confidence calls |
| Somatic tumour-only | Mutect2 with PoN + germline resource | Filter aggressively |
| Long-read ONT | Clair3 or PEPPER-Margin-DeepVariant | Built for ONT error profile |
| Long-read PacBio HiFi | DeepVariant (HiFi mode) or Clair3 | Near-Illumina accuracy |
| Trios for rare disease | DeepTrio + GLnexus or GATK trio mode | See [Rare disease](rare-disease.md) |

## Pitfalls

- **Missing or wrong read groups.** Without `@RG\tID:...\tSM:...`, GATK refuses to run and joint-genotyping silently fails to split samples. Set them at alignment time, not after.
- **BQSR on the wrong reference.** Base-quality score recalibration needs *known sites* — dbSNP and Mills indels for the matched reference build. Mixing GRCh37 sites with a GRCh38 BAM corrupts the recalibration model.
- **Forgetting to mark duplicates** — every duplicate read adds bogus evidence to its position. Variant allele fractions in duplicated regions become unreliable.
- **Sample mix-ups.** Always run a fingerprinting step (`somalier`, `peddy`, `verifyBamID2`) at the end of the pipeline. Empirically, a small but non-zero fraction of clinical sequencing batches contain a mislabelled sample. Catch it before reporting.
- **Mosaic variants.** A variant at VAF 0.2 in blood DNA could be a real low-level mosaic mutation (clinically important in cancer predisposition syndromes, epilepsy genes) or sequencing noise. Standard germline callers will either reject it or call it as a noisy het. Dedicated mosaic callers (MosaicHunter, DeepMosaic, MosaicForecast) exist; treat them as research tools, not turnkey clinical calls.
- **Confidence-region mismatch.** Don't compare VCFs on regions GIAB calls "low confidence". Your tool may look better or worse than published numbers purely because of region choice.
- **Joint-calling a panel with WGS.** Joint genotyping assumes the same capture; mixing them produces a sea of `./.` at off-panel sites that masquerade as missing data.

!!! warning "If you skip joint genotyping"
    Single-sample VCFs are fine for one-off interpretation but never for cohort statistics. A site called `0/0` in a single-sample VCF means "the caller did not emit a variant record here" — it can mean genuine reference, low coverage, or filter rejection. Without the gVCF you cannot tell, and downstream allele-frequency estimates are wrong by an unknown factor.

## Validation: GIAB and benchmarking

The Genome in a Bottle (GIAB) consortium publishes truth sets for several reference samples (HG001-HG007). The two you'll meet:

- **HG001 (NA12878)** — original benchmark, broad chemistry coverage.
- **HG002 (NA24385)** — current default; family trio HG002/HG003/HG004 enables trio benchmarks.

The standard benchmarking tool is `hap.py`[^happy], which performs variant normalisation, region intersection, and computes precision/recall against the truth VCF. Publish numbers stratified by SNV vs indel and by region complexity (`benchmark` vs `confident regions`).

## References

[^haplotype]: **Poplin R, Ruano-Rubio V, DePristo MA, et al.** Scaling accurate genetic variant discovery to tens of thousands of samples. *bioRxiv.* 2018. [doi:10.1101/201178](https://doi.org/10.1101/201178)
[^deepvariant]: **Poplin R, Chang P-C, Alexander D, et al.** A universal SNP and small-indel variant caller using deep neural networks. *Nat Biotechnol.* 2018;36(10):983-987. [doi:10.1038/nbt.4235](https://doi.org/10.1038/nbt.4235)
[^strelka2]: **Kim S, Scheffler K, Halpern AL, et al.** Strelka2: fast and accurate calling of germline and somatic variants. *Nat Methods.* 2018;15(8):591-594. [doi:10.1038/s41592-018-0051-x](https://doi.org/10.1038/s41592-018-0051-x)
[^glnexus]: **Yun T, Li H, Chang P-C, et al.** Accurate, scalable cohort variant calls using DeepVariant and GLnexus. *Bioinformatics.* 2021;36(24):5582-5589. [doi:10.1093/bioinformatics/btaa1081](https://doi.org/10.1093/bioinformatics/btaa1081)
[^mutect2]: **Benjamin D, Sato T, Cibulskis K, Getz G, Stewart C, Lichtenstein L.** Calling somatic SNVs and indels with Mutect2. *bioRxiv.* 2019. [doi:10.1101/861054](https://doi.org/10.1101/861054)
[^clair3]: **Zheng Z, Li S, Su J, Leung AW-S, Lam T-W, Luo R.** Symphonising short- and long-read sequencing for variant calling with Clair3. *Nat Comput Sci.* 2022;2:797-803. [doi:10.1038/s43588-022-00387-x](https://doi.org/10.1038/s43588-022-00387-x)
[^pmdv]: **Shafin K, Pesout T, Chang P-C, et al.** Haplotype-aware variant calling with PEPPER-Margin-DeepVariant enables high accuracy in nanopore long-reads. *Nat Methods.* 2021;18(11):1322-1332. [doi:10.1038/s41592-021-01299-w](https://doi.org/10.1038/s41592-021-01299-w)
[^happy]: **Krusche P, Trigg L, Boutros PC, et al.** Best practices for benchmarking germline small-variant calls in human genomes. *Nat Biotechnol.* 2019;37:555-560. [doi:10.1038/s41587-019-0054-x](https://doi.org/10.1038/s41587-019-0054-x)

8. **Cibulskis K, Lawrence MS, Carter SL, et al.** Sensitive detection of somatic point mutations in impure and heterogeneous cancer samples. *Nat Biotechnol.* 2013;31:213-219. [doi:10.1038/nbt.2514](https://doi.org/10.1038/nbt.2514)
9. **Li H, Durbin R.** Fast and accurate short read alignment with Burrows-Wheeler transform. *Bioinformatics.* 2009;25(14):1754-1760. [doi:10.1093/bioinformatics/btp324](https://doi.org/10.1093/bioinformatics/btp324)
10. **Zook JM, McDaniel J, Olson ND, et al.** An open resource for accurately benchmarking small variant and reference calls. *Nat Biotechnol.* 2019;37:561-566. [doi:10.1038/s41587-019-0074-6](https://doi.org/10.1038/s41587-019-0074-6)

## Where to next

[Structural & copy-number variants](structural-variants.md) — the variants that small-variant callers do not see, and the long reads that finally make them tractable.
