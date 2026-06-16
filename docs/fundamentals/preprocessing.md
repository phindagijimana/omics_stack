# Preprocessing overview

> The pre-analysis pipeline almost every omics modality runs before the real work starts. Generic shape, modality-specific knobs.

Every aligner / counter / caller assumes its input is clean. Preprocessing is what makes that assumption true. The exact stages vary, but the skeleton is the same.

```mermaid
flowchart LR
    FQ["Raw FASTQ"] --> QC1["QC<br/>FastQC / MultiQC"]
    QC1 --> TRIM["Adapter + quality trim<br/>fastp / Trim Galore"]
    TRIM --> UMI["UMI extract<br/>(if applicable)"]
    UMI --> ALN["Align or pseudoalign"]
    ALN --> DEDUP["Mark / remove duplicates<br/>(UMI-aware where possible)"]
    DEDUP --> CAL["Recalibrate / normalise<br/>(BQSR for DNA, size-factor for RNA)"]
    CAL --> READY["Analysis-ready"]
    style FQ fill:#fff,stroke:#888
    style READY fill:#e0fff0,stroke:#444
```

*<small>The shared preprocessing skeleton. Single-cell adds cell-calling and doublet detection on top; long-read swaps BQSR for modification calling; mass-spec swaps the whole alignment branch for peak picking. Original figure.</small>*

## Step 1 — QC

The first thing to do with any FASTQ is look at it. Skipping QC and trusting the core facility is a recipe for re-running the whole pipeline a week later.

```bash
fastqc -t 8 -o qc/ sample_R*.fastq.gz
multiqc -o qc/ qc/
```

`FastQC`[^fastqc] is the visual standard; `MultiQC`[^multiqc] aggregates outputs from FastQC, fastp, STAR, samtools, GATK, salmon, and ~100 other tools into one HTML. What you actually look at:

- **Per-base quality** drop at read ends — expected, trimmable.
- **Per-base sequence content** — flat for genome, biased for the first ~10 bp of cDNA (Illumina random-priming artefact).
- **Adapter content** — should be near zero before trimming, definitely zero after.
- **Overrepresented sequences** — rRNA in a poly-A library means depletion failed; vector hits mean library contamination.
- **Duplication rate** — high duplication for a PCR-free WGS means low complexity; expected for amplicon / scRNA.

For long reads, `NanoPlot` or `pycoQC` replace FastQC.

## Step 2 — Adapter and quality trimming

Modern preference is `fastp`[^fastp] — single binary, auto-detects adapters, quality-filters, length-filters, and emits its own JSON for MultiQC. Older pipelines use `Trim Galore` (Cutadapt + FastQC).

```bash
fastp \
  -i raw/sample_R1.fastq.gz -I raw/sample_R2.fastq.gz \
  -o trim/sample_R1.fastq.gz -O trim/sample_R2.fastq.gz \
  --detect_adapter_for_pe \
  --qualified_quality_phred 20 \
  --length_required 50 \
  --json qc/sample.fastp.json --html qc/sample.fastp.html \
  --thread 8
```

For modern variant calling on Illumina, *minimal trimming is best* — aggressive quality trimming inflates mapping artefacts and BQSR can recalibrate the rest. For RNA-seq, trim adapters and very low quality (Q < 5) only. For amplicon, trim primers exactly (`cutadapt -g PRIMER_FWD -G PRIMER_REV`).

For long reads, adapter trimming is built into the basecaller (Guppy, Dorado for ONT; `pbmarkdup`/`lima` for PacBio); separate trimming is rarely needed.

## Step 3 — UMI extraction

Unique Molecular Identifiers (UMIs) are short random barcodes ligated to each molecule before PCR. They let you collapse PCR duplicates without throwing away genuinely high-coverage reads. Critical for:

- Low-input DNA / ctDNA panels.
- 10x and similar single-cell libraries (the UMI lives alongside the cell barcode).
- Bulk RNA-seq with UMI kits (NEBNext UMI, SMARTer ZapR + UMI).

The UMI lives in a fixed position in R1 (or, for 10x, inside the cell-barcode region). `umi_tools extract`[^umi] or `fastp --umi --umi_loc=read1 --umi_len=8` pulls it from the read into the read name:

```text
@A00123:45:...:1217_AGTCGTAC 1:N:0:ATCACG
GATAC...
```

so downstream tools can deduplicate by `(position, UMI)` rather than `(position)` alone.

## Step 4 — Alignment vs pseudoalignment

Two paradigms; pick on the question.

| Approach | Output | When to use |
| --- | --- | --- |
| **Full alignment** (BWA-MEM, BWA-MEM2, minimap2, STAR, HISAT2) | BAM with per-base coordinates | Variant calling, structural variants, ChIP/ATAC peak calling, splicing, any analysis that needs position |
| **Pseudoalignment / selective alignment** (salmon, kallisto)[^salmon] | Per-transcript counts | Bulk RNA-seq quantification, where transcript identity is enough |

```bash
# DNA, short-read
bwa-mem2 mem -t 16 -R "@RG\tID:S1\tSM:SAMPLE001\tLB:lib1\tPL:ILLUMINA" \
  ref/GRCh38.fa trim/sample_R1.fastq.gz trim/sample_R2.fastq.gz \
  | samtools sort -@8 -o aln/sample.bam
samtools index aln/sample.bam

# DNA / RNA, long-read
minimap2 -ax map-hifi -t 16 ref/GRCh38.fa reads.hifi.fastq.gz \
  | samtools sort -@8 -o aln/sample.bam

# RNA, splice-aware
STAR --runThreadN 16 --genomeDir ref/STAR_GRCh38 \
     --readFilesIn trim/sample_R1.fastq.gz trim/sample_R2.fastq.gz --readFilesCommand zcat \
     --outSAMtype BAM SortedByCoordinate --twopassMode Basic \
     --outFileNamePrefix aln/sample.

# RNA, pseudoalignment (no BAM)
salmon quant -i ref/salmon_GRCh38 -l A \
     -1 trim/sample_R1.fastq.gz -2 trim/sample_R2.fastq.gz \
     -p 16 --validateMappings -o quant/sample
```

Salmon's selective alignment is fast and accurate for gene/transcript-level quantification; you cannot use its output for variant calling, splicing analysis at the junction level, or any positional question. STAR + featureCounts is the alternative when you need a BAM.

## Step 5 — Mark or remove duplicates

PCR duplicates are reads from the same original molecule, amplified separately. They inflate apparent coverage and bias variant frequencies. Mark them; do not delete them (callers can ignore them, and you may want to inspect later).

```bash
# Position-based, the old standard
gatk MarkDuplicates \
  -I aln/sample.bam -O aln/sample.dedup.bam -M qc/sample.dup_metrics.txt

# Or samtools, faster, similar quality
samtools markdup -@ 8 aln/sample.bam aln/sample.dedup.bam

# UMI-aware
umi_tools dedup -I aln/sample.bam -S aln/sample.dedup.bam --paired
```

For UMI-libraries, **always** use a UMI-aware deduplicator. Position-based MarkDuplicates over-deduplicates UMI data and silently drops real molecules at high-coverage loci.

For PCR-free libraries, optical duplicates (flowcell tile artefacts) are the only true duplicates; `MarkDuplicates --REMOVE_SEQUENCING_DUPLICATES` handles that distinction.

## Step 6 — Recalibration

Two flavours, depending on modality.

### DNA: Base Quality Score Recalibration (BQSR)

Sequencer-reported quality scores have systematic biases by cycle, dinucleotide context, and lane. BQSR (GATK)[^gatk] re-estimates them using known-variant sites as truth. For deep WGS with modern Illumina or HiFi, the gain is small (often <0.1% on F1). For ctDNA, low-coverage, or older data, it still matters.

```bash
gatk BaseRecalibrator \
  -I aln/sample.dedup.bam -R ref/GRCh38.fa \
  --known-sites resources/dbsnp.vcf.gz \
  --known-sites resources/Mills_and_1000G_gold_standard.indels.vcf.gz \
  -O qc/sample.recal.table

gatk ApplyBQSR \
  -I aln/sample.dedup.bam -R ref/GRCh38.fa \
  --bqsr-recal-file qc/sample.recal.table \
  -O aln/sample.recal.bam
```

DeepVariant[^deepvariant] does not need BQSR because its CNN learns context from the data; many modern Illumina pipelines skip it entirely. The bake-off depends on caller and depth.

### Long-read: base modification calling

PacBio and ONT can call 5mC, 5hmC, 6mA directly from raw signal. The output is a BAM with `MM` and `ML` SAM tags encoding modification probability per base:

```bash
# PacBio (jasmine + ccs)
ccs --hifi-kinetics input.subreads.bam ccs.bam
jasmine ccs.bam ccs.5mc.bam

# ONT (Dorado, modern)
dorado basecaller dna_r10.4.1_e8.2_400bps_sup@v5.0.0 pod5/ \
       --modified-bases 5mC --reference ref/GRCh38.fa > calls.bam
```

`modkit` (ONT) and `pb-CpG-tools` (PacBio) convert the BAM modification tags into per-CpG methylation rates. See [Epigenomics](../multi-omics/epigenomics.md).

## Step 7 — Normalisation (RNA-specific)

Counts from RNA-seq are not directly comparable across samples — library sizes differ, library composition differs, gene length differs. The standard transforms:

| Transform | Comparable across | Used for |
| --- | --- | --- |
| Raw counts | (not comparable) | DE input (DESeq2 / edgeR / limma-voom) |
| **CPM** | samples (size only) | Visualisation, rough comparison |
| **TPM / RPKM / FPKM** | samples + genes (size + length) | Visualisation, *not* DE input |
| **DESeq2 size factors / TMM** | samples (size + composition) | DE input, robust to compositional bias |
| **VST / rlog** | samples (variance-stabilised) | PCA, clustering, heatmaps |

The headline rule: **do DE on raw counts with a proper model; do PCA on VST or rlog**. Never run DESeq2 on TPMs. See [Differential expression](../transcriptomics/diff-expression.md).

## Modality-specific add-ons

### RNA-seq

- **Strandedness check** — `infer_experiment.py` (RSeQC) or `salmon`'s autodetect. Misreporting it halves your counts on the wrong strand.
- **rRNA contamination** — sortmerna or a BWA pass against rRNA references. >10% rRNA reads in a poly-A library means depletion failed.
- **Gene-length bias** in DE — most DE methods correct for it internally; if you compute TPMs and rank them, longer genes win.
- **3' bias** — degraded RNA (RIN < 6) shows a 3' coverage bias; flag with Qualimap.

### scRNA-seq

```python
import scanpy as sc
adata = sc.read_10x_h5("raw_feature_bc_matrix.h5")
```

Pre-clustering steps:

1. **Empty-droplet filtering** — `EmptyDrops`[^emptydrops] (R) or `CellBender remove-background`[^cellbender] (Python, also denoises ambient RNA). Cell Ranger's own filter is conservative and discards real cells in heterogeneous libraries.
2. **QC filters** — drop cells by `n_genes_by_counts`, `total_counts`, and `pct_counts_mt` (mitochondrial percentage). Hard thresholds are population-specific; use per-sample distributions.
3. **Doublet detection** — `Scrublet`[^scrublet] or `DoubletFinder`[^doubletfinder]. Doublet rates are platform-specific (~0.8% per 1000 cells loaded for 10x).
4. **Normalisation** — `sc.pp.normalize_total(adata, target_sum=1e4); sc.pp.log1p(adata)` for the standard pipeline; `scran` size factors for low-depth data.

See [Single-cell RNA-seq](../single-cell/scrnaseq.md) for clustering, embedding, and annotation.

### ChIP / ATAC-seq

- **Blacklist** ENCODE blacklist regions[^blacklist] before peak calling; otherwise you get nonsense peaks at high-copy artefacts.
- **Fragment size** — ATAC fragments should show a nucleosomal periodicity (~147 bp + harmonics). Loss means insufficient or failed transposition.
- **TSS enrichment score** — ENCODE quality metric; >7 is good for ATAC.
- **Mark duplicates and remove mitochondrial reads** before peak calling — mitochondrial reads dominate ATAC libraries.

### Long-read

- **Read N50** as a QC metric — falls off rapidly if the library prep sheared the DNA. Check before you blame the basecaller.
- **Methylation BAM tags** must travel with the BAM through every downstream tool — `samtools view -h --output-fmt-option store_md=1` and avoid tools that silently strip tags.

## A reproducible skeleton

The full preprocessing on a Nextflow / Snakemake workflow looks like this (pseudocode):

```text
1. fastqc          (per sample, per FASTQ)
2. fastp           (per sample, paired)
3. align           (per sample → BAM)
4. markdup         (per sample → BAM)
5. (DNA) BQSR      (per sample → recal.BAM)
   (scRNA) cell-call + doublet
   (long-read) mod-call
6. multiqc         (aggregate everything)
7. publish         (analysis-ready files + QC report)
```

The Nextflow [`nf-core/sarek`](https://nf-co.re/sarek) (DNA), [`nf-core/rnaseq`](https://nf-co.re/rnaseq), and [`nf-core/scrnaseq`](https://nf-co.re/scrnaseq) pipelines implement this skeleton with version-pinned containers and consistent reporting. Start there before writing your own. See [Workflow languages](../data-engineering/workflows.md).

## Common mistakes

- **Trimming too aggressively** — `-q 30` quality trim removes the last 20 bp of every read on most Illumina libraries.
- **Forgetting `@RG`** — many callers need a `SM` tag; missing it produces empty VCFs with no error.
- **Position-based dedup on UMI libraries** — silently kills high-coverage truth.
- **Running BQSR without known-sites** — calibrates against your own errors, hides nothing.
- **DE on TPM** — DESeq2 is built for counts; TPMs lose the count-precision information.
- **Not running MultiQC** — you have ten tools producing a dozen logs each; aggregation is the difference between "did the run succeed" and "I have no idea what went wrong".

## References

1. **Andrews S.** FastQC: a quality control tool for high throughput sequence data. Babraham Bioinformatics 2010. [FastQC](https://www.bioinformatics.babraham.ac.uk/projects/fastqc/)[^fastqc]
2. **Ewels P, Magnusson M, Lundin S, Käller M.** MultiQC: summarize analysis results for multiple tools and samples in a single report. *Bioinformatics.* 2016;32:3047-3048. [doi:10.1093/bioinformatics/btw354](https://doi.org/10.1093/bioinformatics/btw354)[^multiqc]
3. **Chen S, Zhou Y, Chen Y, Gu J.** fastp: an ultra-fast all-in-one FASTQ preprocessor. *Bioinformatics.* 2018;34:i884-i890. [doi:10.1093/bioinformatics/bty560](https://doi.org/10.1093/bioinformatics/bty560)[^fastp]
4. **Smith T, Heger A, Sudbery I.** UMI-tools: modeling sequencing errors in Unique Molecular Identifiers to improve quantification accuracy. *Genome Res.* 2017;27:491-499. [doi:10.1101/gr.209601.116](https://doi.org/10.1101/gr.209601.116)[^umi]
5. **Patro R, Duggal G, Love MI, Irizarry RA, Kingsford C.** Salmon provides fast and bias-aware quantification of transcript expression. *Nat Methods.* 2017;14:417-419. [doi:10.1038/nmeth.4197](https://doi.org/10.1038/nmeth.4197)[^salmon]
6. **McKenna A, Hanna M, Banks E, et al.** The Genome Analysis Toolkit: a MapReduce framework for analyzing next-generation DNA sequencing data. *Genome Res.* 2010;20:1297-1303. [doi:10.1101/gr.107524.110](https://doi.org/10.1101/gr.107524.110)[^gatk]
7. **Poplin R, Chang P-C, Alexander D, et al.** A universal SNP and small-indel variant caller using deep neural networks. *Nat Biotechnol.* 2018;36:983-987. [doi:10.1038/nbt.4235](https://doi.org/10.1038/nbt.4235)[^deepvariant]
8. **Lun ATL, Riesenfeld S, Andrews T, et al.** EmptyDrops: distinguishing cells from empty droplets in droplet-based single-cell RNA sequencing data. *Genome Biol.* 2019;20:63. [doi:10.1186/s13059-019-1662-y](https://doi.org/10.1186/s13059-019-1662-y)[^emptydrops]
9. **Fleming SJ, Chaffin MD, Arduini A, et al.** Unsupervised removal of systematic background noise from droplet-based single-cell experiments using CellBender. *Nat Methods.* 2023;20:1323-1335. [doi:10.1038/s41592-023-01943-7](https://doi.org/10.1038/s41592-023-01943-7)[^cellbender]
10. **Wolock SL, Lopez R, Klein AM.** Scrublet: computational identification of cell doublets in single-cell transcriptomic data. *Cell Syst.* 2019;8:281-291.e9. [doi:10.1016/j.cels.2018.11.005](https://doi.org/10.1016/j.cels.2018.11.005)[^scrublet]
11. **McGinnis CS, Murrow LM, Gartner ZJ.** DoubletFinder: doublet detection in single-cell RNA sequencing data using artificial nearest neighbors. *Cell Syst.* 2019;8:329-337.e4. [doi:10.1016/j.cels.2019.03.003](https://doi.org/10.1016/j.cels.2019.03.003)[^doubletfinder]
12. **Amemiya HM, Kundaje A, Boyle AP.** The ENCODE blacklist: identification of problematic regions of the genome. *Sci Rep.* 2019;9:9354. [doi:10.1038/s41598-019-45839-z](https://doi.org/10.1038/s41598-019-45839-z)[^blacklist]
13. **Heumos L, Schaar AC, Lance C, et al.** Best practices for single-cell analysis across modalities. *Nat Rev Genet.* 2023;24:550-572. [doi:10.1038/s41576-023-00586-w](https://doi.org/10.1038/s41576-023-00586-w)

[^fastqc]: Andrews 2010.
[^multiqc]: Ewels et al. 2016.
[^fastp]: Chen et al. 2018.
[^umi]: Smith et al. 2017.
[^salmon]: Patro et al. 2017.
[^gatk]: McKenna et al. 2010.
[^deepvariant]: Poplin et al. 2018.
[^emptydrops]: Lun et al. 2019.
[^cellbender]: Fleming et al. 2023.
[^scrublet]: Wolock et al. 2019.
[^doubletfinder]: McGinnis et al. 2019.
[^blacklist]: Amemiya et al. 2019.

## Where to next

[Genomics — Variant calling](../genomics/variant-calling.md) for the DNA path, [Transcriptomics — Bulk RNA-seq](../transcriptomics/bulk-rnaseq.md) for the RNA path, or [Single-cell RNA-seq](../single-cell/scrnaseq.md) for the cell-resolved path. The fundamentals end here; pick the modality you actually have data for.
