# End-to-end variant calling

> A trio (mother + father + proband) processed FASTQ → annotated VCF using `nf-core/sarek`, then filtered to candidate de novo variants. The reference workflow for a clinical-grade germline call.

This tutorial covers everything between raw reads and a candidate-variant table. It assumes you finished [Getting started → Your first variant call](../getting-started/first-variant.md).

## What we'll do

```mermaid
flowchart LR
    F[3 × paired-end FASTQ<br/>mother + father + proband] -->|nf-core/sarek| V[VCF + BAM + MultiQC]
    V -->|VEP + plugins| A[Annotated VCF]
    A -->|slivar trio filter| D[Candidate de novo TSV]
    style F fill:#fff,stroke:#888
    style D fill:#e0fff0,stroke:#444
```

## Dataset

We use the GIAB Ashkenazi trio sub-sampled to chr22, which fits on a laptop:

| Sample | Role | Coverage | Files |
|---|---|---|---|
| HG002 | Proband (NA24385) | 30× WGS sub-sampled | `HG002_chr22_R1.fastq.gz`, `HG002_chr22_R2.fastq.gz` |
| HG003 | Father (NA24149) | 30× WGS sub-sampled | `HG003_chr22_R1.fastq.gz`, `HG003_chr22_R2.fastq.gz` |
| HG004 | Mother (NA24143) | 30× WGS sub-sampled | `HG004_chr22_R1.fastq.gz`, `HG004_chr22_R2.fastq.gz` |

```bash
mkdir -p ~/sarek_demo && cd ~/sarek_demo

# Sub-sampled trio FASTQs (~1.5 GB)
for sample in HG002 HG003 HG004; do
  for r in R1 R2; do
    wget "https://github.com/phindagijimana/omics_stack/raw/main/fixtures/giab-trio-chr22/${sample}_${r}.fastq.gz"
  done
done
```

## The pipeline — `nf-core/sarek`

`nf-core/sarek`[^sarek] is the standard nf-core pipeline for germline and somatic variant calling. It wraps BWA-MEM2 alignment, GATK best-practices preprocessing, multiple callers (DeepVariant, HaplotypeCaller, Strelka, Mutect2), variant annotation (VEP, snpEff), and MultiQC.

```bash
# Samplesheet
cat > samplesheet.csv <<EOF
patient,sample,lane,fastq_1,fastq_2
trio01,HG002,L001,/data/HG002_R1.fastq.gz,/data/HG002_R2.fastq.gz
trio01,HG003,L001,/data/HG003_R1.fastq.gz,/data/HG003_R2.fastq.gz
trio01,HG004,L001,/data/HG004_R1.fastq.gz,/data/HG004_R2.fastq.gz
EOF

# Run with Apptainer + the chr22-only test profile + DeepVariant
nextflow run nf-core/sarek -r 3.4.2 \
    -profile test,singularity \
    --input samplesheet.csv \
    --outdir results \
    --tools deepvariant,vep \
    --genome GATK.GRCh38 \
    --intervals "chr22" \
    -resume
```

What this does, step-by-step:

1. Trim FASTQs (fastp).
2. Align with BWA-MEM2 → sort → index.
3. Mark duplicates (GATK MarkDuplicates).
4. Base Quality Score Recalibration (BQSR).
5. Per-sample variant call with DeepVariant.
6. Joint-call with GLnexus.
7. Annotate with VEP + ClinVar + gnomAD + AlphaMissense + SpliceAI.
8. QC report (MultiQC).

On a laptop the chr22 subset finishes in ~20 minutes. On a 30× WGS run on a 64-core HPC node, expect ~6 hours.

## Inspect outputs

```bash
tree results/ -L 2
```

```text
results/
├── multiqc/multiqc_report.html
├── preprocessing/
│   ├── markduplicates/HG002.bam
│   ├── markduplicates/HG003.bam
│   └── markduplicates/HG004.bam
├── variant_calling/
│   └── deepvariant/trio01/trio01.vcf.gz
├── annotation/
│   └── vep/trio01/trio01_VEP.vcf.gz
└── pipeline_info/
    ├── execution_report.html
    ├── software_versions.yml
    └── samplesheet.valid.csv
```

Three files matter most:

- `multiqc_report.html` — coverage, duplication, alignment metrics across all 3 samples. Check the proband's mean coverage is in the 25-35× range and duplicate rate < 20%.
- `trio01.vcf.gz` — the joint-called trio VCF.
- `trio01_VEP.vcf.gz` — the annotated trio VCF (input to interpretation).

## Annotate with the modern plugins

The default VEP run in nf-core/sarek includes ClinVar and gnomAD but not always AlphaMissense / SpliceAI. To force them, configure VEP with the right plugin files:

```bash
apptainer pull docker://ensemblorg/ensembl-vep:release_112.0

apptainer exec ensembl-vep_release_112.0.sif vep \
    --input_file results/variant_calling/deepvariant/trio01/trio01.vcf.gz \
    --output_file annotated.vcf.gz --vcf \
    --cache --dir_cache ~/vep_cache --offline \
    --everything \
    --plugin AlphaMissense,file=~/vep_cache/AlphaMissense_hg38.tsv.gz \
    --plugin SpliceAI,snv=~/vep_cache/spliceai_snv.hg38.vcf.gz,indel=~/vep_cache/spliceai_indel.hg38.vcf.gz \
    --plugin REVEL,file=~/vep_cache/new_tabbed_revel_grch38.tsv.gz \
    --plugin gnomADe \
    --plugin gnomADg \
    --fork 4 --compress_output bgzip
```

See [Genomics → Annotation](../genomics/annotation.md) for the full annotator catalogue.

## Filter to candidate de novo

`slivar`[^slivar] is purpose-built for trio filtering. Define genotype and frequency constraints in a small expression language:

```bash
slivar expr --vcf annotated.vcf.gz \
    --ped trio01.ped \
    --gnotate ~/slivar_data/gnomad.hg38.v4.zip \
    --info "INFO.gnomad_popmax_af < 0.001 && INFO.impactful" \
    --trio "denovo:denovo(kid, mom, dad) && (INFO.AlphaMissense > 0.5 || INFO.SpliceAI_max > 0.5)" \
    --pass-only \
    --out-vcf denovo_candidates.vcf.gz
```

PED file:

```text
# family_id  individual  paternal  maternal  sex  affected
trio01       HG002        HG003     HG004    1    2
trio01       HG003        0         0        1    1
trio01       HG004        0         0        2    1
```

This filters to variants that:

- Have `gnomAD popmax AF < 0.1%` (rare).
- Are predicted impactful (missense, stop-gain, splice, frameshift).
- Are de novo by genotype (proband het, both parents homo-ref).
- Have AlphaMissense > 0.5 *or* SpliceAI > 0.5 (pathogenicity / splice prediction).

For the GIAB trio you'll typically see ~10 candidates on chr22 alone; on whole genome ~30-60. Then [interpretation](../genomics/interpretation.md) for ACMG/AMP scoring.

## Common errors and how to fix them

- **`OUT_OF_MEMORY` on MarkDuplicates.** Increase `--max_memory` in the Nextflow config; MarkDuplicates is the memory peak.
- **GLnexus joint-call fails on small chromosome.** Use `--joint_germline_only_calling=false` to fall back to per-sample VCFs.
- **VEP cache missing AlphaMissense.** Download `AlphaMissense_hg38.tsv.gz` from the AlphaMissense release and `tabix -p vcf` it.
- **slivar reports zero de novo.** Check the PED. The proband must be `affected=2`; the parents must be `affected=1`. The order of fields matters.

## Reproducibility

The pipeline runs above pin: `nf-core/sarek` 3.4.2, `GRCh38` from the Broad bundle, Apptainer (Singularity) images at digests captured by nf-core's wave system. The full software inventory is in `results/pipeline_info/software_versions.yml`. Re-running with `-resume` re-uses cached intermediates. See [Computing → Reproducibility](../computing/reproducibility.md) for the full discipline.

## What you just did

- Ran a clinical-grade germline pipeline (alignment → joint-called VCF) on a trio.
- Annotated with the canonical pathogenicity + frequency stack.
- Filtered to a candidate de novo set of ~30-60 variants.

The next step in a real diagnostic case is ACMG/AMP classification of each candidate ([Genomics → Interpretation](../genomics/interpretation.md)), often combined with HPO-driven prioritisation ([Genomics → Rare disease](../genomics/rare-disease.md)).

## References

[^sarek]: Hanssen F, Garcia MU, Folkersen L, et al. nf-core/sarek: an updated workflow to call variants, identify structural variants and detect lineage-specific events. *Bioinform Adv.* 2024;4:vbae059. [doi:10.1093/bioadv/vbae059](https://doi.org/10.1093/bioadv/vbae059)
[^slivar]: Pedersen BS, Brown JM, Dashnow H, et al. Effective variant filtering and expected candidate variant yield in studies of rare human disease. *NPJ Genom Med.* 2021;6:60. [doi:10.1038/s41525-021-00227-3](https://doi.org/10.1038/s41525-021-00227-3)

## Where to next

[Bulk RNA-seq differential expression](rnaseq-de.md) — the standard transcriptomics tutorial.
