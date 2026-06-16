# Capstone — FASTQ to clinical report

> One proband whole-exome FASTQ, processed end-to-end into a ClinVar-cross-referenced, ACMG/AMP-style draft variant report. Touches every section of the handbook.

This is the synthesis exercise. If you can finish it from a clean machine, you have internalised the whole stack.

## What we'll build

```mermaid
flowchart LR
    F[Proband WES FASTQs] --> A[nf-core/sarek<br/>BAM + VCF]
    A --> V[VEP + AlphaMissense + SpliceAI<br/>annotated VCF]
    V --> H[HPO phenotype prioritisation<br/>Exomiser]
    V --> S[slivar rare-impactful filter]
    H --> R[Top-N candidate variants]
    S --> R
    R --> C[ACMG/AMP draft classification<br/>+ ClinVar / OMIM / GeneReviews lookup]
    C --> REPORT[Draft variant report]
    style F fill:#fff,stroke:#888
    style REPORT fill:#e0fff0,stroke:#444
```

Concretely we'll produce a Markdown report listing 1-5 candidate variants, each with: genomic coordinates, gene, predicted protein change, frequency in gnomAD, pathogenicity scores (AlphaMissense, SpliceAI, REVEL), HPO-driven phenotype match, ClinVar entry (if any), provisional ACMG/AMP class, and links to GeneReviews / OMIM. A real clinical report is reviewed by a genetic counsellor and a board-certified clinical lab director before it leaves the lab — this is the draft they would refine.

## Setup — one machine, one command

```bash
mkdir -p ~/capstone && cd ~/capstone

# Pull the capstone bundle: proband WES FASTQs (chr1-22 subset),
# HPO terms, references, and the analysis Makefile
git clone https://github.com/phindagijimana/omics_stack-capstone.git .

# Verify checksums match the manifest
sha256sum -c manifests/inputs.sha256

# Build the Apptainer images (pinned digests)
make pull-images

# Reproduce the analysis end-to-end
make reproduce
```

The full `make reproduce` target chains every step in this tutorial. The sections below walk through each link.

## Step 1 — Pipeline

```bash
nextflow run nf-core/sarek -r 3.4.2 \
    -profile slurm,singularity \
    -c configs/capstone.config \
    --input samplesheet.csv \
    --outdir results \
    --tools deepvariant,vep \
    --genome GATK.GRCh38 \
    --wes \
    --intervals data/exome_targets.bed \
    -resume
```

The `-c configs/capstone.config` pins per-process memory + container digests; `--wes` switches sarek to WES mode (DeepVariant + bed-targeted joint calling).

## Step 2 — Enrich annotation

Run VEP with the modern pathogenicity stack:

```bash
make annotate
```

Internally this runs:

```bash
vep --input_file results/variant_calling/deepvariant/proband/proband.vcf.gz \
    --output_file results/annotated/proband.vep.vcf.gz \
    --cache --offline --dir_cache /refs/vep_cache_112 \
    --everything --pick_allele_gene \
    --custom file=/refs/clinvar_20240601.vcf.gz,name=ClinVar,type=vcf,fields=CLNSIG%CLNDN \
    --plugin AlphaMissense,file=/refs/AlphaMissense_hg38.tsv.gz \
    --plugin SpliceAI,snv=/refs/spliceai_snv.hg38.vcf.gz,indel=/refs/spliceai_indel.hg38.vcf.gz \
    --plugin REVEL,file=/refs/revel_grch38.tsv.gz \
    --plugin gnomADe --plugin gnomADg \
    --compress_output bgzip --fork 4
tabix -p vcf results/annotated/proband.vep.vcf.gz
```

## Step 3 — Phenotype-driven prioritisation with Exomiser

```bash
# The proband's HPO terms come from the clinic
cat data/hpo_terms.txt
# HP:0001263  Global developmental delay
# HP:0000252  Microcephaly
# HP:0001250  Seizure
# HP:0001999  Abnormal facial shape

make exomiser
```

This wraps:

```bash
java -jar /opt/exomiser/exomiser-cli.jar \
    --analysis configs/exomiser_analysis.yml \
    --vcf results/annotated/proband.vep.vcf.gz \
    --output-prefix results/exomiser/proband
```

Exomiser[^exomiser] combines:

- gene-level scores from variants (deleteriousness)
- phenotype match to known disease HPO profiles (using HiPHIVE)
- prior probability of gene–disease relationship (from OMIM, Orphanet)

The output is a ranked TSV of candidate genes with per-variant evidence.

## Step 4 — slivar filter for rare + impactful

```bash
slivar expr \
    --vcf results/annotated/proband.vep.vcf.gz \
    --info "INFO.gnomADg_AF_popmax < 0.0005 && INFO.IMPACT == 'HIGH'" \
    --pass-only \
    -o results/slivar/rare_impactful.vcf.gz
```

This isolates rare, predicted-impactful variants regardless of phenotype match — the complement to Exomiser's phenotype-driven ranking.

## Step 5 — Reconcile and rank

```python
import pandas as pd

exomiser = pd.read_csv("results/exomiser/proband.variants.tsv", sep="\t")
slivar   = pd.read_csv("results/slivar/rare_impactful.tsv",  sep="\t")

# Intersection — phenotype-matched AND rare-impactful
merged = exomiser.merge(slivar, on=["chrom", "pos", "ref", "alt"], how="inner")
merged.sort_values(["exomiser_rank", "alphamissense", "spliceai"],
                   ascending=[True, False, False], inplace=True)

top5 = merged.head(5)
top5.to_csv("results/candidates.tsv", sep="\t", index=False)
```

## Step 6 — Look each candidate up

For each of the top 5 candidates, perform the manual reconciliation that every clinical genomics lab still does:

| Database | What you check |
|---|---|
| ClinVar (review status ≥ 2 stars) | Existing classifications, conflicting interpretations |
| OMIM | Mode of inheritance vs proband's phenotype |
| GeneReviews | Expert clinical context |
| HGMD (commercial) | Published reports |
| LOVD / DECIPHER / Matchmaker Exchange | Other patients with similar variant + phenotype |
| ClinGen VCEP | Gene-specific ACMG/AMP rule refinement |

Programmatic lookup helps but a clinical lab director will not sign off without human verification of the top hits.

## Step 7 — Draft ACMG/AMP classification

For each candidate, walk the [ACMG/AMP criteria](../genomics/interpretation.md) explicitly. The 2022 ClinGen SVI calibration (Pejaver et al.) sets evidence weights for AlphaMissense and other in-silico predictors. A worked draft template:

```markdown
# Candidate 1 — ZBTB24 c.617G>A p.Arg206Gln (GRCh38 chr6:109788000)

## Evidence

- **PM2_Supporting** — not present in gnomAD v4 (130k exomes)
- **PP3_Moderate** — AlphaMissense 0.95 (pathogenic class); REVEL 0.81; SpliceAI 0.02
- **PP4** — phenotype highly specific for *ZBTB24*-associated ICF2
  syndrome (HPO match score: hiPHIVE 0.92)
- **PS1** — same amino-acid change reported pathogenic in ClinVar
  (Variant ID 12345, 3-star review, two submitters)

## Combining

PM2_Supporting + PP3_Moderate + PP4 + PS1 → **Likely Pathogenic** (Bayesian framework)

## Inheritance

ZBTB24 disease is autosomal recessive. Proband is homozygous; both
parents are obligate carriers (verified). Consistent.

## Recommendation

Likely Pathogenic. Recommend confirmation by orthogonal method (Sanger)
before clinical reporting. Genetic counsellor to discuss with family.
```

The capstone bundle ships a Python helper that walks each candidate through this template:

```bash
make report
# writes results/report/draft_report.md
```

## Step 8 — Provenance manifest

```bash
make manifest
# writes results/manifest.json
```

```json
{
  "patient_id": "anon_proband_001",
  "pipeline": "nf-core/sarek",
  "pipeline_version": "3.4.2",
  "git_sha": "a1b2c3d",
  "container_digests": {
    "sarek": "sha256:...",
    "vep": "sha256:...",
    "exomiser": "sha256:..."
  },
  "reference": {"build": "GRCh38.p14", "sha256": "..."},
  "clinvar_release": "20240601",
  "gnomad_release": "v4.1",
  "alphamissense_release": "20231004",
  "spliceai_release": "1.3.1",
  "hpo_release": "2024-04-26",
  "inputs": {"proband_R1.fastq.gz": "sha256:...", "proband_R2.fastq.gz": "sha256:..."},
  "candidates": ["chr6:109788000:G:A", "chr12:121845231:C:T", ...],
  "started": "2026-06-16T05:00:00Z",
  "completed": "2026-06-16T13:20:00Z",
  "wall_time_seconds": 30000,
  "operator": "pndagiji",
  "host": "node-17.hpc.example.org"
}
```

A regulator (or your future self) can reproduce the entire analysis from this manifest.

## What this exercise actually tested

You should now be able to answer "yes" to all of:

- **Fundamentals** — could you explain why GRCh38 vs T2T-CHM13 changes the candidate list, and how 0-based BED interacts with 1-based VCF? ([Fundamentals → Reference genomes](../fundamentals/reference-genomes.md))
- **Genomics** — could you describe how DeepVariant's CNN differs from GATK's HMM, and when each is preferred? ([Genomics → Variant calling](../genomics/variant-calling.md))
- **AI/ML** — could you defend using AlphaMissense for PP3 evidence? Could you explain its known limits on non-European ancestries? ([AI/ML → Foundation models](../ai/foundation-models.md), [AI/ML → Evaluation pitfalls](../ai/evaluation.md))
- **Data engineering** — could you swap the executor from Slurm to AWS Batch in one config change? ([Data engineering → Workflows](../data-engineering/workflows.md))
- **Computing** — could you show the operator pinned every reference accession and container digest? ([Computing → Reproducibility](../computing/reproducibility.md))
- **Regulatory** — could you draft the human-subject consent + IRB language + the post-deployment monitoring plan if this pipeline went to production in a clinical lab? ([AI/ML → Regulatory](../ai/regulatory.md))

If any of those answers is "I'd need to look it up," loop back to that chapter. The capstone is the test, not the lesson.

## A note on the limits of this draft

This tutorial produces an analysis-ready, well-provenanced *draft* report. It is **not** a clinical report. Before any variant on this list reaches a patient:

1. Orthogonal confirmation of each candidate (Sanger sequencing or independent NGS run).
2. Review by a board-certified clinical lab director (in the US, ABMGG-certified).
3. Genetic-counsellor consultation with the family.
4. Lab's standard sign-off, including any CAP / CLIA-mandated review steps.

The handbook can teach you how to *produce* the right inputs. It cannot replace the people whose signatures the regulatory chain requires.

## References

[^exomiser]: Smedley D, Jacobsen JOB, Jäger M, et al. Next-generation diagnostics and disease-gene discovery with the Exomiser. *Nat Protoc.* 2015;10:2004-2015. [doi:10.1038/nprot.2015.124](https://doi.org/10.1038/nprot.2015.124)

1. **Richards S, Aziz N, Bale S, et al.** Standards and guidelines for the interpretation of sequence variants. *Genet Med.* 2015;17:405-424. [doi:10.1038/gim.2015.30](https://doi.org/10.1038/gim.2015.30)
2. **Tavtigian SV, Greenblatt MS, Harrison SM, et al.** Modeling the ACMG/AMP variant classification guidelines as a Bayesian classification framework. *Genet Med.* 2018;20:1054-1060. [doi:10.1038/gim.2017.210](https://doi.org/10.1038/gim.2017.210)
3. **Pejaver V, Byrne AB, Feng BJ, et al.** Calibration of computational tools for missense variant pathogenicity classification and ClinGen recommendations for PP3/BP4 criteria. *Am J Hum Genet*. 2022;109:2163-2177. [doi:10.1016/j.ajhg.2022.10.013](https://doi.org/10.1016/j.ajhg.2022.10.013)
4. **Cheng J, Novati G, Pan J, et al.** Accurate proteome-wide missense variant effect prediction with AlphaMissense. *Science*. 2023;381:eadg7492. [doi:10.1126/science.adg7492](https://doi.org/10.1126/science.adg7492)
5. **Köhler S, Gargano M, Matentzoglu N, et al.** The Human Phenotype Ontology in 2021. *Nucleic Acids Res.* 2021;49:D1207-D1217. [doi:10.1093/nar/gkaa1043](https://doi.org/10.1093/nar/gkaa1043)
6. **Hanssen F, Garcia MU, Folkersen L, et al.** nf-core/sarek: an updated workflow. *Bioinform Adv.* 2024;4:vbae059. [doi:10.1093/bioadv/vbae059](https://doi.org/10.1093/bioadv/vbae059)

## Where to next

Congratulations — you have processed a proband from raw FASTQ to a draft clinical report. From here:

- Review the [Reading paths](../paths/index.md) and pick another one — the second pass through unfamiliar chapters is where the real expertise builds.
- Read the [Landmark → Foundational papers](../landmark/papers.md) for the historical context.
- For PI-level reading, the [Multi-omics → Integration methods](../multi-omics/integration.md) is the natural extension beyond single-variant analysis.

Welcome to the field.
