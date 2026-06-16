# Genomics

> Finding, annotating, and interpreting variation in DNA.

A *variant* is a difference in DNA compared with a reference genome. Some variants are harmless. Others increase disease risk or directly cause disease. This section covers how to find them, how to describe them, and how to decide what they mean.

## Chapters

- **[Variant calling](variant-calling.md)** — short-read germline calling with GATK / DeepVariant, somatic calling with Mutect2 / Strelka2, choosing a caller, the GVCF + joint-genotyping pattern for cohorts.
- **[Structural & copy-number variants](structural-variants.md)** — SVs (Manta, Delly, GRIDSS, long-read callers), CNVs (GATK gCNV, XHMM, exomeDepth), why short-read SV calling is hard.
- **[Variant annotation](annotation.md)** — VEP, snpEff, ANNOVAR, gnomAD allele frequencies, ClinVar, dbSNP, REVEL / SpliceAI / AlphaMissense pathogenicity scores.
- **[Variant interpretation (ACMG/AMP)](interpretation.md)** — the 28-criterion clinical framework, how to score evidence, where AI assists and where it must not, the ClinGen-curated process.
- **[GWAS & polygenic risk](gwas-prs.md)** — REGENIE, BOLT-LMM, SAIGE for case-control with related samples; PRS-CS, LDpred-2, PRS-CSx for polygenic scores; ancestry and portability.
- **[Cancer genomics](cancer.md)** — somatic vs germline, tumour-only vs tumour-normal pairs, mutational signatures, TMB / MSI / HRD, clinical reporting.
- **[Rare disease & clinical genomics](rare-disease.md)** — trio analysis, de novo calling, phenotype-driven prioritisation (Exomiser, LIRICAL), HPO terms, diagnostic pipelines.

## Five conceptual anchors

1. **Variants are deviations from a reference, not facts about a person.** The reference *itself* has variation — it is a haploid mosaic of multiple individuals. Whether a position counts as "variant" depends on which reference you align to. See [Reference genomes](../fundamentals/reference-genomes.md).
2. **A variant is not the same as its annotation.** The variant is a tuple `(chrom, pos, ref, alt)`. Everything else — gene, transcript, protein change, allele frequency, pathogenicity score — is a *prediction* layered on top.
3. **Germline ≠ somatic.** Germline variants are inherited and present in every cell. Somatic variants arise in a tissue (especially tumour) and are present in only a subset of cells. The callers, filtering, and clinical interpretation are different.
4. **Clinical interpretation is a process, not a number.** A variant is classified Pathogenic / Likely Pathogenic / Uncertain / Likely Benign / Benign by combining evidence categories (population frequency, computational predictions, functional studies, segregation, de novo, etc.) according to the [ACMG/AMP framework](interpretation.md). AI can score evidence; it does not by itself classify.
5. **The same variant can have multiple representations.** `chr1 100 A AT` and `chr1 99 . TA` describe the same insertion. Without normalisation (`bcftools norm -m -any`) you'll silently miss matches across databases.

Each chapter expands on one of these and is structured *Theory → Tooling → Practical recipe → Pitfalls → References*.
