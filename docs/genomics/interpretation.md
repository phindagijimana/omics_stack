# Variant interpretation (ACMG/AMP)

> Classification is a process, not a score. The framework that turns an annotated VCF into "Pathogenic / Likely Pathogenic / Uncertain / Likely Benign / Benign" — and the parts of that process that AI can and cannot help with.

A clinical lab reporting a variant cannot simply attach REVEL = 0.87 to a report. Classification is a deliberate, documented combination of evidence categories — population frequency, computational prediction, segregation, functional studies, in-trans data, *de novo* status, mode of inheritance — into a five-tier system. The reference framework, written by the American College of Medical Genetics and Genomics (ACMG) and the Association for Molecular Pathology (AMP) in 2015 by Richards et al.[^richards_2015], remains the global standard.

This chapter assumes you have an annotated VCF (see [Variant annotation](annotation.md)). The job here is to convert each candidate variant into a defended classification.

## The five tiers

| Tier | Plain meaning |
| --- | --- |
| **Pathogenic (P)** | Evidence is strong enough to report as the cause of disease. |
| **Likely Pathogenic (LP)** | High probability ( > 90% in the Tavtigian Bayesian framework) but not yet definitive. |
| **Uncertain Significance (VUS)** | Insufficient or conflicting evidence. The honest default for novel rare variants. |
| **Likely Benign (LB)** | High probability the variant is not the cause; > 90% benign. |
| **Benign (B)** | Evidence strong enough to definitively rule out. |

Crucially, "VUS" is not a soft "probably pathogenic". It is "we cannot say". Around 30-40% of rare-disease exomes end with the candidate as a VUS; reclassification over time as new evidence accumulates is part of the process.

## The 28 criteria

The ACMG/AMP framework lists 28 evidence codes, prefixed by *direction* (P = pathogenic, B = benign) and *weight* (VS = very strong, S = strong, M = moderate, P = supporting / supplementary).

### Pathogenic criteria

| Code | Weight | Evidence |
| --- | --- | --- |
| **PVS1** | Very Strong | Null variant (frameshift, nonsense, canonical splice, exon-spanning deletion) in a gene where loss-of-function (LoF) is a known disease mechanism |
| **PS1** | Strong | Same amino-acid change as a previously established pathogenic variant |
| **PS2** | Strong | *De novo* (paternity + maternity confirmed) in a patient with consistent phenotype |
| **PS3** | Strong | Well-established functional study showing damaging effect |
| **PS4** | Strong | Significantly higher prevalence in affected individuals vs controls |
| **PM1** | Moderate | Located in a mutational hot spot or critical functional domain |
| **PM2** | Moderate | Absent / extremely rare in population databases |
| **PM3** | Moderate | For recessive disease, detected in *trans* with a pathogenic variant |
| **PM4** | Moderate | Protein-length change due to in-frame indel / stop-loss in a non-repeat region |
| **PM5** | Moderate | Novel missense at the same residue as a known different pathogenic missense |
| **PM6** | Moderate | Assumed *de novo* without paternity / maternity confirmation |
| **PP1** | Supporting | Co-segregation with disease in multiple affected family members |
| **PP2** | Supporting | Missense in a gene with low rate of benign missense + missense as a known mechanism |
| **PP3** | Supporting | Multiple in-silico predictors support a deleterious effect |
| **PP4** | Supporting | Patient phenotype is highly specific for the gene |
| **PP5** | Supporting | Reputable source reports as pathogenic (deprecated by SVI; do not use) |

### Benign criteria

| Code | Weight | Evidence |
| --- | --- | --- |
| **BA1** | Stand-alone | Allele frequency >= 5% in any well-powered population subgroup |
| **BS1** | Strong | Allele frequency > expected for the disease |
| **BS2** | Strong | Observed homozygous (recessive disease) or hemizygous (X-linked) in healthy adults |
| **BS3** | Strong | Functional study shows no damaging effect |
| **BS4** | Strong | Lack of segregation in affected family members |
| **BP1** | Supporting | Missense in a gene where only LoF is known to cause disease |
| **BP2** | Supporting | Observed in trans with pathogenic variant for dominant disease, or in cis with pathogenic for any disease |
| **BP3** | Supporting | In-frame indel in a repetitive region |
| **BP4** | Supporting | Multiple in-silico predictors support a benign effect |
| **BP5** | Supporting | Variant found in case with alternate explanation |
| **BP6** | Supporting | Reputable source reports as benign (deprecated; do not use) |
| **BP7** | Supporting | Synonymous with no predicted splice impact and conservation low |

## Combining the criteria

The combining rules (the headline Table 5 in Richards 2015) state when a *combination* of triggered codes earns each tier. The shortest summary:

```mermaid
flowchart TD
    PVS["1 Very Strong"] --> P
    PS2["2 Strong"] --> P
    PS_PM["1 Strong + 3 Moderate"] --> P
    PS_PP["1 Strong + 2 Moderate + 2 Supporting"] --> P
    PVS_PM["1 VS + 1 Moderate"] --> LP
    PS_PM1["1 Strong + 1-2 Moderate"] --> LP
    PM3["3 Moderate"] --> LP
    PM_PP["2 Moderate + 2 Supporting"] --> LP
    BS["2 Strong"] --> B
    BA["BA1 alone"] --> B
    BS_BP["1 Strong + 1 Supporting"] --> LB
    P[Pathogenic]
    LP[Likely Pathogenic]
    LB[Likely Benign]
    B[Benign]
    style P fill:#fcc,stroke:#a00
    style LP fill:#fee,stroke:#a44
    style LB fill:#efe,stroke:#4a4
    style B fill:#cfc,stroke:#0a0
```

Conflicting pathogenic + benign evidence (or insufficient triggered codes) lands on VUS. This is intentional. The framework is designed to be conservative.

## The Bayesian reframing — Tavtigian 2018

Richards 2015 set the weights heuristically. Tavtigian et al.[^tavtigian_2018] showed the combining rules can be interpreted as a Bayesian classifier with a fixed prior probability of pathogenicity (~10%) and discrete odds for each evidence level:

- Supporting = 2.08x odds
- Moderate = 4.33x odds (Supporting^2)
- Strong = 18.7x odds (Supporting^4)
- Very Strong = 350x odds (Supporting^8)

A posterior probability >= 0.99 = Pathogenic; 0.90-0.99 = Likely Pathogenic; 0.10-0.90 = VUS; 0.01-0.10 = Likely Benign; <= 0.01 = Benign. The discrete combining rules of Richards 2015 fall out almost exactly from this Bayesian model when applied to the standard weights — so applying a Bayesian point-score is *equivalent* to applying the rules, not a separate framework.

The practical value of the Bayesian view is that it makes the model continuous: you can add a *fractional* PP3 (e.g. PP3_Moderate, granted by a strong AlphaMissense or REVEL score) and the math still works.

## The SVI Working Group refinements

The ACMG / AMP and ClinGen jointly formed the **Sequence Variant Interpretation Working Group (SVI)** to refine specific criteria as the field has learned more. The major published refinements:

| Criterion | Refinement | Reference |
| --- | --- | --- |
| **PVS1** | Decision tree for null-variant LoF assertion: NMD-predicted, removed exon impact, biological relevance | Abou Tayoun et al.[^abou_tayoun_2018] |
| **PP3 / BP4** | Calibrated thresholds for REVEL and other ensemble scores; multiple discrete strengths allowed | Pejaver et al.[^pejaver_2022] |
| **PM2** | Demoted to PM2_Supporting (rare variants too common to count as moderate alone) | SVI, 2020 |
| **PS3 / BS3** | Functional-evidence framework with assay-strength levels | Brnich et al.[^brnich_2020] |
| **PP1 / BS4** | Segregation odds tables; multiple supporting levels possible | Jarvik & Browning[^jarvik_2016] |
| **PP5 / BP6** | Deprecated; reputable-source assertions are *not* additional independent evidence | SVI, 2018 |

A 2025-era clinical lab follows the SVI-refined criteria, not the literal 2015 list. The PP3/BP4 refinement is particularly important — it sets the legitimate thresholds for using AI-derived pathogenicity scores (REVEL >= 0.773 = PP3_Moderate, AlphaMissense ranges for PP3_Strong, etc.) and prevents over-weighting computational evidence.

## ClinGen Variant Curation Expert Panels

For some genes the literature is large enough, and the variants are reviewed often enough, that ACMG/AMP rules have been *specified* for that gene by an expert panel. These are the **ClinGen Variant Curation Expert Panels (VCEPs)**[^clingen_vcep]. A VCEP-specified rule set takes precedence over the generic ACMG/AMP rules in the gene's scope.

Examples:

- **TP53 VCEP** — modifies PM1, PM5, and PP3 thresholds for cancer-predisposition context.
- **MYH7 VCEP** — adjusts criteria for hypertrophic cardiomyopathy.
- **PTEN VCEP**, **CDH1 VCEP**, **PALB2 VCEP**, **DICER1 VCEP**, and many more.

When a gene has a VCEP, use it. The ClinGen Evidence Repository[^clingen_repo] hosts the rule sets and curated classifications.

## Where AI assists, and where it must not

AI plays a defined, bounded role.

**Where AI assists, on specific criteria:**

- **PP3 / BP4** — computational predictors are exactly the evidence type the criterion was written for. REVEL, AlphaMissense, SpliceAI all map to PP3 / BP4 thresholds. Use the SVI-calibrated thresholds, not a tool's default cut-off.
- **PVS1** — null-variant impact prediction (NMD likelihood, removed-exon biological importance) can be partially automated; the AutoPVS1[^autopvs1] tool implements the Abou Tayoun decision tree.
- **PM1** — hotspot / critical-domain detection can be guided by language-model attention maps and 3D constraint scores.
- **PM5** — same-residue alternative pathogenic variant lookup is a database query, trivially automated.
- **Literature triage** — LLMs are useful for first-pass extraction of segregation data, functional study type, and case counts from publications. Always have a curator verify.

**Where AI must not be:**

- **The final classification itself.** No tool can integrate all evidence categories with the regulatory accountability that a clinical lab carries. Tools that emit "Pathogenic" labels from an annotated variant alone (some commercial frontends do this) are *suggesting* — not classifying.
- **Replacing functional evidence.** PS3 / BS3 require an experimental assay with a calibrated strength tier. A confident prediction is still PP3, not PS3.
- **Replacing segregation.** Pedigree data must come from the pedigree.

The ACMG itself published a 2023 position statement clarifying that variant classification remains a human-curator responsibility[^acmg_ai_2023].

## Worked example

Consider a novel missense variant `NM_000546.6:c.524G>A (p.Arg175His)` in TP53.

**Step 1 — Annotate.** It is a missense in exon 5 of TP53, in the DNA-binding domain. gnomAD popmax AF = 0 (zero observed alleles in 1.4M chromosomes). REVEL = 0.92. AlphaMissense = likely_pathogenic, score 0.95. SpliceAI delta = 0.02 (no splice impact). ClinVar entries: 8 submitters, 3 Pathogenic + 5 Likely Pathogenic, no conflicts (review status: criteria provided, multiple submitters, no conflicts — 2 stars).

**Step 2 — Triggered criteria.**

- **PS1** — same protein change as p.Arg175His, a documented pathogenic Li-Fraumeni variant (multiple Pathogenic ClinVar entries; functional studies established).
- **PM1** — TP53 DNA-binding domain (residues 102-292) is a documented hotspot.
- **PM2_Supporting** — absent in gnomAD population databases.
- **PP3_Strong** — REVEL 0.92 + AlphaMissense likely_pathogenic both exceed SVI thresholds; PP3 promoted to Strong under TP53 VCEP rules.

**Step 3 — Combining.** TP53 VCEP rules: 1 Strong (PS1) + 1 Strong (PP3_Strong) + 1 Moderate (PM1) + 1 Supporting (PM2_Supporting). This meets the combining criteria for **Pathogenic**.

**Step 4 — Report.** Classification: Pathogenic. Evidence: PS1, PM1, PM2_Supporting, PP3_Strong. Rule set: ClinGen TP53 VCEP v1.4.0. Mode of inheritance: autosomal dominant. Phenotype: Li-Fraumeni syndrome (OMIM 151623).

Note that this is one of the cleaner cases — same-residue prior + hotspot + absent + computational. A novel missense in a less-studied gene without a VCEP frequently ends with PM2_Supporting + PP3_Moderate alone, which combines to **VUS**.

## Classification platforms

| Tool | Notes |
| --- | --- |
| **VarSome**[^varsome] | Commercial; automated ACMG rule firing + literature aggregation; widely used as a first-pass review |
| **Franklin (Genoox)** | Commercial; clinical-grade UI; similar functionality |
| **InterVar**[^intervar] | Open-source ACMG rule implementation; older but cited |
| **CardioClassifier** | Specialist tool for cardiomyopathy genes (built around the ClinGen Inherited Cardiomyopathy VCEP) |
| **sherloc** (Invitae) | Commercial; published methodology; refined ACMG rules with empirical priors |

All of these *fire criteria*; none of them *make the final classification* with regulatory authority. They are tools for the curator, not replacements.

## Pitfalls

- **Trusting PP5 / BP6.** Both deprecated. A ClinVar entry is not independent supporting evidence; it might be the same paper you would cite directly.
- **Stacking multiple weak predictors as moderate.** PP3 is *multiple predictors agreeing*, not *one strong score plus four corollaries*. Use the SVI thresholds.
- **PM2 alone.** A rare variant in a rare-disease gene is suggestive but not classifying. PM2_Supporting + PP3 alone is VUS, not Likely Pathogenic.
- **Forgetting mode of inheritance.** PM3 (in-trans) is meaningless for a dominant disease. Always check the gene's MOI before firing recessive-specific criteria.
- **Ignoring the VCEP.** A generic-rule classification when a VCEP exists for the gene is technically defensible but professionally lazy. Use the VCEP rule set.
- **Re-classifying old variants without re-curation.** Variants reclassified upward (LB to VUS, VUS to LP) require patient re-contact policies. The lab needs a defined process before this happens.
- **Treating AlphaMissense's "ambiguous" as PP3-supporting.** It is not; the SVI calibration only assigns PP3 to scores within the "likely_pathogenic" range.

!!! warning "VUS is the honest answer"
    Roughly half of all novel rare missense variants ought to remain VUS under the framework as written. Pressure (from ordering clinicians, families, sales reps) to round VUS upward to LP without sufficient evidence is the single biggest threat to the integrity of clinical variant interpretation. Resist it; document the VUS; suggest follow-up (segregation, functional, RNA-seq); revisit periodically.

## References

[^richards_2015]: **Richards S, Aziz N, Bale S, et al.** Standards and guidelines for the interpretation of sequence variants: a joint consensus recommendation of the American College of Medical Genetics and Genomics and the Association for Molecular Pathology. *Genet Med.* 2015;17(5):405-424. [doi:10.1038/gim.2015.30](https://doi.org/10.1038/gim.2015.30)
[^tavtigian_2018]: **Tavtigian SV, Greenblatt MS, Harrison SM, et al.** Modeling the ACMG/AMP variant classification guidelines as a Bayesian classification framework. *Genet Med.* 2018;20(9):1054-1060. [doi:10.1038/gim.2017.210](https://doi.org/10.1038/gim.2017.210)
[^abou_tayoun_2018]: **Abou Tayoun AN, Pesaran T, DiStefano MT, et al.** Recommendations for interpreting the loss of function PVS1 ACMG/AMP variant criterion. *Hum Mutat.* 2018;39(11):1517-1524. [doi:10.1002/humu.23626](https://doi.org/10.1002/humu.23626)
[^pejaver_2022]: **Pejaver V, Byrne AB, Feng B-J, et al.** Calibration of computational tools for missense variant pathogenicity classification and ClinGen recommendations for PP3/BP4 criteria. *Am J Hum Genet.* 2022;109(12):2163-2177. [doi:10.1016/j.ajhg.2022.10.013](https://doi.org/10.1016/j.ajhg.2022.10.013)
[^brnich_2020]: **Brnich SE, Abou Tayoun AN, Couch FJ, et al.** Recommendations for application of the functional evidence PS3/BS3 criterion using the ACMG/AMP sequence variant interpretation framework. *Genome Med.* 2020;12:3. [doi:10.1186/s13073-019-0690-2](https://doi.org/10.1186/s13073-019-0690-2)
[^jarvik_2016]: **Jarvik GP, Browning BL.** Consideration of Cosegregation in the Pathogenicity Classification of Genomic Variants. *Am J Hum Genet.* 2016;98(6):1077-1081. [doi:10.1016/j.ajhg.2016.04.003](https://doi.org/10.1016/j.ajhg.2016.04.003)
[^clingen_vcep]: **Rivera-Muñoz EA, Milko LV, Harrison SM, et al.** ClinGen Variant Curation Expert Panel experiences and standardized processes for disease and gene-level specification of the ACMG/AMP guidelines. *Hum Mutat.* 2018;39(11):1614-1622. [doi:10.1002/humu.23645](https://doi.org/10.1002/humu.23645)
[^clingen_repo]: **Preston CG, Wright MW, Madhavrao R, et al.** ClinGen Variant Curation Interface: a variant classification platform for the application of evidence criteria from ACMG/AMP guidelines. *Genome Med.* 2022;14:6. [doi:10.1186/s13073-021-01004-8](https://doi.org/10.1186/s13073-021-01004-8)
[^autopvs1]: **Xiang J, Peng J, Baxter S, Peng Z.** AutoPVS1: An automatic classification tool for PVS1 interpretation of null variants. *Hum Mutat.* 2020;41(9):1488-1498. [doi:10.1002/humu.24051](https://doi.org/10.1002/humu.24051)
[^acmg_ai_2023]: **ACMG Board of Directors.** Artificial intelligence and machine learning in clinical genetics and genomic medicine: a points to consider statement of the American College of Medical Genetics and Genomics (ACMG). *Genet Med.* 2023;25(11):100866. [doi:10.1016/j.gim.2023.100866](https://doi.org/10.1016/j.gim.2023.100866)
[^varsome]: **Kopanos C, Tsiolkas V, Kouris A, et al.** VarSome: the human genomic variant search engine. *Bioinformatics.* 2019;35(11):1978-1980. [doi:10.1093/bioinformatics/bty897](https://doi.org/10.1093/bioinformatics/bty897)
[^intervar]: **Li Q, Wang K.** InterVar: clinical interpretation of genetic variants by the 2015 ACMG-AMP guidelines. *Am J Hum Genet.* 2017;100(2):267-280. [doi:10.1016/j.ajhg.2017.01.004](https://doi.org/10.1016/j.ajhg.2017.01.004)

## Where to next

[GWAS & polygenic risk](gwas-prs.md) — when the question is not "what does this one variant do" but "what does the entire genome predict for this trait".
