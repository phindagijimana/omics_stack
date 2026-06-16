# Regulatory, reporting, and clinical deployment

> What separates an interesting omics-ML paper from a deployable clinical-genomics product. SaMD, CAP/CLIA, IVDR, TRIPOD+AI, ACMG, ClinGen VCEPs, CPIC, model cards, FDA PCCP, and the documentation an audit will ask for.

This chapter assumes you have read [Evaluation pitfalls](evaluation.md). That covered *how to know your model is honest*. This one covers *how to make it shippable* in a domain where every laboratory step and every reported variant carries clinical weight.

## Software as a Medical Device (SaMD) — the global frame

The international regulatory frame for software that performs a clinical function on its own is **SaMD** (IMDRF definition). The decision rule: does the software produce information that *drives a clinical decision*?

- A variant classifier that outputs "pathogenic / VUS / benign" on a clinical report? **SaMD.**
- A polygenic-risk-score calculator that informs preventive care? **SaMD.**
- A research-only pipeline used for cohort discovery in a paper? **Not SaMD.**

The IMDRF risk framework crosses the **state of the patient** (critical → non-serious) with the **significance of the information** (treat/diagnose → drive clinical management → inform). The four resulting SaMD classes (I–IV) map roughly to:

| SaMD class | FDA risk | EU MDR / IVDR class | Examples |
| --- | --- | --- | --- |
| I | Class I | Class A / IVDR B | Patient-facing health info, no clinical action |
| II | Class II | Class B / IVDR B | Clinician-facing risk score, decision-support |
| III | Class II / III | Class C / IVDR C | Cancer-recurrence predictor; PRS used in screening |
| IV | Class III | Class D | Variant interpretation driving treatment decisions |

If you are building any model that touches a clinical genomics decision path, read the IMDRF SaMD documents and the FDA SaMD overview before you write the protocol.

## Clinical-genomics has its own additional layer

Beyond SaMD, clinical genomics is uniquely regulated because the *laboratory* that runs the test is itself regulated.

### United States — CAP/CLIA and the test-development path

- **CLIA** (Clinical Laboratory Improvement Amendments) governs any lab performing clinical testing. Labs must be CLIA-certified; a clinical genomics test is performed in a CLIA lab under a director with the right credentials.
- **CAP** (College of American Pathologists) accreditation is the de-facto standard. CAP's molecular pathology checklist covers validation, QC, reporting, and proficiency testing for NGS tests.
- **FDA** pathways for NGS-based tests:
  - **510(k)** — substantial equivalence to a predicate device. Many germline panels.
  - **De novo classification** — for novel low-to-moderate-risk devices without predicate.
  - **PMA** (premarket approval) — high-risk devices. PGx companion diagnostics often use this path.
  - **CDx (companion diagnostic)** — paired with a therapeutic; co-developed and co-approved.
  - **LDT** (laboratory-developed test) — historically under CLIA discretion; FDA's 2024 final rule (FDA-2023-N-2177) is phasing in FDA oversight. Status will keep evolving.

### European Union — IVDR

- **CE-IVD** marking was historically self-certified for most tests. **IVDR (EU 2017/746)** replaces this with a notified-body-reviewed conformity assessment for almost all clinical genomics tests.
- Classes A–D mirror SaMD risk; most clinical genomics tests are Class C or D.

### Other major jurisdictions

PMDA (Japan), Health Canada, TGA (Australia), NMPA (China) each maintain their own pathways. The IMDRF harmonisation has reduced but not removed the per-jurisdiction work.

## Variant interpretation governance

A pathogenic / VUS / benign call is a regulated output. The framework:

- **ACMG/AMP variant-classification guidelines** (Richards et al. 2015[^acmg]) — the rubric for assigning pathogenicity from criteria PS, PM, PP, BS, BP, BA1. SVI (Sequence Variant Interpretation) refines and updates them.
- **ClinGen Variant Curation Expert Panels (VCEPs)** — gene- or disease-specific groups that adapt ACMG criteria. Their interpretations are recognised as the gold standard by FDA in many submissions.
- **ClinVar** is the public-facing aggregation of curated calls; conflicting curations are flagged.
- **ACMG-conforming reporting** — your model's output must map to the ACMG categories if it is used in a clinical report. A "0.83" must translate to PP3 / BP4 strength under the calibrated framework (Pejaver et al. 2022[^pejaver]).

For ML-based variant predictors specifically:

- **PP3 / BP4 calibration**. Use the Pejaver et al. 2022 framework to calibrate any in-silico predictor's score to ACMG evidence strength (supporting, moderate, strong).
- **Transparent training data**. If the test set overlaps the training set (a real risk with ClinVar), the evidence weight degrades.
- **Versioned outputs**. The same variant scored by `v1.0` and `v2.1` of a predictor can change class. Report the model version on every output.

## Pharmacogenomics governance

PGx has its own clinical-implementation framework:

- **CPIC (Clinical Pharmacogenetics Implementation Consortium)** publishes peer-reviewed gene-drug guidelines (Relling & Klein 2011[^cpic]) — the reference for translating a metaboliser status into a prescribing recommendation.
- **PharmGKB** is the curated knowledge base behind CPIC.
- **DPWG** is the European-Dutch equivalent.

If your model outputs a metaboliser phenotype (e.g. CYP2D6 ultra-rapid / poor), the report must trace to a CPIC-level recommendation, not just a star-allele string.

## TRIPOD+AI — the reporting standard for clinical prediction models

**TRIPOD+AI** (Collins et al. 2024[^tripod]) is the modern reporting checklist for clinical prediction studies that use machine learning. 27 items grouped into:

- **Title + abstract** — declare it is an AI/ML model.
- **Source of data** — cohorts, time-frame, sites, eligibility.
- **Participants** — demographics, sample-size justification, ancestry breakdown.
- **Outcome** — definition and any blinding.
- **Predictors / inputs** — including pre-processing.
- **Missing data** — handling strategy.
- **Statistical analysis** — model class, hyperparameters, training procedure.
- **Risk groups** — calibration, decision-curve analysis.
- **Model performance** — discrimination, calibration, fairness, with CIs.
- **External validation** — different population, site, time period.
- **Open science** — code + protocol + model weights availability.

Every paper that publishes a clinical genomics prediction model should fill in the TRIPOD+AI checklist as a supplementary file. The 2024 update explicitly covers fairness across demographic subgroups and calibration as first-class reporting items.

## STARD-AI — for diagnostic-accuracy studies

**STARD-AI** (Sounderajah et al. 2021[^stard]) is the parallel checklist for diagnostic-accuracy studies — when the question is "does this test correctly call disease?" rather than "does this model predict an outcome?". For variant-pathogenicity classifiers and disease-risk classifiers, STARD-AI and TRIPOD+AI both apply; the omics field is harmonising on filing both.

CLAIM (Mongan et al. 2020[^claim]) is the imaging-flavoured complement. Its discipline transfers — most CLAIM items (data inventory, reproducibility, OOD performance, failure cases) read identically for omics.

## Model cards

A **model card** (Mitchell et al. 2019[^modelcard]) is a short, structured document — 1–3 pages — that ships with the model. Minimum sections for a clinical genomics model:

```markdown
# Model card -- variant_pathogenicity_classifier v2.1.0

## Intended use
- Primary: classify missense variants in 312 cancer-predisposition genes
  as pathogenic / VUS / benign, mapped to ACMG PP3 / BP4 evidence
  strength following Pejaver et al. 2022.
- NOT intended for: synonymous, intronic, splice-site, or copy-number
  variants. Not for de novo design assessment. Not standalone -- intended
  for use alongside ClinGen VCEP review.

## Training data
- 84,322 ClinVar-curated missense variants (P/LP and B/LB) as of 2024-09-30.
- gnomAD v4.1 allele frequencies as features; not as labels.
- ProteinGym DMS-confirmed effects as auxiliary training set.
- Demographic ancestry of source cohorts: 68% European, 12% African,
  11% East Asian, 9% other / mixed. See Section 5 limits.

## Evaluation
- Held-out test set: 12,041 ClinVar variants curated after the training cutoff.
- External replication: 3,212 variants from the BRCA Exchange.
- Metrics: AUPR 0.91 (95% CI 0.89-0.93); calibrated PP3 strength reached
  on 78% of P/LP test variants; calibration ECE = 0.04.

## Limitations
- Performance on African-ancestry-rich subset: AUPR 0.83 (vs 0.91 overall).
- Performance on splice-region variants degraded; excluded by intended-use.
- ClinVar curator review may have used in-silico predictor scores; some
  label leakage cannot be fully excluded.

## Regulatory status
- Research use only. Not FDA-cleared. CE-IVD pending.

## Versioning
- Model SHA: sha256:abc123...
- Container digest: ghcr.io/example/varclf@sha256:def456...
- Training data hash: 9f3a...
```

For omics models specifically, the model card plus the TRIPOD+AI / STARD-AI checklists together cover almost every documentation question an auditor will ask.

## FDA's Predetermined Change Control Plan (PCCP)

A traditional FDA clearance locks the model at submission time — changing a single weight requires a new submission. The **PCCP framework** (FDA final guidance, 2024[^pccp]) lets you pre-declare:

- The **types of changes** you anticipate (e.g. quarterly retraining on additional ClinVar curations).
- The **methods** for making those changes (data acceptance criteria, retraining protocol, validation).
- The **performance maintenance** — every iteration must hit cleared metrics or trigger a halt.

If your roadmap includes "retrain quarterly as new variants are curated", PCCP is how you get cleared once and iterate within the plan rather than re-submit every quarter. Most modern clinical genomics ML products that intend to retrain post-market need a PCCP.

## Genetic counsellor and clinical lab director sign-off

A clinical genomics report does not ship without a human in the loop. Standard practice:

- **Clinical lab director** (CLIA-required) signs the final report. The model output is *evidence*, not the report.
- **Board-certified genetic counsellor** translates the report for the ordering clinician and the patient.
- **Disease-specific variant scientist** reviews ambiguous calls; often a ClinGen VCEP member.

ML output that bypasses any of these roles is unfit for clinical use, regardless of regulatory clearance.

## Equity and the polygenic-score portability problem

Population genomic databases are skewed European (Sirugo et al. 2019[^sirugo]). Polygenic risk scores derived from European cohorts perform near chance on non-European populations (Martin et al. 2019; Privé et al. 2022). Beyond the science, this is a regulatory issue:

- The FDA increasingly asks for **performance equity** stratified by sex, age band, ancestry, and other relevant subgroups.
- The EU AI Act's high-risk-AI provisions require documented assessment of bias risks.
- The TRIPOD+AI 2024 update lists fairness as a required reporting item.

Practical defences:

- Report metrics stratified by ancestry on the test set, not aggregated.
- Run a fairness audit using a structured tool (Fairlearn, Aequitas).
- Use ancestry-aware methods (PRS-CSx, multi-population reference panels).
- Document the deployment scope: if your model is only validated for European-ancestry populations, the label must say so.

## What an auditor will actually ask

Practical questions you will get for a clinical genomics ML product:

1. **Training data inventory.** Every variant, every cohort, its consent, its de-identification status, its source registration.
2. **Train / validation / test split proof.** Family, paralog, chromosomal, donor, and ClinVar-curation-timestamp separations all documented.
3. **Model artefact + the exact code that produced it.** Git SHA, lockfile, container digest, container provenance attestation.
4. **Test-set performance with CIs**, per subgroup (sex, ancestry, age band, AF bin).
5. **Failure modes** — documented with worked examples.
6. **Model card** in the repository.
7. **Calibration evidence** — reliability diagram, ECE, Brier.
8. **Post-deployment monitoring plan.**
9. **Adverse-event capture procedure.**
10. **PCCP if iterative, plus rollback plan.**

A complete answer set is a multi-week documentation effort. Build the artefacts during development, not after.

## Post-deployment monitoring

Once a clinical genomics ML product is live, you need:

- **Drift detection** on the input distribution — coverage depth, GC content, per-gene coverage, per-batch quality metrics.
- **Performance monitoring** on a labelled feedback sample. For variant interpretation, this is the ClinGen VCEP feedback loop — every variant your model called "Pathogenic" that a VCEP later called "VUS" is a tracked event.
- **Adverse-event capture** — every clinically significant model error logged.
- **Periodic re-validation** on fresh externally curated cohorts.

For a clinical deployment, expect to spend at least as much engineering effort on monitoring as on initial training. Sculley et al. (2015[^sculley]) ("Hidden Technical Debt in ML Systems") is required reading.

## The minimal pre-deployment checklist for an omics ML product

- [ ] TRIPOD+AI or STARD-AI checklist completed (supplementary file).
- [ ] Model card committed in the repository.
- [ ] Training-data inventory with consent / de-identification status per source cohort.
- [ ] Code + container digest + lockfile pinned at the trained checkpoint.
- [ ] Subject-, family-, paralog-, chromosome-, and donor-level held-out evaluation.
- [ ] External-cohort replication.
- [ ] Per-subgroup performance (sex, age band, ancestry, vendor, kit).
- [ ] Per-AF-bin performance for variant classifiers.
- [ ] Calibration evidence (reliability diagram, Brier, ECE).
- [ ] PP3 / BP4 calibration if variant pathogenicity is the output.
- [ ] Failure cases documented (≥ 3, with discussion).
- [ ] Monitoring plan (drift, performance, adverse events).
- [ ] Regulatory pathway identified (SaMD class, FDA / EU IVDR / CAP-CLIA / LDT under FDA rule, research-only).
- [ ] CLIA lab director + ClinGen VCEP integration plan, if clinical.
- [ ] PCCP and rollback plan if the model retrains post-deployment.

If you can tick all 15, you are ready for a serious external regulatory review.

## References

[^acmg]: Richards S, Aziz N, Bale S, et al. Standards and guidelines for the interpretation of sequence variants: a joint consensus recommendation of the American College of Medical Genetics and Genomics and the Association for Molecular Pathology. *Genet Med.* 2015;17(5):405-424. [doi:10.1038/gim.2015.30](https://doi.org/10.1038/gim.2015.30)
[^pejaver]: Pejaver V, Byrne AB, Feng B-J, et al. Calibration of computational tools for missense variant pathogenicity classification and ClinGen recommendations for PP3/BP4 criteria. *Am J Hum Genet.* 2022;109(12):2163-2177. [doi:10.1016/j.ajhg.2022.10.013](https://doi.org/10.1016/j.ajhg.2022.10.013)
[^cpic]: Relling MV, Klein TE. CPIC: Clinical Pharmacogenetics Implementation Consortium of the Pharmacogenomics Research Network. *Clin Pharmacol Ther.* 2011;89(3):464-467. [doi:10.1038/clpt.2010.279](https://doi.org/10.1038/clpt.2010.279)
[^tripod]: Collins GS, Moons KGM, Dhiman P, et al. TRIPOD+AI statement: updated guidance for reporting clinical prediction models that use regression or machine learning methods. *BMJ.* 2024;385:e078378. [doi:10.1136/bmj-2023-078378](https://doi.org/10.1136/bmj-2023-078378)
[^stard]: Sounderajah V, Ashrafian H, Rose S, et al. A quality assessment tool for artificial intelligence-centered diagnostic test accuracy studies: QUADAS-AI. *Nat Med.* 2021;27:1663-1665. [doi:10.1038/s41591-021-01517-0](https://doi.org/10.1038/s41591-021-01517-0)
[^claim]: Mongan J, Moy L, Kahn CE. Checklist for Artificial Intelligence in Medical Imaging (CLAIM). *Radiol Artif Intell.* 2020;2(2):e200029. [doi:10.1148/ryai.2020200029](https://doi.org/10.1148/ryai.2020200029)
[^modelcard]: Mitchell M, Wu S, Zaldivar A, et al. Model cards for model reporting. *FAT\*.* 2019. [doi:10.1145/3287560.3287596](https://doi.org/10.1145/3287560.3287596)
[^pccp]: FDA. Marketing Submission Recommendations for a Predetermined Change Control Plan for Artificial Intelligence-Enabled Device Software Functions. Final guidance. 2024. [https://www.fda.gov/regulatory-information/search-fda-guidance-documents/marketing-submission-recommendations-predetermined-change-control-plan-artificial](https://www.fda.gov/regulatory-information/search-fda-guidance-documents/marketing-submission-recommendations-predetermined-change-control-plan-artificial)
[^sirugo]: Sirugo G, Williams SM, Tishkoff SA. The Missing Diversity in Human Genetic Studies. *Cell.* 2019;177(1):26-31. [doi:10.1016/j.cell.2019.02.048](https://doi.org/10.1016/j.cell.2019.02.048)
[^sculley]: Sculley D, Holt G, Golovin D, et al. Hidden technical debt in machine learning systems. *NeurIPS.* 2015. [pdf](https://papers.nips.cc/paper/2015/file/86df7dcfd896fcaf2674f757a2463eba-Paper.pdf)

1. **IMDRF.** Software as a Medical Device (SaMD): key definitions and risk categorisation framework. [https://www.imdrf.org/working-groups/software-medical-device-samd](https://www.imdrf.org/working-groups/software-medical-device-samd)
2. **Rehm HL, Berg JS, Brooks LD, et al.** ClinGen — the Clinical Genome Resource. *N Engl J Med.* 2015;372:2235-2242. [doi:10.1056/NEJMsr1406261](https://doi.org/10.1056/NEJMsr1406261)
3. **Landrum MJ, Lee JM, Benson M, et al.** ClinVar: improvements to accessing data. *Nucleic Acids Res.* 2020;48(D1):D835-D844. [doi:10.1093/nar/gkz972](https://doi.org/10.1093/nar/gkz972)
4. **Aronson SJ, Rehm HL.** Building the foundation for genomics in precision medicine. *Nature.* 2015;526(7573):336-342. [doi:10.1038/nature15816](https://doi.org/10.1038/nature15816)
5. **Vokinger KN, Feuerriegel S, Kesselheim AS.** Mitigating bias in machine learning for medicine. *Commun Med.* 2021;1:25. [doi:10.1038/s43856-021-00028-w](https://doi.org/10.1038/s43856-021-00028-w)
6. **Martin AR, Kanai M, Kamatani Y, et al.** Clinical use of current polygenic risk scores may exacerbate health disparities. *Nat Genet.* 2019;51(4):584-591. [doi:10.1038/s41588-019-0379-x](https://doi.org/10.1038/s41588-019-0379-x)

## Exercises

1. **Pick a published variant-pathogenicity ML paper.** Fill in TRIPOD+AI against it. Score each item present / missing. Where are the gaps?
2. **Write a model card for an in-house PRS calculator.** Use the template above; document the ancestry composition of the training cohort and the stratified performance.
3. **Design a PCCP for a quarterly-retrained ClinVar-driven variant classifier.** What changes do you pre-declare? What halt conditions trigger re-submission?

??? success "Solutions"
    1. Most published variant-pathogenicity models miss external replication, per-ancestry stratification, ClinVar-curation-leakage analysis, and PP3 / BP4 calibration. Itemise these.
    2. Cover: intended use, training data with ancestry breakdown, evaluation including per-ancestry metrics, limitations (portability), regulatory status. ~1 page.
    3. Pre-declare: training-data refresh from quarterly ClinVar releases; retraining protocol = held-out timestamped variants; halt if AUPR drops > 3 points on any cleared subgroup, ECE > 0.06, or PP3 / BP4 calibration drift triggers VCEP review.

## Where to next

That closes the AI / ML section. From here, see [Data engineering](../data-engineering/index.md) for the infrastructure side of getting an omics model into production, and [Multi-omics integration](../multi-omics/index.md) for the next layer of the methodology stack.
