# Evaluation pitfalls

> The leakage paths, the calibration traps, and the reporting failures that turn a "0.95 AUROC" paper into an unreproducible result on an external cohort.

This is the most important chapter in the AI / ML section. Most published omics-ML results do not replicate on independent cohorts; almost all the failures cluster around the issues below.

## 1. Family and pedigree leakage

Siblings, parents and offspring, twins, and unrelated samples drawn from the same founder population share variants. A model trained on a sibling and tested on their brother is partly memorising shared genotype.

**Rules:**

- Split *by family*, not by individual. `GroupKFold(groups=family_id)` is the minimum.
- For population cohorts, also remove samples with KING kinship coefficient > 0.0884 (third-degree relatives) across the split.
- Document the kinship filter in the methods section. Almost no paper does this; this is part of why almost no paper replicates.

```python
from sklearn.model_selection import GroupKFold

cv = GroupKFold(n_splits=5)
for train_idx, test_idx in cv.split(X, y, groups=df["family_id"]):
    ...
```

## 2. Paralog and homolog leakage

Genes have paralogs. Proteins have homologs. Putting `CYP2D6` in train and its paralog `CYP2D7` in test is partial memorisation.

For protein-level tasks:

- Cluster sequences at 30% identity with CD-HIT or MMseqs2.
- Split *by cluster*, ensuring no two sequences within 30% identity cross the split.
- Report performance at multiple identity thresholds (90%, 50%, 30%) so reviewers can see the generalisation curve.

For gene-level tasks, use Ensembl / HGNC family tags and stratify the split on family.

## 3. Chromosomal leakage in sequence models

For sequence-based models — Basenji, Enformer, Borzoi, a custom 1D CNN — adjacent windows are nearly identical. Random per-window splitting puts a 1 kb window starting at position N in train and a window at N+100 in test.

**Rules:**

- Hold out **entire chromosomes** for validation and test. The Basenji convention: chr8, chr9 for held-out test.
- Make sure no training window overlaps a held-out chromosome.
- Document chromosome assignment for every output track.

Chromosomal hold-out is harsher than per-window split — typical performance drops by 5-15 points. The chromosomal number is the honest one.

## 4. Cell-type and donor leakage in scRNA references

Single-cell reference atlases (Human Cell Atlas, Tabula Sapiens) contain cells from many donors. Putting one donor's cells in train and another's in test sounds right but is not the harder test — putting a *cell type* unseen in train into test is.

Two failure modes:

- **Donor leakage.** A donor's cells appear in both splits — model memorises donor batch effects.
- **Cell-type leakage.** A cell type or state is over-represented in both splits because the atlas covers it densely. Performance on cell types under-represented in pre-training is much worse.

Defences:

- Split *by donor* for in-distribution tests.
- Hold out *entire cell types* for out-of-distribution tests (Boiarsky et al. 2023[^boiarsky]).
- Report per-cell-type accuracy and stratified per-donor accuracy. The summary numbers hide most of the failure.

## 5. Sample-level leakage in tumour data

A single tumour is often sampled at multiple regions, multiple time points, or multiple metastatic sites. Putting two regions of the same tumour into train and test is intra-tumour leakage:

- **Multi-region sampling.** TCGA, PCAWG, and many institutional cohorts contain multi-region pairs. Use the **patient ID**, not the **sample ID**, for grouping.
- **Longitudinal samples.** Tumour → relapse → second relapse from one patient must stay in the same split.
- **Matched normals.** A tumour and its matched normal share germline; treat them as the same patient.

## 6. Ancestry leakage and the GWAS portability problem

Polygenic-risk-score and other GWAS-derived models trained on European-ancestry cohorts perform near chance on African or East Asian cohorts (Martin et al. 2019[^martin]; Privé et al. 2022[^prive]). The signal is real on the training distribution and fails to transfer because:

- LD structures differ across populations.
- Effect-size estimates from European GWAS are biased by the European LD pattern.
- Rare-variant burdens differ markedly across continental ancestries.

Defences:

- **Stratify training cohorts** so each ancestry is represented at the population proportion of the deployment context.
- **Report per-ancestry performance** on the test set. A summary AUROC means nothing without it.
- **Use ancestry-aware PRS methods** (PRS-CSx, multi-population LD reference panels).
- **Be explicit about deployment scope.** Most omics models in clinical use today are explicitly indicated for European-ancestry populations because that is where they were trained. The model card and the regulatory submission must say so.

## 7. The gnomAD-train / ClinVar-test problem

A common but invisible leakage path in variant pathogenicity models:

- The **training set** uses gnomAD allele frequencies as a "benign" prior — common variants are labelled benign.
- The **test set** uses ClinVar curated calls, many of which **already used gnomAD AF** in the curator's review.

The model effectively learns "I am pathogenic if I am rare" — true on average, useless for the variants you actually need to triage. AlphaMissense's authors handled this explicitly; many follow-ons do not (Livesey & Marsh 2023[^livesey]).

Defences:

- Withhold ClinVar variants whose AF was an input to curation.
- Evaluate on **functional-assay benchmarks** (MAVE, ProteinGym, DMS data) where the label is independent of AF.
- Report performance separately on rare and common variants.

## 8. Cohort-effect drift

The training cohort was collected in 2018 on Illumina HiSeq 4000; the deployment cohort comes in 2026 on NovaSeq X with a different library kit. Library chemistry drifts; coverage depth distributions drift; the variant-caller pipeline updates; reference genome moves from GRCh37 to GRCh38 to T2T-CHM13. Each step shifts the distribution.

Defences:

- **Periodic re-validation** on freshly sequenced cohorts.
- **Drift monitoring.** PSI / KL on key features (coverage depth, GC content, per-chromosome read count) flags drift before the model fails.
- **PCCP plans** (see [regulatory](regulatory.md)) cover periodic retraining as part of the cleared submission.

## 9. Metrics — pick the right one and report it honestly

| Task | Metric | Caveat |
| --- | --- | --- |
| Binary pathogenicity | AUROC, AUPR, sensitivity at fixed specificity | AUROC misleads at 99% baseline; report AUPR |
| Multi-class subtype | Macro-F1, per-class accuracy | The minority class is exactly the interesting one |
| Continuous (age, expression) | MAE, R², per-decile residual | R² alone hides systematic bias |
| Segmentation (single-cell) | Adjusted Rand Index, per-cluster F1 | ARI rewards big clusters; report per-cluster |
| Sequence generation (proteins) | Designed-foldability rate, fitness assay | Sequence identity to natural is *not* a quality metric |

For class-imbalanced omics tasks the headline AUROC is almost always misleading. Always report:

- AUPR alongside AUROC.
- Sensitivity at a fixed, clinically relevant specificity (e.g. spec = 0.99).
- Per-AF-bin or per-class metrics.
- A confidence interval (bootstrap, 1000 resamples is fine).

The "AUROC = 0.92 but the AF baseline does the work" problem: a variant-pathogenicity model with input features that include AF can get 0.92 AUROC by predicting "rare = pathogenic" and "common = benign". Strip AF, retrain, re-evaluate. The honest number is what is left.

## 10. Calibration

A model that says 0.9 should be right 90% of the time. Two specific omics calibration failures:

- **Class-balanced training distorts calibration.** Always re-calibrate on a held-out split with the real prevalence.
- **Foundation-model embedding heads are typically over-confident.** Temperature scaling on the validation logits fixes 80% of it.

Report:

- A **reliability diagram** (predicted probability bin → observed frequency).
- **Brier score** as a one-number summary.
- **Expected Calibration Error (ECE)** with the bin count specified.

Calibration matters more for omics than for most domains because the downstream consumer (clinician, geneticist, biologist) reads "0.92" as "92% probability". If the model is uncalibrated, that reading is wrong and the decisions made on it are wrong.

## 11. The "tiny cohort, big claim" trap

`p < 0.05` on n = 30 means very little; a single small cohort analysed by 10 teams will yield 10 different conclusions. A 2-point AUROC improvement on a 50-subject test set is below the noise floor of bootstrap CI.

Defences:

- **Effect sizes**, not just p-values.
- **Bootstrap confidence intervals** on every reported metric.
- **Pre-registered analysis plans** when the cohort and the question allow it.
- **Power calculations** before the experiment. If you need n = 1000 to detect a 5-point improvement and you have n = 200, do not run the experiment expecting to detect it.

## 12. Replication on an external cohort is the gold standard

Internal cross-validation is a sanity check. The honest measure is performance on a cohort that the team never touched:

- **Different institution.** Different protocols, different patient mix.
- **Different sequencer / kit.** Real chemistry-drift test.
- **Different ancestry mix** when the model claims to generalise.
- **Different time period.** Future-proofing against drift.

For high-stakes models (variant interpretation, polygenic risk, drug response), no internal CV result should be reported without an external replication. The Gene Expression Bar Code paper (Zilliox & Irizarry 2007[^barcode]) and the breast-cancer-signature replication failures of the 2010s are the historical reminders of how routinely cohort-internal results vanish on external data.

## 13. Per-subgroup performance

Report performance stratified by:

- **Sex** (XX, XY, X0, XXY where the model is mosaic-aware).
- **Age band** (paediatric, adult, geriatric).
- **Ancestry** (continental at minimum; finer where the cohort allows).
- **Sequencing centre / vendor.**
- **Library kit / chemistry.**
- **Disease subtype** within the labelled outcome.

A single AUROC hides per-subgroup failure. A model that hits 0.92 overall but 0.65 on the subgroup that is half the deployment population is not a good model.

## Common reporting failures

- "We tuned hyperparameters on the test set." Phrased as "we picked the best epoch on the test set". Same problem. Use a held-out validation split for model selection; touch the test set once.
- "Our method is state-of-the-art." Compare against the same train / test split as the baseline. Re-run the baseline if its split differs.
- "We didn't see any failure cases." Yes you did; document three of them.
- "Our model is interpretable because here are some SHAP / attention maps." Quantify, do not gesture. See [classical ML](classical-ml.md) on SHAP cautions.
- "Performance generalises across sites." Show the per-site number; or admit it does not.

## A pre-publication checklist

- [ ] Subject- and family-level splits, with kinship filter documented.
- [ ] At least one held-out site / cohort for external replication.
- [ ] Per-subgroup metrics (sex, age band, ancestry, vendor, kit).
- [ ] Per-AF-bin (variants) or per-class (multi-class) breakdown.
- [ ] Calibration discussed: reliability diagram, Brier, ECE.
- [ ] Confidence intervals via bootstrap on every metric.
- [ ] Failure cases documented (≥ 3, with discussion of why).
- [ ] Code + container digest + lockfile pinned at the trained checkpoint.
- [ ] Documented why the model is *not* yet ready for clinical use (or the regulatory pathway if it is).

If all nine are true, you are already in the top decile of published omics-ML papers.

## References

[^boiarsky]: Boiarsky R, Singh N, Buendia A, et al. A deep dive into single-cell RNA sequencing foundation models. *bioRxiv.* 2023. [doi:10.1101/2023.10.19.563100](https://doi.org/10.1101/2023.10.19.563100)
[^martin]: Martin AR, Kanai M, Kamatani Y, Okada Y, Neale BM, Daly MJ. Clinical use of current polygenic risk scores may exacerbate health disparities. *Nat Genet.* 2019;51(4):584-591. [doi:10.1038/s41588-019-0379-x](https://doi.org/10.1038/s41588-019-0379-x)
[^prive]: Privé F, Aschard H, Carmi S, et al. Portability of 245 polygenic scores when derived from the UK Biobank and applied to 9 ancestry groups. *Am J Hum Genet.* 2022;109(1):12-23. [doi:10.1016/j.ajhg.2021.11.008](https://doi.org/10.1016/j.ajhg.2021.11.008)
[^livesey]: Livesey BJ, Marsh JA. Updated benchmarking of variant effect predictors using deep mutational scanning. *Mol Syst Biol.* 2023;19(8):e11474. [doi:10.15252/msb.202211474](https://doi.org/10.15252/msb.202211474)
[^barcode]: Zilliox MJ, Irizarry RA. A gene expression bar code for microarray data. *Nat Methods.* 2007;4(11):911-913. [doi:10.1038/nmeth1102](https://doi.org/10.1038/nmeth1102)

1. **Whalen S, Schreiber J, Noble WS, Pollard KS.** Navigating the pitfalls of applying machine learning in genomics. *Nat Rev Genet.* 2022;23:169-181. [doi:10.1038/s41576-021-00434-9](https://doi.org/10.1038/s41576-021-00434-9)
2. **Schaffter T, Buist DSM, Lee CI, et al.** Evaluation of combined artificial intelligence and radiologist assessment to interpret screening mammograms. *JAMA Netw Open.* 2020;3(3):e200265. [doi:10.1001/jamanetworkopen.2020.0265](https://doi.org/10.1001/jamanetworkopen.2020.0265)
3. **Justice AC, Covinsky KE, Berlin JA.** Assessing the generalizability of prognostic information. *Ann Intern Med.* 1999;130(6):515-524. [doi:10.7326/0003-4819-130-6-199903160-00016](https://doi.org/10.7326/0003-4819-130-6-199903160-00016)
4. **Varma S, Simon R.** Bias in error estimation when using cross-validation for model selection. *BMC Bioinformatics.* 2006;7:91. [doi:10.1186/1471-2105-7-91](https://doi.org/10.1186/1471-2105-7-91)
5. **Niu B, Fu L, Sun S, Li W.** Artificial and natural duplicates in pyrosequencing reads of metagenomic data. *BMC Bioinformatics.* 2010;11:187. [doi:10.1186/1471-2105-11-187](https://doi.org/10.1186/1471-2105-11-187)
6. **Guo C, Pleiss G, Sun Y, Weinberger KQ.** On Calibration of Modern Neural Networks. *ICML.* 2017. [arXiv:1706.04599](https://doi.org/10.48550/arXiv.1706.04599)

## Where to next

[Regulatory and clinical deployment](regulatory.md) — once you trust the evaluation, what does it take to make the model shippable in a clinical context?
