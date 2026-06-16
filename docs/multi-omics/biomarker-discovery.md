# Biomarker discovery

> The funnel from a high-dimensional discovery cohort to a clinically deployable assay. Most biomarkers do not make it. The reasons are mostly statistical, and mostly preventable.

A clinically useful biomarker is rare. The field publishes thousands of "novel biomarkers" each year; the FDA clears a handful. The gap between a list of differentially abundant features in a discovery cohort and an assay that survives prospective validation, regulatory clearance, and routine clinical use is enormous — and almost every step is governed by statistical decisions made early. This chapter walks the funnel from cohort design to clinical translation.

## The funnel

```mermaid
flowchart TB
    DISC["Discovery cohort<br/>100s-1000s patients<br/>1000s-millions of features"] --> FS["Feature selection<br/>(Lasso, RF, mRMR, Boruta, stability)"]
    FS --> NCV["Internal validation<br/>(nested CV)"]
    NCV --> EXT["External validation<br/>(independent cohort, ideally different site/platform)"]
    EXT --> ASSAY["Translation to clinical assay<br/>(ELISA, NanoString, targeted MS, RT-qPCR)"]
    ASSAY --> PROSP["Prospective study<br/>+ regulatory submission"]
    PROSP --> DEPLOY["Clinical deployment"]
    style DISC fill:#fff,stroke:#888
    style DEPLOY fill:#e0e0ff,stroke:#444
```

Roughly, the funnel from "publishable signature" to "clinical assay" loses an order of magnitude at each stage. Designing the discovery study with all downstream stages in mind is the difference between a useful biomarker and a paper.

## Discovery cohort design

The first opportunity to ruin a biomarker is at cohort assembly.

- **Case-control matching.** Cases and controls should be drawn from the same source population, matched (or adjusted) for age, sex, BMI, ethnicity, and any disease-relevant comorbidity. Unmatched case-control studies recover age signatures, not disease biomarkers.
- **Sample collection randomisation.** Cases and controls collected on different days, by different operators, or stored for different durations produce confounded preanalytical effects that masquerade as biology. Randomise collection order; alternate cases and controls in the queue.
- **Sample size by power calculation, not convenience.** For a target effect size $d$ at $\alpha = 0.05$ with feature-wise FDR control across $m$ tests, the per-group sample size is roughly $n \approx 2 (z_{1-\alpha/m} + z_{1-\beta})^2 / d^2$. For $m = 20{,}000$ and $d = 1$ SD, that's ~30 per group at 80% power per feature, with the practical caveat that real-world effect sizes for individual features in untargeted omics are far smaller.
- **Pre-register the analysis plan.** What's the primary outcome? Which features are the candidate set? What's the validation cohort? Lock the answers before unblinding.

The cohort design also has to consider **prevalence**. A biomarker that achieves AUC 0.9 in a 50/50 case-control study may yield a useless positive-predictive value in a 1% prevalence screening population — because at low prevalence even a 5% false-positive rate produces five times as many false positives as true positives. The Bayes math is unforgiving.

## Feature selection

Once the discovery cohort is in hand, the typical workflow extracts a small panel of features. Five methods dominate.

| Method | Idea | Strength | Weakness |
|---|---|---|---|
| **Lasso (L1 regression)** | Penalised regression drives most coefficients to zero | Fast, gives a signed model | Arbitrary picks among correlated features |
| **Stability selection**[^1] | Lasso over many bootstraps; keep features chosen > π₀ of resamples | Far more reproducible | Slower; needs to set π₀ honestly |
| **Random Forest variable importance** | Average impurity decrease per feature | Captures non-linear signal | Biased to high-cardinality features; correlated features split importance |
| **mRMR**[^2] | Maximum relevance, minimum redundancy | Diverse panel | Greedy, no global optimum |
| **Boruta**[^3] | RF-based; compare each feature to a shadow random copy | Probabilistic, controls Type I | Slow; conservative |

Stability selection (Meinshausen-Bühlmann, 2010) is arguably the most under-used. The procedure: run Lasso on many bootstraps with random feature subsamples, compute the **selection probability** $\hat\pi_k$ per feature, keep features with $\hat\pi_k > \pi_0$ (typically 0.6–0.8). The selected set has provable Type I control under mild assumptions, and is dramatically more reproducible than a single Lasso fit.

```python
from sklearn.linear_model import LassoCV
import numpy as np

n_bootstrap = 200
selected = np.zeros(X.shape[1])
rng = np.random.default_rng(42)

for _ in range(n_bootstrap):
    idx = rng.choice(len(X), size=len(X), replace=True)
    feat_idx = rng.choice(X.shape[1], size=int(0.8 * X.shape[1]), replace=False)
    Xb, yb = X[idx][:, feat_idx], y[idx]
    fit = LassoCV(cv=5, max_iter=10000).fit(Xb, yb)
    nonzero = feat_idx[fit.coef_ != 0]
    selected[nonzero] += 1

selection_prob = selected / n_bootstrap
stable_features = np.where(selection_prob > 0.7)[0]
```

## Internal validation — nested CV

The single most common biomarker mistake is **selecting features on the full dataset, then evaluating on cross-validation**. That leaks the test set into feature selection and inflates performance. The fix is **nested cross-validation**:

- **Outer loop** (e.g. 5-fold): split into outer-train / outer-test. The outer-test never touches feature selection or hyperparameter tuning.
- **Inner loop** (e.g. 5-fold inside the outer-train): select features and tune hyperparameters.
- **Refit on the full outer-train** with the inner-loop choices, predict the outer-test.
- **Average across outer folds.**

```python
from sklearn.model_selection import StratifiedKFold
from sklearn.feature_selection import SelectKBest, f_classif
from sklearn.linear_model import LogisticRegressionCV
from sklearn.pipeline import Pipeline
from sklearn.metrics import roc_auc_score
import numpy as np

outer = StratifiedKFold(n_splits=5, shuffle=True, random_state=42)
aucs = []

for train_idx, test_idx in outer.split(X, y):
    pipe = Pipeline([
        ("select", SelectKBest(f_classif, k=20)),
        ("model",  LogisticRegressionCV(cv=5, max_iter=2000)),
    ])
    pipe.fit(X[train_idx], y[train_idx])
    prob = pipe.predict_proba(X[test_idx])[:, 1]
    aucs.append(roc_auc_score(y[test_idx], prob))

print(np.mean(aucs), np.std(aucs))
```

The non-obvious point: feature selection is **inside the Pipeline**, so it happens on each outer-fold's training data only. A 20-feature SelectKBest fit on the full dataset would leak.

## External validation

Internal CV is necessary but not sufficient. External validation — *fresh patients, ideally a different site and platform* — is what separates a publishable signature from a deployable one. Three increasingly rigorous tiers:

| Tier | Replication cohort | What it tells you |
|---|---|---|
| **Geographic** | Same protocol, different hospital | Generalises across operators and equipment |
| **Temporal** | Same site, prospectively collected after lock | Generalises across time and case mix |
| **Platform** | Different assay / instrument | Generalises beyond the discovery technology |

A defensible biomarker paper reports all three when feasible. If you only have one, **report which** explicitly, and discuss the limitations.

The classifier transferred to the external cohort should be **frozen**. Re-tuning hyperparameters on the external cohort is data leakage with extra steps.

## Reporting standards

Three checklists matter.

- **REMARK**[^4] (Altman et al., 2012) — the original REporting recommendations for tumour MARKer prognostic studies. 20 items spanning patient population, specimen handling, assay description, statistical analysis, results, and discussion. Still relevant for any prognostic biomarker.
- **TRIPOD+AI**[^5] (Collins et al., 2024) — the modern reporting checklist for clinical-prediction models including ML methods. 27 items; covers training, evaluation, calibration, fairness, and external validation. Required by an increasing number of journals.
- **STARD-AI**[^6] (Sounderajah et al., 2021) — Standards for Reporting of Diagnostic Accuracy applied to AI. Focuses on diagnostic-accuracy studies (sensitivity, specificity, predictive values) rather than prognostic prediction.

If your study is *prognostic* (predicts an outcome), TRIPOD+AI. If *diagnostic* (classifies disease state), STARD-AI. For *tumour markers* specifically, REMARK. Fill in the checklist as a supplementary file; reviewers and regulators increasingly insist.

Cross-link: see [AI/ML → Regulatory & clinical deployment](../ai/regulatory.md) for the broader regulatory landscape.

## Translation to an assay

The discovery platform is rarely the deployment platform. Biomarkers found by untargeted shotgun proteomics, untargeted LC-MS metabolomics, or genome-wide RNA-seq need to be re-implemented as targeted, robust, regulatable assays.

| Discovery class | Deployment assay | Notes |
|---|---|---|
| **Protein (discovery MS)** | ELISA, multiplex Luminex, IHC (for tissue), targeted MS (MRM/PRM) | ELISA cheapest; targeted MS more specific |
| **Metabolite (untargeted LC-MS)** | Targeted LC-MS or LC-MS/MS with authentic standards + internal isotope labels | The reproducibility step the field needs more of |
| **mRNA panel / gene-signature** | NanoString nCounter, RT-qPCR, custom Affymetrix or Illumina panel | NanoString is the FDA-cleared workhorse (Oncotype DX, Prosigna) |
| **DNA methylation panel** | Targeted bisulfite + qPCR (MethyLight), MS-MLPA, custom methylation arrays | Cologuard precedent for stool methylation |
| **Variant panel** | Targeted next-gen sequencing, ddPCR | Liquid biopsy assays (Guardant, FoundationOne CDx) |
| **Methylation age (epigenetic clock)** | Targeted bisulfite-MS or custom array | DunedinPACE is being commercialised |

The translation step almost always loses signal. A 50-feature signature with AUC 0.91 on discovery RNA-seq may become a 12-feature NanoString panel with AUC 0.83 in deployment — because the assay floors detection of low-abundance transcripts, because batch effects differ, and because the targeted assay measures a different aspect of the same molecule. Plan for the loss; validate the deployable version, not the discovery version.

## Companion-diagnostic pathway

For biomarkers tied to therapeutic decisions (HER2 for trastuzumab, EGFR for cetuximab, BRCA1/2 for PARP inhibitors, MSI-H for pembrolizumab), the regulatory pathway is the **companion diagnostic (CDx)** route. In the US, this is co-developed with the FDA's Center for Devices and Radiological Health alongside the therapeutic. The typical sequence:

1. **Analytical validation.** Assay performance (accuracy, precision, reproducibility, limit of detection, interfering substances) characterised on contrived samples.
2. **Clinical validation.** The biomarker stratifies treatment response in the registrational trial; cut-points pre-specified.
3. **Bridging studies.** If the trial used a research-grade assay and the deployment uses a commercial one, a bridging study harmonises them.
4. **Concurrent approval.** The diagnostic is approved alongside the therapeutic.

For SaMD / AI-enabled diagnostics, see [AI/ML → Regulatory & clinical deployment](../ai/regulatory.md). The PCCP (Predetermined Change Control Plan) framework now lets some AI-enabled diagnostics iterate within a pre-cleared envelope.

## Why most biomarkers fail

A consolidated list, drawn from years of post-mortems on retracted or non-replicated signatures.

| Failure mode | What happens | Reference / example |
|---|---|---|
| **Overfitting** | Selection on full data, no external validation | Pepe et al. 2008[^7]; Ioannidis 2005 |
| **Confounded cohort** | Cases and controls collected differently | Many; "the freezer effect" |
| **Spectrum bias** | Discovery on extreme phenotypes, deployment on a clinical mix | Reduces effective sensitivity/specificity dramatically |
| **Platform shift** | Discovery on Affymetrix → deployment on RT-qPCR | Per-feature values not comparable |
| **Multiple-testing without correction** | Cherry-picked p-values | Tibshirani 2002 (NSC paper)[^8] discusses |
| **Insufficient prevalence at deployment** | High AUC, low PPV at screening prevalence | Bayes |
| **Drift after deployment** | Population characteristics shift; model performance decays | The reason for PCCP / monitoring |
| **Discovery scandal** | Outright data leakage or worse | Duke biomarker scandal (Potti et al., 2006; retracted 2011)[^9] |

The **Duke biomarker scandal** is the field's cautionary tale. Potti, Nevins and colleagues published several papers (2006–2008) claiming chemotherapy-response gene-expression signatures could direct treatment selection in lung and breast cancer. Trials were enrolled on the basis of these signatures. Independent reanalysis by Baggerly and Coombes (2009) revealed multiple data-management errors, off-by-one indexing in supplementary tables, and label switches. After protracted investigation the trials were halted, the papers retracted, and Potti left academic medicine. The lesson is durable: **publish raw data and analysis code**, **pre-register**, **invite adversarial replication**, and **let the validation cohort be untouched** by the discovery team.

EORTC and other clinical-trial consortia have estimated replication rates for published prognostic biomarkers at **5–20%** depending on disease area. The published signature is a hypothesis. Until external validation, it is nothing more.

## A defensible biomarker workflow

If you internalise nothing else from this chapter, build the discovery and validation as **two separate efforts with a frozen artefact between them**.

1. Pre-register a SAP (statistical analysis plan).
2. Assemble discovery cohort with case-control matching and randomised processing.
3. Pre-specify the held-out validation cohort, ideally collected independently.
4. Discover with stability selection or Boruta within nested CV.
5. **Lock the classifier.** Write it to a versioned artefact (model file + lockfile + container).
6. Apply the locked classifier to the validation cohort. Report the result, including failures.
7. Decide on translation: which targeted assay, what acceptance criteria for analytical validation.
8. Plan the prospective study against the locked assay, not the discovery signature.
9. If deploying clinically: TRIPOD+AI, STARD-AI, or REMARK checklist + model card + monitoring plan.

## Pitfalls

- **AUC alone.** Discrimination is not everything. Report calibration (Brier score, calibration plot) and decision-curve analysis as well. Pepe et al. 2008 catalogues the ROC pitfalls.
- **Univariate p-values guiding feature inclusion.** The multivariate model needs joint discovery; univariate filtering misses non-linear interactions and overweights correlated features.
- **External validation that is not really external.** Same group, same protocol, same site, different patients only — useful, but not external. Be honest about it.
- **Optimising the classifier on the validation cohort.** This is data leakage by another name.
- **Reporting only the headline AUC.** Stratify by subgroup (sex, age, race, comorbidity). The FDA increasingly requires it.
- **Forgetting analytical validation.** Even a perfect classifier is useless on top of an unreliable assay.
- **Skipping the cost-benefit analysis.** A biomarker that costs $2000 per test for a 1% sensitivity improvement is rarely deployable.
- **Survivor bias in the training cohort.** Banked samples from patients who survived long enough to be sampled is a common, subtle bias.
- **Sampling bias from referral pathways.** A tertiary-centre cohort over-represents severe disease; the biomarker may not generalise to primary care.

## References

1. **Meinshausen N, Bühlmann P.** Stability selection. *J R Stat Soc Ser B.* 2010;72(4):417-473. [doi:10.1111/j.1467-9868.2010.00740.x](https://doi.org/10.1111/j.1467-9868.2010.00740.x)
2. **Peng H, Long F, Ding C.** Feature selection based on mutual information criteria of max-dependency, max-relevance, and min-redundancy. *IEEE Trans Pattern Anal Mach Intell.* 2005;27(8):1226-1238. [doi:10.1109/TPAMI.2005.159](https://doi.org/10.1109/TPAMI.2005.159)
3. **Kursa MB, Rudnicki WR.** Feature selection with the Boruta package. *J Stat Softw.* 2010;36(11):1-13. [doi:10.18637/jss.v036.i11](https://doi.org/10.18637/jss.v036.i11)
4. **Altman DG, McShane LM, Sauerbrei W, Taube SE.** Reporting Recommendations for Tumor Marker Prognostic Studies (REMARK): explanation and elaboration. *PLoS Med.* 2012;9(5):e1001216. [doi:10.1371/journal.pmed.1001216](https://doi.org/10.1371/journal.pmed.1001216)
5. **Collins GS, Moons KGM, Dhiman P, et al.** TRIPOD+AI statement: updated guidance for reporting clinical prediction models that use regression or machine learning methods. *BMJ.* 2024;385:e078378. [doi:10.1136/bmj-2023-078378](https://doi.org/10.1136/bmj-2023-078378)
6. **Sounderajah V, Ashrafian H, Rose S, et al.** A quality assessment tool for artificial intelligence-centered diagnostic test accuracy studies: QUADAS-AI. *Nat Med.* 2021;27:1663-1665. [doi:10.1038/s41591-021-01517-0](https://doi.org/10.1038/s41591-021-01517-0)
7. **Pepe MS, Feng Z, Janes H, Bossuyt PM, Potter JD.** Pivotal evaluation of the accuracy of a biomarker used for classification or prediction: standards for study design. *J Natl Cancer Inst.* 2008;100(20):1432-1438. [doi:10.1093/jnci/djn326](https://doi.org/10.1093/jnci/djn326)
8. **Tibshirani R, Hastie T, Narasimhan B, Chu G.** Diagnosis of multiple cancer types by shrunken centroids of gene expression. *Proc Natl Acad Sci USA.* 2002;99(10):6567-6572. [doi:10.1073/pnas.082099299](https://doi.org/10.1073/pnas.082099299)
9. **Baggerly KA, Coombes KR.** Deriving chemosensitivity from cell lines: forensic bioinformatics and reproducible research in high-throughput biology. *Ann Appl Stat.* 2009;3(4):1309-1334. [doi:10.1214/09-AOAS291](https://doi.org/10.1214/09-AOAS291)
10. **Ioannidis JPA.** Why most published research findings are false. *PLoS Med.* 2005;2(8):e124. [doi:10.1371/journal.pmed.0020124](https://doi.org/10.1371/journal.pmed.0020124)
11. **McShane LM, Cavenagh MM, Lively TG, et al.** Criteria for the use of omics-based predictors in clinical trials: explanation and elaboration. *BMC Med.* 2013;11:220. [doi:10.1186/1741-7015-11-220](https://doi.org/10.1186/1741-7015-11-220)

## Where to next

That closes the Multi-omics section. From here, [AI/ML → Regulatory & clinical deployment](../ai/regulatory.md) covers the reporting standards and deployment frameworks at the same depth, and [Genomics → Cancer genomics](../genomics/cancer.md) shows the discovery-to-clinic funnel at work in the most-studied disease area.
