# Classical ML on tabular omics

> When a Ridge regression on engineered features beats a transformer.

Omics cohorts are small relative to their feature dimension. A typical lab study has a few hundred subjects and tens of thousands of features per subject — gene expression for ~20,000 protein-coding genes, variant counts across ~3 billion genome positions, intensity for ~5,000 proteins, ~500 metabolites. For most cohort-level prediction questions, a properly regularised linear model or a gradient-boosted tree on engineered features will beat a deep network you cannot train.

## Where classical ML still wins

- **Predicting a scalar outcome** (age, body-mass index, drug response, polygenic-risk-score component) from a wide subject × feature matrix.
- **Sample size < ~10,000 subjects.** Below that, the bias-variance tradeoff favours simpler models and explicit feature selection.
- **Interpretability matters.** Coefficients on named genes are easy to discuss with biologists; SHAP values on tree models are auditable; CNN saliency maps are not.
- **You need fast iteration.** A scikit-learn pipeline trains in seconds; a 1D CNN on the same matrix takes hours and rarely wins.
- **The phenotype is mostly polygenic and additive.** Most complex-trait signal is captured by linear sums of small effects — exactly what a linear model represents.

## The feature universe

The standard omics outputs are already tabular. The classical-ML pipeline takes them directly.

| Source | Features | Typical dimension |
| --- | --- | --- |
| Variant tables (joint-called VCF → per-gene aggregates) | Count per gene, allele frequency, CADD / REVEL / AlphaMissense score | 20,000 genes × {count, AF, score} |
| Bulk gene expression (RNA-seq → log-CPM or `vst`) | Genes × samples normalised matrix | 20,000 genes per sample |
| Proteomics intensity (DIA-NN, MaxQuant) | Protein-group intensities, log-transformed | 5,000–10,000 proteins per sample |
| Metabolomics (LC-MS or NMR peak tables) | Metabolite peaks, log-transformed and imputed | 200–2,000 peaks per sample |
| PRS components | Per-locus weighted dosages, PCs for ancestry | ~10–10,000 SNPs + 10 PCs |
| Methylation (450K / EPIC array) | Beta values per CpG | 450,000–850,000 CpGs per sample |

Combine these into a wide subject × feature table indexed by `sample_id`. Carry metadata columns (`site`, `batch`, `library_kit`, `sex`, `age`, `ancestry`, `family_id`) alongside but never as predictors unless that is the question.

## A minimal scikit-learn pipeline

Predicting chronological age from bulk-RNA-seq with site-stratified cross-validation:

```python
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.feature_selection import SelectKBest, f_regression
from sklearn.linear_model import RidgeCV
from sklearn.model_selection import GroupKFold, cross_val_score
import pandas as pd

# Wide table: rows = samples, columns = genes + metadata
df = pd.read_csv("expression_vst.csv")
meta_cols = ["sample_id", "age", "site", "batch", "sex", "ancestry"]
X = df.drop(columns=meta_cols).values        # ~20,000 genes
y = df["age"].values
groups = df["site"].values                   # split by sequencing centre

pipe = Pipeline([
    ("scaler", StandardScaler()),
    ("select", SelectKBest(f_regression, k=500)),
    ("model", RidgeCV(alphas=[0.1, 1.0, 10.0, 100.0, 1000.0])),
])

scores = cross_val_score(
    pipe, X, y, groups=groups,
    cv=GroupKFold(n_splits=5),
    scoring="neg_mean_absolute_error",
)
print(f"MAE = {-scores.mean():.2f} +/- {scores.std():.2f} years")
```

Four things this snippet gets right that beginners often miss:

1. **`GroupKFold(groups=site)`** — never let samples from the same sequencing centre, the same family, or the same batch appear in train and test. Otherwise the model learns library prep, not biology.
2. **`SelectKBest` *inside* the pipeline** — feature selection on the full data leaks the test set. Selecting inside `cross_val_score` is honest; selecting once before is not.
3. **`StandardScaler` inside the pipeline** — same reason. Means and standard deviations must be computed on train folds only.
4. **`RidgeCV`** searches `alphas` per fold — regularisation strength is itself a hyperparameter, and the cohort is too small to pretend otherwise.

## Sample-size reality check

Rough rule:

- **~10:1 features-to-samples** for a stable linear model after feature selection.
- **~100:1** for a deep network trained from scratch on the same matrix.

A 300-sample cohort supports ~30 effective features, not 20,000. Either:

- **Aggregate.** Mean expression per pathway (Reactome / KEGG / Hallmark / MSigDB collapse); per-gene variant burden instead of per-position; per-class metabolite sum.
- **Use a sparse model.** `Lasso`, `ElasticNetCV`, or a tree ensemble that selects features intrinsically.
- **Use representation learning.** A VAE trained on a large public reference (TCGA, GTEx, HCA) gives you a 32-dim embedding per sample without peeking at the label. See [Deep learning for sequences](deep-learning.md) and [single-cell foundation models](foundation-models.md).

## Batch correction is a preprocessing step, not a feature

Site, sequencing run, library kit, and even reagent lot create variance that dwarfs biological signal in cohorts under a few hundred samples. Two go-to tools:

- **ComBat** (Johnson, Li, Rabinovic 2007[^combat]) — empirical-Bayes shrinkage of per-feature site effects. Standard for bulk expression, methylation, and proteomics. Use `pycombat`, `neuroCombat`, or `sva::ComBat` in R.
- **Harmony** (Korsunsky et al. 2019[^harmony]) — iterative soft k-means in the embedding space; default for single-cell. Operates on PCA scores, not raw counts.

Both should be fit on the *training fold only* inside cross-validation. Fitting ComBat on the whole cohort leaks the label distribution into the test set if biology is unevenly distributed across sites (and it usually is).

```python
from combat.pycombat import pycombat
from sklearn.base import BaseEstimator, TransformerMixin

class ComBatStep(BaseEstimator, TransformerMixin):
    def __init__(self): self.adj_ = None
    def fit(self, X, y=None, batch=None):
        self.batch_ = batch
        return self
    def transform(self, X):
        return pycombat(pd.DataFrame(X.T), self.batch_).T.values
```

Wire it into the pipeline before the scaler. The pattern generalises to Harmony, BBKNN, scVI integration (see [single-cell integration](../single-cell/index.md)), and any other batch correction.

## Gradient boosting on omics tables

When the relationship between features and outcome is non-linear (drug response, survival, multi-class subtype), gradient-boosted trees usually beat linear models — and almost always beat shallow MLPs — on tabular omics.

```python
import xgboost as xgb
from sklearn.model_selection import GroupKFold

dtrain_args = dict(
    objective="reg:squarederror",
    tree_method="hist",
    max_depth=6,
    learning_rate=0.05,
    n_estimators=2000,
    subsample=0.7,
    colsample_bytree=0.5,    # critical for high-dim omics
    reg_lambda=1.0,
    early_stopping_rounds=50,
)

cv = GroupKFold(n_splits=5)
for train_idx, test_idx in cv.split(X, y, groups=groups):
    model = xgb.XGBRegressor(**dtrain_args)
    model.fit(X[train_idx], y[train_idx],
              eval_set=[(X[test_idx], y[test_idx])], verbose=False)
```

`colsample_bytree=0.5` is not optional. With 20,000 features, the default of 1.0 makes each tree memorise noise. Subsampling features per tree is implicit regularisation tuned for the high-dimensional regime.

The XGBoost paper (Chen & Guestrin 2016[^xgb]) covers the algorithm and the engineering. LightGBM and CatBoost are interchangeable for most omics problems; pick whichever has the categorical handling you need.

## SHAP for honest interpretation

For tree models, SHAP (Lundberg & Lee 2017[^shap]) gives per-sample, per-feature attributions consistent with the trained model. Use it sparingly and report the *distribution* across samples, not the top-K bar chart from a single example:

```python
import shap
explainer = shap.TreeExplainer(model)
shap_values = explainer.shap_values(X)
shap.summary_plot(shap_values, X, feature_names=gene_names)
```

Two warnings:

- **SHAP is faithful to the model, not the biology.** If two genes are correlated and the model arbitrarily picks one, SHAP credits the picked one. Always check whether the top features make biological sense and whether collinear features cluster.
- **SHAP on linear models is just the standardised coefficients.** Don't dress it up.

## Common mistakes

- **Selecting features on the full dataset before cross-validation.** This is the single most common cause of irreproducible omics-ML papers. If your model claims 0.95 AUROC and you cannot reproduce it after re-doing feature selection inside CV, you found the bug.
- **`KFold` instead of `GroupKFold` on related samples.** Twins, siblings, tumour-normal pairs, longitudinal samples — any of these on both sides of a split inflates the score.
- **Ignoring ancestry.** A polygenic-risk-score model trained on a European cohort and tested on the same cohort looks excellent. The same model on an African cohort often performs near chance (Martin et al. 2019[^martin]). Stratify training data, stratify reporting, and disclose the limitation.
- **Forgetting the batch column.** "Site" in the metadata is not the same as "batch" — a single site can have multiple library-prep batches with different chemistries. Check `batch` and `library_kit` explicitly.
- **Reporting only AUROC on a 99%-negative class.** A model predicting "no pathogenic variant" can hit 0.99 accuracy by always saying no. Use AUPR, F1, and per-class recall — see [evaluation pitfalls](evaluation.md).
- **Forgetting to log-transform.** Expression, intensity, and metabolite counts are heavy-tailed. `log1p` or `vst` is the difference between a working Ridge model and a useless one.
- **Z-scoring before the train/test split.** Leakage. The scaler must be fit inside the pipeline, on training data only.

## When to graduate to deep learning

Move on from classical ML when:

- The input is **raw sequence** (DNA, RNA, protein) rather than aggregated counts — go to [Deep learning for sequences](deep-learning.md).
- The cohort is **> 10,000 samples** and labelled.
- You need **multi-modal integration** at the representation level — VAEs (scVI, MultiVI, totalVI) outperform feature-engineering for joint embedding. See [multi-omics integration](../multi-omics/index.md).
- The task is **structure prediction** (AlphaFold-2/3) or **generative design** (RFdiffusion) — entirely the deep-learning regime.

Until then: Ridge, ElasticNet, XGBoost, group-stratified CV, careful batch correction. It's not glamorous and it is what wins.

## References

[^combat]: Johnson WE, Li C, Rabinovic A. Adjusting batch effects in microarray expression data using empirical Bayes methods. *Biostatistics.* 2007;8(1):118-127. [doi:10.1093/biostatistics/kxj037](https://doi.org/10.1093/biostatistics/kxj037)
[^harmony]: Korsunsky I, Millard N, Fan J, et al. Fast, sensitive and accurate integration of single-cell data with Harmony. *Nat Methods.* 2019;16(12):1289-1296. [doi:10.1038/s41592-019-0619-0](https://doi.org/10.1038/s41592-019-0619-0)
[^xgb]: Chen T, Guestrin C. XGBoost: A Scalable Tree Boosting System. *KDD.* 2016:785-794. [doi:10.1145/2939672.2939785](https://doi.org/10.1145/2939672.2939785)
[^shap]: Lundberg SM, Lee S-I. A Unified Approach to Interpreting Model Predictions. *NeurIPS.* 2017;30. [arXiv:1705.07874](https://doi.org/10.48550/arXiv.1705.07874)
[^martin]: Martin AR, Kanai M, Kamatani Y, Okada Y, Neale BM, Daly MJ. Clinical use of current polygenic risk scores may exacerbate health disparities. *Nat Genet.* 2019;51(4):584-591. [doi:10.1038/s41588-019-0379-x](https://doi.org/10.1038/s41588-019-0379-x)

1. **Pedregosa F, Varoquaux G, Gramfort A, et al.** Scikit-learn: Machine Learning in Python. *JMLR.* 2011;12:2825-2830.
2. **Friedman J.** Greedy function approximation: a gradient boosting machine. *Ann Stat.* 2001;29(5):1189-1232. [doi:10.1214/aos/1013203451](https://doi.org/10.1214/aos/1013203451)
3. **Leek JT, Scharpf RB, Bravo HC, et al.** Tackling the widespread and critical impact of batch effects in high-throughput data. *Nat Rev Genet.* 2010;11(10):733-739. [doi:10.1038/nrg2825](https://doi.org/10.1038/nrg2825)

## Where to next

[Deep learning for sequences](deep-learning.md) — when the input is raw bases, codons, or amino acids and a 1D CNN or transformer is the right call.
