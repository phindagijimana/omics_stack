# Integration methods

> How to combine genomics, transcriptomics, proteomics, metabolomics, epigenomics, and microbiomics into one analysis without losing the biology or the statistics.

You have four data matrices for 200 patients: genotypes, RNA-seq counts, DNA methylation, and a metabolite panel. Each matrix has different scales, different sparsity, different feature counts, and different noise structure. The question is whether the joint signal is greater than the sum of the parts, and what method exploits that. This is the **multi-omics integration problem**, and it has three operational paradigms, half a dozen workhorse tools, and a long list of things that go wrong.

## The three paradigms

```mermaid
flowchart TB
    subgraph EARLY["Early fusion: concatenate"]
        E1["X_RNA"] --> ECAT["[X_RNA | X_Prot | X_Meth | X_Met]"]
        E2["X_Prot"] --> ECAT
        E3["X_Meth"] --> ECAT
        E4["X_Met"] --> ECAT
        ECAT --> EMOD["One model<br/>(Lasso, RF, NN)"]
    end
    subgraph INT["Intermediate fusion: joint latent"]
        I1["X_RNA"] --> IZ["Shared latent Z<br/>(MOFA+, iCluster)"]
        I2["X_Prot"] --> IZ
        I3["X_Meth"] --> IZ
        I4["X_Met"] --> IZ
        IZ --> IMOD["Downstream model<br/>on Z"]
    end
    subgraph LATE["Late fusion: model per layer"]
        L1["X_RNA"] --> LM1["Model_RNA"]
        L2["X_Prot"] --> LM2["Model_Prot"]
        L3["X_Meth"] --> LM3["Model_Meth"]
        L4["X_Met"] --> LM4["Model_Met"]
        LM1 --> ENS["Ensemble / stack"]
        LM2 --> ENS
        LM3 --> ENS
        LM4 --> ENS
    end
    style EARLY fill:#f5f5f5,stroke:#999
    style INT fill:#e0e0ff,stroke:#444
    style LATE fill:#f5f5f5,stroke:#999
```

- **Early (data-level) fusion.** Concatenate the standardised matrices and feed a single model. Trivial to implement, requires care about feature scaling and sample size relative to total feature count.
- **Intermediate (model-level) fusion.** Learn a joint latent representation across modalities, then use that representation downstream. The richest paradigm; MOFA+, iCluster, DIABLO, totalVI live here.
- **Late (decision-level) fusion.** Train a model per modality, ensemble or stack the predictions. Works when modalities are weakly correlated and each carries independent signal.

No paradigm dominates the others. The right choice depends on (a) whether the modalities are paired at sample level, (b) whether you want unsupervised exploration vs supervised prediction, and (c) how many samples you have.

## Early fusion — concatenation

The honest baseline. Standardise each matrix to zero mean and unit variance per feature, concatenate column-wise, fit Lasso or Random Forest.

```python
import numpy as np, pandas as pd
from sklearn.preprocessing import StandardScaler
from sklearn.linear_model import LassoCV
from sklearn.model_selection import cross_val_score, KFold

X_rna  = pd.read_csv("rna.tsv",  sep="\t", index_col=0)   # samples x 20000
X_prot = pd.read_csv("prot.tsv", sep="\t", index_col=0)   # samples x 8000
X_meth = pd.read_csv("meth.tsv", sep="\t", index_col=0)   # samples x 450000
X_met  = pd.read_csv("met.tsv",  sep="\t", index_col=0)   # samples x 1500
y      = pd.read_csv("outcome.tsv", sep="\t", index_col=0).iloc[:, 0]

# Per-block standardisation
blocks = {"rna": X_rna, "prot": X_prot, "meth": X_meth, "met": X_met}
Xz = pd.concat({k: pd.DataFrame(StandardScaler().fit_transform(v),
                                index=v.index, columns=v.columns)
                for k, v in blocks.items()}, axis=1)

model  = LassoCV(cv=5, n_alphas=50, max_iter=10000)
scores = cross_val_score(model, Xz.values, y.values,
                         cv=KFold(5, shuffle=True, random_state=0),
                         scoring="neg_mean_squared_error")
```

Three things this baseline gets right that fancier methods often get wrong: standardisation is **per block** (so methylation's 450k features don't dominate), regularisation is cross-validated, and the entire pipeline is inside `cross_val_score` so feature standardisation does not leak.

The downsides are real. With 480k+ features and 200 samples you are in $p \gg n$ territory; the Lasso will pick arbitrary features within highly correlated blocks. Stability selection (run the model on bootstraps, keep features selected > 60% of the time) is the standard remedy.

## MOFA+ — sparse factor analysis

**Multi-Omics Factor Analysis** (MOFA+)[^1] is the intermediate-fusion workhorse for unsupervised analysis. It generalises probabilistic PCA across multiple data modalities with three properties that make it usable:

- **Sparsity priors** on the factor loadings (automatic relevance determination + spike-and-slab) drive most loadings to zero, so each factor is interpretable as "this factor is driven by these 15 genes and these 8 metabolites".
- **Modality-specific likelihoods** — Gaussian for normalised RNA-seq, Poisson for counts, Bernoulli for binary, gamma for positive concentrations.
- **Handles missing modalities** — a sample with no proteomics still contributes to factors that don't depend on proteomics.

Conceptually MOFA+ factorises each modality $m$ as

$$
X^{(m)} \approx Z \cdot W^{(m)} + \epsilon^{(m)}
$$

with **shared** factor matrix $Z$ (samples × K factors) and **modality-specific** loading matrix $W^{(m)}$.

A minimal `mofapy2` call:

```python
from mofapy2.run.entry_point import entry_point
ent = entry_point()
ent.set_data_options(scale_views = False)
ent.set_data_matrix(
    data=[X_rna.values.T, X_prot.values.T, X_meth.values.T, X_met.values.T],
    views_names=["RNA", "Protein", "Methylation", "Metabolite"],
    samples_names=[X_rna.index.tolist()] * 4,
    features_names=[X_rna.columns.tolist(),
                    X_prot.columns.tolist(),
                    X_meth.columns.tolist(),
                    X_met.columns.tolist()],
    likelihoods=["gaussian", "gaussian", "gaussian", "gaussian"],
)
ent.set_model_options(factors=15, spikeslab_weights=True, ard_factors=True)
ent.set_train_options(iter=1000, convergence_mode="medium", seed=42)
ent.build(); ent.run()
ent.save("mofa.hdf5")
```

After training, inspect the **variance explained per factor per view** — a factor that explains > 5% in three views is the integrated signal; a factor explaining 30% in one view and 0% elsewhere is just that view's first PC.

## iCluster and Similarity Network Fusion

Two older but still-used methods.

- **iCluster / iClusterBayes**[^2] (Shen 2009, Mo 2018) — joint latent-variable model designed for cancer subtype discovery from matched mRNA, copy number, and methylation. Slow on large datasets, but the original framework that put multi-omics subtyping on the map. See [Disease subtype discovery](subtype-discovery.md).
- **Similarity Network Fusion (SNF)**[^3] (Wang 2014) — build a patient-patient similarity network per modality, fuse them by iterative message-passing until they converge to a consensus network, cluster on the result. SNF does not give you factors or loadings (so it's less interpretable per feature), but it is robust and fast.

```r
library(SNFtool)
W_rna  <- affinityMatrix(dist2(X_rna,  X_rna),  K = 20, sigma = 0.5)
W_prot <- affinityMatrix(dist2(X_prot, X_prot), K = 20, sigma = 0.5)
W_meth <- affinityMatrix(dist2(X_meth, X_meth), K = 20, sigma = 0.5)
W <- SNF(list(W_rna, W_prot, W_meth), K = 20, t = 20)
clusters <- spectralClustering(W, K = 4)
```

## DIABLO / mixOmics

**DIABLO**[^4] (Singh 2019), part of the **mixOmics** R package, is the supervised counterpart to MOFA+ — sparse generalised canonical correlation analysis that finds components correlated across modalities *and* with the outcome. The right choice when you have a known class label (disease subtype, treatment response) and you want maximally discriminative integrated signatures.

```r
library(mixOmics)
data <- list(rna = X_rna, prot = X_prot, meth = X_meth, met = X_met)
Y    <- factor(metadata$disease_status)

# Design matrix specifies which blocks to correlate
design <- matrix(0.1, ncol = 4, nrow = 4,
                 dimnames = list(names(data), names(data)))
diag(design) <- 0

keepX <- list(rna  = c(50, 50), prot = c(20, 20),
              meth = c(50, 50), met  = c(10, 10))
fit <- block.splsda(X = data, Y = Y, ncomp = 2,
                    keepX = keepX, design = design)
```

DIABLO returns per-modality sparse signatures plus a multi-block error rate that lets you ask whether each modality adds discriminative power over the others.

## Single-cell integration

For matched single-cell modalities the right tools come from the scVI family.

- **totalVI**[^5] — joint generative model for paired scRNA-seq + CITE-seq (RNA + surface protein).
- **MultiVI** — joint scRNA + scATAC.
- **Cobolt / scMVP / MultiMAP** — alternative architectures with similar goals.

These are covered in depth in [Single-cell → Single-cell ATAC & multimodal](../single-cell/multiomics.md). The conceptual difference from bulk: each modality is observed *per cell*, so the factor model lives on a much larger (cells × features) matrix and has to handle dropouts, batch effects, and ambient RNA explicitly.

## JIVE and MFA — the linear-algebra options

For cohorts where you want fast unsupervised exploration without a probabilistic model:

- **JIVE**[^6] (Joint and Individual Variation Explained, Lock 2013) — SVD-based decomposition that splits variation into a shared component across all modalities, a per-modality individual component, and residual noise. Easy to interpret; no missingness handling.
- **MFA** (Multiple Factor Analysis, Escofier & Pagès 1994) — block-weighted PCA; each block is rescaled by its first eigenvalue, then concatenated and decomposed. Implemented in `FactoMineR::MFA`.

Both are useful as quick sanity checks before reaching for MOFA+.

## Graph-based and pathway-aware integration

When you want to integrate against a known biological structure:

- **PARADIGM**[^7] — probabilistic graphical model that integrates expression, copy number, and methylation against a curated pathway. Outputs per-patient inferred pathway activity. The TCGA Pan-Cancer Atlas used PARADIGM at scale.
- **ATHENA** — grammatical-evolution neural networks for omics + clinical interaction discovery; older but pioneering.
- **PaintOmics 4**, **OmicsAnalyst** — interactive web tools for pathway-aware multi-omics visualisation.

## Cross-modality prediction

When you have one modality and want to predict another:

- **BABEL**[^8] (Wu 2021) — encoder-decoder that translates scRNA → scATAC and back, useful for imputing the missing modality.
- **scGen** (Lotfollahi 2019) — VAE that learns perturbation responses and can transfer them to new cell types.
- **TotalVI imputation mode** — predict missing surface-protein measurements from RNA alone.

The honest framing: cross-modality prediction *imputes a plausible value*, not the truth. It is useful for visualisation and for joint-embedding QC, dangerous for downstream statistical claims unless the imputed values are explicitly modelled with uncertainty.

## Heterogeneous fusion — text plus omics

A 2023–2026 development: **multimodal foundation models** that fuse omics features with text and clinical narrative.

- **BioMedLM / PubMedBERT** — language models pre-trained on biomedical text, used to embed clinical notes alongside omics features.
- **Med-PaLM 2, GPT-4o medical, Claude with biomedical fine-tuning** — used in retrieval-augmented pipelines that combine a patient's omics summary with literature context.
- **Geneformer, scGPT, Universal Cell Embedding** — single-cell foundation models that produce reusable embeddings for downstream tasks; see [AI/ML → Foundation models](../ai/foundation-models.md).

For now, text + omics fusion is most useful for **case-summary generation** and **hypothesis prioritisation**, not direct clinical decision-making. Treat outputs as research aids, validated by domain experts.

## When to pick each

| Method | Modalities | Paired? | Supervised? | Sample scale | Interpretability | Strength |
|---|---|---|---|---|---|---|
| **Concatenation + Lasso/RF** | Any | Yes | Yes | Any | Per-feature | Honest baseline |
| **MOFA+** | 2–10 | Yes (mostly) | No | 100–10⁴ | Per-factor, per-feature | Unsupervised discovery, missing modalities |
| **iClusterBayes** | 2–5 | Yes | No | < 1000 | Per-cluster | Cancer subtype precedent |
| **SNF** | 2–6 | Yes | No | 100–10⁴ | Patient network | Robust, fast |
| **DIABLO** | 2–6 | Yes | Yes | 100–1000 | Sparse per-modality | Supervised, discriminative |
| **totalVI / MultiVI** | 2–3 | Yes (cells) | No | 10⁴–10⁶ cells | Cell embeddings | Single-cell, paired |
| **JIVE** | 2–6 | Yes | No | 100–10⁴ | Shared vs individual components | Fast EDA |
| **PARADIGM** | 2–5 | Yes | No | 100–10⁴ | Per-pathway | Pathway-aware |
| **BABEL / scGen** | 2 | Cell-level | Cross-modality | 10⁴–10⁶ cells | Predictions only | Imputation |

A practical rule: **start with concatenation + Lasso as your baseline**, then try **MOFA+ for unsupervised structure** and **DIABLO if you have a clinical outcome**. Anything more elaborate needs justification against those three.

## Common pitfalls

- **Feature-count imbalance.** A 900k methylation matrix and a 100-feature metabolite panel cannot be naively concatenated; per-block standardisation or block-weighted methods (MFA, MOFA+) are essential.
- **Sample-level non-pairing pretending to be paired.** If only 80 of 200 samples have all four modalities, drop the others or use a method that handles missing modalities (MOFA+).
- **Batch effects across modalities.** Each modality has its own batches. Correct *within* each modality before joint analysis; do not let a methylation batch correlate with a proteomics batch in the integrated factors.
- **Reading factor loadings as causal.** A MOFA+ factor with high loadings on five RNA features and three metabolites is a *correlated set*, not a pathway.
- **Late fusion without calibration.** A late-fusion ensemble that averages probabilities from poorly-calibrated per-modality models produces poorly-calibrated outputs. Calibrate each base model on a held-out fold.
- **Reporting only the joint AUC, not the modality-wise AUCs.** Reviewers want to know which modality the predictive power came from. Report ablation tables.
- **Validation across cohorts using different platforms.** A signature trained on RNA-seq + Affymetrix methylation rarely transfers to a cohort with microarray RNA + EPIC v2. Validate on like-for-like or build platform-robust signatures (e.g. gene-set scores rather than per-feature).

## References

1. **Argelaguet R, Arnol D, Bredikhin D, et al.** MOFA+: a statistical framework for comprehensive integration of multi-modal single-cell data. *Genome Biol.* 2020;21:111. [doi:10.1186/s13059-020-02015-1](https://doi.org/10.1186/s13059-020-02015-1)
2. **Shen R, Olshen AB, Ladanyi M.** Integrative clustering of multiple genomic data types using a joint latent variable model. *Bioinformatics.* 2009;25(22):2906-2912. [doi:10.1093/bioinformatics/btp543](https://doi.org/10.1093/bioinformatics/btp543)
3. **Wang B, Mezlini AM, Demir F, et al.** Similarity network fusion for aggregating data types on a genomic scale. *Nat Methods.* 2014;11:333-337. [doi:10.1038/nmeth.2810](https://doi.org/10.1038/nmeth.2810)
4. **Singh A, Shannon CP, Gautier B, et al.** DIABLO: an integrative approach for identifying key molecular drivers from multi-omics assays. *Bioinformatics.* 2019;35(17):3055-3062. [doi:10.1093/bioinformatics/bty1054](https://doi.org/10.1093/bioinformatics/bty1054)
5. **Gayoso A, Steier Z, Lopez R, et al.** Joint probabilistic modeling of single-cell multi-omic data with totalVI. *Nat Methods.* 2021;18:272-282. [doi:10.1038/s41592-020-01050-x](https://doi.org/10.1038/s41592-020-01050-x)
6. **Lock EF, Hoadley KA, Marron JS, Nobel AB.** Joint and Individual Variation Explained (JIVE) for integrated analysis of multiple data types. *Ann Appl Stat.* 2013;7(1):523-542. [doi:10.1214/12-AOAS597](https://doi.org/10.1214/12-AOAS597)
7. **Vaske CJ, Benz SC, Sanborn JZ, et al.** Inference of patient-specific pathway activities from multi-dimensional cancer genomics data using PARADIGM. *Bioinformatics.* 2010;26(12):i237-i245. [doi:10.1093/bioinformatics/btq182](https://doi.org/10.1093/bioinformatics/btq182)
8. **Wu KE, Yost KE, Chang HY, Zou J.** BABEL enables cross-modality translation between multiomic profiles at single-cell resolution. *Proc Natl Acad Sci USA.* 2021;118(15):e2023070118. [doi:10.1073/pnas.2023070118](https://doi.org/10.1073/pnas.2023070118)
9. **Cantini L, Zakeri P, Hernandez C, et al.** Benchmarking joint multi-omics dimensionality reduction approaches for the study of cancer. *Nat Commun.* 2021;12:124. [doi:10.1038/s41467-020-20430-7](https://doi.org/10.1038/s41467-020-20430-7)
10. **Picard M, Scott-Boyer MP, Bodein A, Périn O, Droit A.** Integration strategies of multi-omics data for machine learning analysis. *Comput Struct Biotechnol J.* 2021;19:3735-3746. [doi:10.1016/j.csbj.2021.06.030](https://doi.org/10.1016/j.csbj.2021.06.030)

## Where to next

[Disease subtype discovery](subtype-discovery.md) — the canonical use case for unsupervised multi-omics integration.
