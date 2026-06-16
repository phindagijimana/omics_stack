# Disease subtype discovery

> Carve a disease into molecular subtypes that look biologically distinct, behave clinically distinctly, and replicate in an independent cohort. Half the published subtypes do not.

A disease defined by a single label — "breast cancer", "ulcerative colitis", "Alzheimer's disease" — is almost always molecularly heterogeneous. Subtype discovery asks whether unsupervised analysis of one or more omics layers carves the patient population into biologically coherent clusters that predict outcome or treatment response. The methods are well-developed; the **validation discipline** is where most studies fail.

## The classical framing

```mermaid
flowchart LR
    DATA["Patient × feature matrix<br/>(RNA, methylation, CNV, ...)"] --> CLUST["Unsupervised clustering<br/>(k-means, hierarchical, NMF, ...)"]
    CLUST --> STAB["Stability assessment<br/>(consensus, bootstrap)"]
    STAB --> K["Pick K"]
    K --> BIO["Biological characterisation<br/>(pathway enrichment, marker genes)"]
    K --> CLIN["Clinical characterisation<br/>(survival, treatment response)"]
    BIO --> REP["Replication in<br/>independent cohort"]
    CLIN --> REP
    style DATA fill:#fff,stroke:#888
    style REP fill:#e0e0ff,stroke:#444
```

Steps 1–3 every group does. Step 6 is where the field's reproducibility crisis lives — most published subtypes never replicate. A defensible subtype paper allocates as much effort to step 6 as to steps 1–5 combined.

## Consensus clustering — the workhorse

The original framework is **consensus clustering** (Monti 2003)[^1], implemented in `ConsensusClusterPlus`[^2]. The idea is straightforward:

1. Resample the dataset (e.g. 80% of samples, 80% of features) $B$ times.
2. Cluster each resample at $K = 2, 3, \dots, K_{\max}$.
3. Build a per-$K$ **consensus matrix** $M_K$ where $M_K[i, j]$ is the fraction of resamples in which samples $i$ and $j$ co-clustered.
4. Pick $K$ where $M_K$ is closest to a block-diagonal binary matrix — quantified by the *cumulative distribution function* of consensus values or the **proportion of ambiguous clustering (PAC)** score.

A minimal call in R:

```r
library(ConsensusClusterPlus)
results <- ConsensusClusterPlus(
  d         = t(expr),                # features x samples
  maxK      = 8,
  reps      = 1000,
  pItem     = 0.8,                    # subsample 80% of samples
  pFeature  = 0.8,                    # subsample 80% of features
  clusterAlg= "hc",                   # or "pam", "km"
  distance  = "pearson",
  seed      = 42,
  plot      = "pdf",
  title     = "consensus"
)
# PAC scores guide K selection
pac <- sapply(2:8, function(k) {
  cdf <- ecdf(results[[k]]$consensusMatrix[lower.tri(results[[k]]$consensusMatrix)])
  cdf(0.9) - cdf(0.1)
})
```

The lowest PAC corresponds to the most stable $K$. In practice, several $K$ values are often nearly tied; **picking K is a judgement call, not a calculation**, and should be explicitly discussed.

## NMF for cancer subtypes

**Non-negative matrix factorisation** (NMF) decomposes a non-negative matrix $X \approx W H$ with $W, H \geq 0$. Applied to expression data, the rows of $H$ are subtype "signatures" and the columns of $W$ are patient memberships across subtypes. NMF has two properties that make it popular in cancer genomics:

- **Parts-based decomposition** — components are interpretable as additive gene programs, not subtractive principal directions.
- **Soft assignment** — a patient can have non-zero loading on multiple subtypes, capturing the reality that tumours are mixtures.

Tools: **Brunet's NMF** (the original); **NNLM** and **RcppML** for fast factorisations; **SignatureAnalyzer** for the Bayesian variant used in the TCGA Pan-Cancer Atlas mutational signature analyses (Alexandrov et al., 2013).

```python
from sklearn.decomposition import NMF
nmf = NMF(n_components=4, init="nndsvd", random_state=42, max_iter=2000)
W = nmf.fit_transform(expr.values)    # samples x K
H = nmf.components_                    # K x genes
# Hard assignment: argmax over K
subtypes = W.argmax(axis=1)
```

## Joint subtypes from multi-omics — iClusterBayes

When you have matched RNA + CNV + methylation (and sometimes more), the natural extension is to find subtypes that respect *all* modalities. **iClusterBayes**[^3] (Mo 2018) is the Bayesian latent-variable framework that replaced the original iCluster:

- Each modality contributes via its own likelihood (Gaussian for expression, Bernoulli for binary mutation, multinomial for categorical).
- Shared latent variables $Z$ are tied across modalities.
- Variable selection through spike-and-slab priors identifies which features in each modality drive each subtype.

iClusterBayes has been the de facto multi-omics subtyping method in TCGA and CPTAC. Slow on large datasets (hours to days on a single cohort), but produces well-characterised subtypes.

Alternative joint-subtyping frameworks:

- **MOFA+ + downstream clustering** — extract MOFA factors, cluster on those. See [Integration methods](integration.md).
- **SNF + spectral clustering** — Similarity Network Fusion, fast, robust.
- **PINSPlus** — perturbation-clustering on multi-modality data.
- **NEMO** — neighbourhood-based multi-omics clustering.

A 2021 benchmark (Cantini et al.)[^4] compared nine of these on TCGA data and concluded that no single method dominates; **the choice of K matters more than the choice of method**, and ensembling several methods improves stability.

## The TCGA Pan-Cancer Atlas

The TCGA Pan-Cancer Atlas[^5] is the reference dataset and the reference precedent. Over 11,000 tumours across 33 cancer types, with matched DNA, RNA, methylation, copy number, and clinical data, were jointly analysed to define **integrated subtypes** that often cross histological boundaries:

- **Squamous-like cluster** spanning HNSCC, LUSC, BLCA — shares TP53 mutations, SOX2 amplification, immune infiltration patterns.
- **Pan-gastrointestinal cluster** spanning STAD, COAD, ESCA — driven by chromosomal instability or microsatellite instability.
- **Endocrine cluster** spanning THCA and adrenal tumours.

The lesson: organ-of-origin labels are useful clinically but obscure shared molecular biology. Multi-omics subtypes that ignore tissue can produce therapeutically relevant groupings — and the TCGA framework is the template every disease-area atlas now follows.

## METABRIC and IntClust

For breast cancer specifically, the **METABRIC** study (Curtis et al. 2012)[^6] performed copy-number + expression integration on 2000 tumours and defined the **10-cluster IntClust system**. Each IntClust has distinctive copy-number drivers (IntClust 1 — 17q23 amplification; IntClust 2 — 11q13/14 amplification; IntClust 5 — HER2 amplification) and distinct survival curves. IntClust is one of the few multi-omics subtype systems that has held up across multiple independent cohorts, and it explicitly outperforms the older intrinsic-subtype (PAM50) classification on outcome stratification within hormone-receptor-positive disease.

The METABRIC lessons that generalised:

- **Copy number adds signal expression alone misses.** Especially for amplicon-driven cancers.
- **Replication cohort defined upfront, not after.** METABRIC was designed with discovery (n ≈ 1000) and validation (n ≈ 1000) splits from day one.
- **Survival stratification at adequate follow-up.** > 10 years follow-up was needed to see the late-relapse pattern that distinguishes IntClust 1, 2, 6, 9.

## Validation — the part that fails

A "discovered subtype" only matters if it can be re-identified in fresh data. Three orthogonal validation axes:

| Axis | What you check | How |
|---|---|---|
| **Statistical stability** | Same data, different resamples → same clusters? | Consensus matrices, bootstrap NMI |
| **Biological coherence** | Each subtype has distinctive, sensible biology? | Pathway enrichment, marker gene expression, mutational signatures |
| **Clinical association** | Each subtype has distinctive outcome / response? | Survival curves, treatment-response stratification |
| **External replication** | Subtypes re-identifiable in an independent cohort? | Train classifier on discovery, predict on replication, check survival |

For statistical stability, the standard metrics:

- **Adjusted Rand Index (ARI)** between resampled clusterings.
- **Normalised Mutual Information (NMI)**.
- **Silhouette width** on the consensus matrix.

For external replication, the recipe:

1. Train a centroid-based classifier on the discovery cohort (PAM, single-sample GSEA scores, or a Random Forest on the top subtype-discriminating features).
2. Apply to the external cohort.
3. Test whether assigned subtypes show the same survival pattern.

This is where most published subtypes die. A 2018 meta-review (Hayes et al.) found that fewer than half of published cancer subtypes replicated when applied to TCGA. The Duke biomarker scandal (Potti et al., 2006; retracted 2011) — discussed in [Biomarker discovery](biomarker-discovery.md) — was an extreme case where the subtype-to-treatment-prediction pipeline had data leakage at every stage.

## The replication-cohort problem

When subtypes don't replicate, the causes are usually:

- **Platform difference.** Discovery on Affymetrix HG-U133A, replication on RNA-seq. Per-gene values are not directly comparable; use rank-based or signature-based classifiers.
- **Cohort composition difference.** Discovery cohort is 80% stage II, replication is mixed; the subtype distribution shifts.
- **Preprocessing difference.** Quantile normalisation reference set differs; batch correction was done differently.
- **Cluster boundary instability.** The K you chose was on the edge of a tied PAC value; with slightly different data the field shifts to a different K.
- **Overfit to discovery.** Subtypes were defined using features that maximally discriminate on the discovery cohort, with no out-of-sample test.

A defensive protocol: **define the subtypes only on the discovery cohort, freeze the classifier, then apply unchanged to replication**. Resist the temptation to re-tune.

## Internal vs external validation

Internal validation (cross-validation, bootstrap) tells you whether the subtypes are stable *within your dataset*. It tells you nothing about *generalisation*. Both are needed; reporting only internal is the single most common reason published subtypes fail to replicate.

A defensible reporting structure for a subtype paper:

1. Discovery cohort description.
2. Method (which clustering, which K, why).
3. Internal stability metrics.
4. Biological characterisation per subtype.
5. **Held-out replication cohort, independently collected.**
6. Classifier transferred unchanged; subtype-survival and subtype-marker concordance reported.
7. Honest discussion of any subtype that did not replicate.

## Recent neural approaches

The deep-learning incursion into subtype discovery is recent and partial.

- **Subtype-GAN**[^7] (Yang et al., 2021) uses a multi-modal VAE-GAN architecture to learn an integrated latent space and cluster within it. Reports improved stability over iClusterBayes on some TCGA cohorts.
- **ClustOmics**[^8] (Bonidia et al., 2022) is an ensemble framework that combines multiple multi-omics clustering methods, leveraging diversity to improve robustness.
- **Multi-modal autoencoders + Leiden clustering** is the practical extension of single-cell techniques to bulk multi-omics. Useful for very large cohorts (n > 5000) where probabilistic factor models become slow.
- **DeepCC**, **OmiTrans**, **MoCluster** — variants on the autoencoder + clustering theme.

The honest framing: as of 2026 neural approaches have not produced clinically deployed subtype systems that displace iClusterBayes / consensus NMF for the published flagship cancer cohorts. They are more efficient at scale and may produce subtler signatures, but the reproducibility burden remains the same.

## Pitfalls

- **Choosing K by eye.** The CDF / PAC plot guides K, but a single value rarely emerges cleanly. State your criteria and report sensitivity to nearby K.
- **Clustering on highly correlated features.** A subtype driven by 100 housekeeping-correlated genes will look stable but reflect a technical variance axis. Use variance-stabilising transformations and filter low-variability features upfront.
- **No held-out replication cohort.** The fix is structural: design discovery and replication from the start.
- **Subtype labels presented without clinical context.** A subtype with no distinctive outcome, no distinctive biology, and no distinctive marker is statistical noise. Report at least one.
- **Confounded subtypes.** A subtype perfectly predicted by sample-collection site is a batch effect, not biology. Test subtypes against demographics and batch.
- **Mistaking a continuum for clusters.** Many "subtypes" are gradient endpoints; **silhouette < 0.3** is a warning sign. Report whether your data support a discrete or continuous model.
- **Clustering on imputed multi-omics matrices.** If 30% of patients are missing proteomics, your "joint subtype" is largely driven by the modalities you actually have for those patients.

## References

1. **Monti S, Tamayo P, Mesirov J, Golub T.** Consensus clustering: a resampling-based method for class discovery and visualization of gene expression microarray data. *Mach Learn.* 2003;52:91-118. [doi:10.1023/A:1023949509487](https://doi.org/10.1023/A:1023949509487)
2. **Wilkerson MD, Hayes DN.** ConsensusClusterPlus: a class discovery tool with confidence assessments and item tracking. *Bioinformatics.* 2010;26(12):1572-1573. [doi:10.1093/bioinformatics/btq170](https://doi.org/10.1093/bioinformatics/btq170)
3. **Mo Q, Shen R, Guo C, Vannucci M, Chan KS, Hilsenbeck SG.** A fully Bayesian latent variable model for integrative clustering analysis of multi-type omics data. *Biostatistics.* 2018;19(1):71-86. [doi:10.1093/biostatistics/kxx017](https://doi.org/10.1093/biostatistics/kxx017)
4. **Cantini L, Zakeri P, Hernandez C, et al.** Benchmarking joint multi-omics dimensionality reduction approaches for the study of cancer. *Nat Commun.* 2021;12:124. [doi:10.1038/s41467-020-20430-7](https://doi.org/10.1038/s41467-020-20430-7)
5. **Hoadley KA, Yau C, Hinoue T, et al.** Cell-of-origin patterns dominate the molecular classification of 10,000 tumors from 33 types of cancer. *Cell.* 2018;173(2):291-304. [doi:10.1016/j.cell.2018.03.022](https://doi.org/10.1016/j.cell.2018.03.022)
6. **Curtis C, Shah SP, Chin SF, et al.** The genomic and transcriptomic architecture of 2,000 breast tumours reveals novel subgroups. *Nature.* 2012;486:346-352. [doi:10.1038/nature10983](https://doi.org/10.1038/nature10983)
7. **Yang H, Chen R, Li D, Wang Z.** Subtype-GAN: a deep learning approach for integrative cancer subtyping of multi-omics data. *Bioinformatics.* 2021;37(16):2231-2237. [doi:10.1093/bioinformatics/btab109](https://doi.org/10.1093/bioinformatics/btab109)
8. **Bonidia RP, Sampaio LDH, Domingues DS, et al.** ClustOmics: an integrative consensus approach for omics clustering. *NAR Genom Bioinform.* 2022;4(1):lqac004. [doi:10.1093/nargab/lqac004](https://doi.org/10.1093/nargab/lqac004)
9. **Shen R, Olshen AB, Ladanyi M.** Integrative clustering of multiple genomic data types using a joint latent variable model with application to breast and lung cancer subtype analysis. *Bioinformatics.* 2009;25(22):2906-2912. [doi:10.1093/bioinformatics/btp543](https://doi.org/10.1093/bioinformatics/btp543)
10. **Alexandrov LB, Nik-Zainal S, Wedge DC, et al.** Signatures of mutational processes in human cancer. *Nature.* 2013;500:415-421. [doi:10.1038/nature12477](https://doi.org/10.1038/nature12477)

## Where to next

[Biomarker discovery](biomarker-discovery.md) — once a subtype is defined, what makes a panel of features useful as a deployable assay?
