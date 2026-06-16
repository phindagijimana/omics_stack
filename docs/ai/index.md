# AI / ML for genomics and multi-omics

> What machine learning on omics data actually looks like.

This section assumes you can write training loops in PyTorch (or are willing to learn). It focuses on the parts of ML that are *specific* to omics — the parts that bite teams who arrive from generic computer vision or NLP.

## Chapters

- **[Classical ML on tabular omics](classical-ml.md)** — when you don't need deep learning. Feature engineering on expression matrices and variant tables; linear models, Lasso / ElasticNet, gradient-boosted trees; sample-size reality checks; ancestry and batch as confounders.
- **[Deep learning for sequences](deep-learning.md)** — 1D CNNs and transformers on DNA / RNA / protein sequence; Enformer, Borzoi, ResidualVI; promoter, splice-site, and chromatin prediction; what changes when the input is millions of cells × thousands of genes.
- **[Foundation models](foundation-models.md)** — DNA / protein / single-cell foundation models (Nucleotide Transformer, DNABERT-2, Evo, ESM-3, scGPT, Geneformer, UCE); when fine-tuning beats training from scratch; in-context, zero-shot, and adapter approaches.
- **[Training mechanics](training-mechanics.md)** — class imbalance, long-tail allele frequencies, ancestry / batch / sex / age confounders, label-noise from upstream callers, multi-task learning, calibration.
- **[Evaluation pitfalls](evaluation.md)** — leakage from family / ancestry / batch splits, the gnomAD-train / ClinVar-test problem, calibration on rare outcomes, the "p<0.05 on tiny cohorts" trap, reporting AUROC honestly.
- **[Regulatory & clinical deployment](regulatory.md)** — SaMD classification, TRIPOD+AI and STARD for prediction models, FDA's PCCP for adaptive ML, CAP/CLIA for clinical pipelines, model cards, post-deployment monitoring.

## Why this is separate from generic ML

Three reasons omics ML is different enough to warrant its own section:

1. **The features are very high dimensional and the labels are scarce.** A single whole-genome dataset is millions of variant positions; a single-cell experiment is tens of thousands of genes × tens of thousands of cells; a typical labelled cohort is hundreds to low-thousands of subjects. Almost all engineering effort goes into *not* overfitting.
2. **Confounding is a first-class concern.** Ancestry, batch, sex, age, sequencing centre, library kit version, cell-cycle stage — any of these can create signals that look biological. A model that "works" on Site A's cohort often fails on Site B because of any of them. Adjustment, stratified evaluation, and held-out site / ancestry testing are non-negotiable.
3. **Clinical and regulatory context shapes what good means.** A 0.92 AUROC on a small held-out test set is meaningless if the variants are nearly all common (where the AF baseline does the work). A model that predicts cancer recurrence with high accuracy but poor calibration cannot guide treatment. Metrics that ignore failure modes mislead the literature and the patients.

Everything in this section is written with those three constraints in mind.
