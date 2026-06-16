# Training mechanics

> Class imbalance, confounders, label noise, calibration, and the engineering tricks that turn a sketch into a model you trust.

This chapter assumes you have a working PyTorch + scikit-learn environment. See [Computing → Python scientific stack](../computing/index.md) first. The patterns here are the day-to-day mechanics — the parts that make the difference between "0.92 AUROC in the paper" and "we deployed it and it works".

## 1. Class imbalance — the omics default

Almost every interesting omics label is imbalanced:

- Pathogenic variants are < 1% of variants seen in any individual.
- Rare cancer subtypes are < 5% of cohort.
- A given cell type is 0.1–10% of a single-cell run.
- A given TF binds < 1% of the genome.

Train as-is and the model predicts the majority class. Three approaches that actually work:

| Approach | When | Cost |
| --- | --- | --- |
| Class-balanced sampling (`WeightedRandomSampler`) | Always your first try | None |
| Class weights in the loss (`pos_weight` in `BCEWithLogitsLoss`) | When sampling distorts the rare-class distribution | None |
| Focal loss (Lin et al. 2017[^focal]) | Strong imbalance + hard negatives | Tune `gamma` |
| Two-stage cascade | Extreme imbalance, expensive features | More complexity |

```python
import torch, torch.nn as nn
from torch.utils.data import WeightedRandomSampler

# Class-balanced sampler
class_counts = np.bincount(y_train)
weights = 1.0 / class_counts[y_train]
sampler = WeightedRandomSampler(weights, num_samples=len(y_train), replacement=True)
loader = DataLoader(train_ds, batch_size=64, sampler=sampler)

# Or: weighted BCE
pos_weight = torch.tensor([(y_train == 0).sum() / (y_train == 1).sum()])
loss_fn = nn.BCEWithLogitsLoss(pos_weight=pos_weight.cuda())

# Or: focal loss
class FocalLoss(nn.Module):
    def __init__(self, gamma=2.0, alpha=0.25):
        super().__init__(); self.gamma, self.alpha = gamma, alpha
    def forward(self, logits, target):
        p = torch.sigmoid(logits)
        pt = p * target + (1 - p) * (1 - target)
        w = self.alpha * target + (1 - self.alpha) * (1 - target)
        return -(w * (1 - pt) ** self.gamma * pt.clamp(min=1e-7).log()).mean()
```

Two warnings:

- **Do not over-sample for evaluation.** The test-set positive rate must reflect the deployment positive rate. Inflating it during training is fine; inflating it during testing inflates AUROC.
- **Class weights and `pos_weight` change calibration.** Always re-calibrate (Platt or isotonic — see below) before reading the predicted probability as a probability.

## 2. The long-tail allele-frequency distribution

Variants follow a roughly log-uniform allele-frequency distribution — most are rare. A model trained on "predict pathogenicity" learns the bulk of the distribution (common, mostly benign) and fails on the long tail (rare, mostly pathogenic).

Mitigations:

- **Stratify training by AF bin.** Resample so each bin contributes a target fraction.
- **Per-bin loss weighting.** Give rare-AF examples 10–100× weight.
- **Sequence-context augmentation** for tail variants — perturb flanking bases to fabricate near-neighbours within the same AF bin.
- **Two-headed models.** Predict AF bin and pathogenicity jointly; the AF head regularises the pathogenicity head.

The deeper fix is reporting: always show metrics stratified by AF bin (< 0.01, 0.01–0.1, 0.1–1, 1–5, 5+%). The headline AUROC is dominated by common variants and hides the long-tail failure — see [evaluation pitfalls](evaluation.md).

## 3. Confounder management

The omics confounder zoo:

- **Site / sequencing centre** — different machines, different reagents, different artefacts.
- **Batch within site** — different reagent lots, different operators, different days.
- **Library kit / chemistry** — TruSeq vs Nextera; 10x v2 vs v3.
- **Ancestry** — different LD structures, different rare-variant burdens.
- **Sex, age** — for many phenotypes, large nuisance signals.
- **Cell-cycle stage** — for single-cell data, dominates G1 vs G2/M cells.

Three strategies:

### Explicit covariate adjustment

For tabular features: regress out the covariate per-feature, train on residuals. Standard in expression and methylation work. Be careful: doing this on the full dataset before CV leaks the label. Do it inside the CV fold.

### Batch correction tools

| Tool | Modality | Notes |
| --- | --- | --- |
| **ComBat** (Johnson et al. 2007[^combat]) | Bulk expression, methylation, proteomics | Empirical-Bayes shrinkage; fit on train only |
| **Harmony** (Korsunsky et al. 2019[^harmony]) | Single-cell embedding | Operates on PCA scores; iterative soft k-means |
| **scVI / scANVI integration** | Single-cell counts | Batch as a covariate in the encoder; see [single-cell](../single-cell/index.md) |
| **BBKNN** | Single-cell graph | Per-batch k-NN merged into a unified graph |
| **MNN / fastMNN** | Single-cell counts | Mutual nearest neighbours across batches |

### Domain-adversarial training

When labels exist on a source domain but the target is shift-corrupted, add a domain classifier on the encoder and reverse its gradient (Ganin et al. 2016[^dann]):

```python
from torch.autograd import Function
class GradReverse(Function):
    @staticmethod
    def forward(ctx, x, lambd):
        ctx.lambd = lambd
        return x.view_as(x)
    @staticmethod
    def backward(ctx, grad):
        return -ctx.lambd * grad, None

def grad_reverse(x, lambd=1.0): return GradReverse.apply(x, lambd)

# Encoder + task head + domain head
h = encoder(x)
y_hat = task_head(h)
d_hat = domain_head(grad_reverse(h, lambd))
loss = task_loss(y_hat, y) + domain_loss(d_hat, d)
```

Works well when source and target distributions are unlabelled-but-aligned (e.g., gene-expression batches). Less reliable when source and target also differ in label distribution.

## 4. Multi-task learning across tissues and cancer types

Most omics labels are scarce; sharing representations across related tasks helps.

- **Hard parameter sharing.** Shared trunk, per-task heads. Default; surprisingly hard to beat.
- **Cross-stitch / MMoE.** Learned per-task gating over a small set of expert sub-networks. Helps when tasks conflict.
- **Task-conditioned encoders.** Concatenate a task embedding to the input or to an intermediate representation; useful when tasks share an inductive bias but differ in target.

Enformer / Borzoi are multi-task by construction — thousands of output tracks per locus. The single most useful pattern for omics: predict every assay you have on the same locus / sample / cell. The shared trunk does the work; the per-task heads pick up the differences.

```python
class MultiTaskHead(nn.Module):
    def __init__(self, dim, task_dims):
        super().__init__()
        self.heads = nn.ModuleDict({
            name: nn.Linear(dim, d) for name, d in task_dims.items()
        })
    def forward(self, h, task):
        return self.heads[task](h)
```

Two caveats:

- **Loss weighting matters.** Mean-squared-error on a high-variance task can swamp cross-entropy on a low-prevalence task. Normalise per-task; use uncertainty weighting (Kendall et al. 2018[^kendall]) if scales differ wildly.
- **Negative transfer is real.** Adding an unrelated task can hurt every related task. Ablation studies (per-task vs joint) are mandatory, not optional.

## 5. Label noise from upstream callers

Most omics labels are themselves model outputs:

- Variant labels come from **DeepVariant / GATK** with calibrated but non-zero false positive / negative rates.
- Cell-type labels come from **manual clustering + marker assignment**, with inter-annotator agreement around 0.7–0.9.
- "Pathogenic" labels in ClinVar carry curator opinion and conflict.
- Phenotype labels from EHR carry coding noise.

Three defences:

- **Confidence-weighted loss.** If the upstream caller emits a quality score (QUAL, GQ, pTM), weight the per-example loss by it.
- **Co-teaching** (Han et al. 2018[^coteaching]). Train two networks; each uses the small-loss examples from the other. Robust to symmetric label noise.
- **Soft labels.** Instead of `0 / 1`, encode upstream uncertainty as a continuous label and use BCE or KL divergence.

For variant calls specifically: ingest the **upstream caller's per-variant uncertainty** (DeepVariant's posterior probability) as a feature and as a sample weight. See [variant calling](../genomics/variant-calling.md) for what the callers actually emit.

## 6. Calibration

A model that says 0.9 should be right 90% of the time. Deep networks are systematically over-confident; tree ensembles are roughly calibrated; class-balanced sampling distorts calibration in both.

Three post-hoc fixes:

- **Platt scaling.** Fit a 1-parameter sigmoid `p_calibrated = sigmoid(a * logit + b)` on a validation set. Cheap and usually enough.
- **Isotonic regression.** Non-parametric monotone fit. Stronger but needs > 1000 calibration samples.
- **Temperature scaling.** A single scalar `T` applied to softmax logits — `softmax(z / T)`. The deep-learning default; matches Platt for binary.

```python
from sklearn.calibration import CalibratedClassifierCV
clf = CalibratedClassifierCV(base_estimator, method="isotonic", cv="prefit")
clf.fit(X_val, y_val)
```

Always evaluate calibration on a held-out cohort, not the same data the calibrator was fit on. Use the **Brier score** as a one-number summary and a **reliability diagram** to show how it actually looks. See [evaluation](evaluation.md) for the failure modes.

For imbalanced outputs, **focal loss with `gamma=2` plus temperature scaling** usually reaches a working calibration; train + Platt is the conservative fallback.

## 7. Active learning for variant curation

When labels are expensive (ClinVar curation, expert annotation, wet-lab validation), spend your label budget where it teaches the most:

- **Uncertainty sampling.** Pick the next variant where the model's prediction is most uncertain (highest entropy, or smallest margin).
- **Query-by-committee.** Train an ensemble; pick examples where ensemble members disagree.
- **Expected model change.** Pick the example with the highest expected gradient magnitude on the labelled training set.

Concretely:

```python
def acquire(model, X_pool, k=100):
    model.eval()
    with torch.no_grad():
        p = torch.sigmoid(model(X_pool.cuda())).cpu().numpy()
    entropy = -(p * np.log(p + 1e-8) + (1 - p) * np.log(1 - p + 1e-8))
    return np.argsort(-entropy)[:k]
```

The standard variant-curation loop: model predicts on the next 100k candidates, picks the top-k uncertain ones, sends them to a ClinGen VCEP, retrains on the new labels, repeats. Three or four rounds typically halve the per-curation cost.

## 8. Mixed precision and gradient checkpointing

Large omics models do not fit a single GPU at full precision. Two scalable tricks:

- **`bfloat16` autocast.** A100 / H100 give 2-4× throughput; no loss scaling needed. V100 / T4 use `float16` with `GradScaler`.
- **Gradient checkpointing.** Trade compute for memory by re-running parts of the forward during backward. For transformers, halves memory at ~30% compute overhead.

```python
import torch

scaler = torch.amp.GradScaler("cuda")
opt = torch.optim.AdamW(model.parameters(), lr=1e-4, weight_decay=0.01)

for batch in loader:
    x = batch["x"].cuda(non_blocking=True)
    y = batch["y"].cuda(non_blocking=True)
    with torch.autocast(device_type="cuda", dtype=torch.bfloat16):
        loss = loss_fn(model(x), y)
    opt.zero_grad(set_to_none=True)
    scaler.scale(loss).backward()
    scaler.step(opt)
    scaler.update()
```

For ESM-2 fine-tuning, Enformer pre-training, or scGPT adaptation, mixed precision + gradient checkpointing + `accelerate` (multi-GPU) covers nearly every memory ceiling you will hit.

## 9. Reproducibility checklist

- [ ] Seed everything (`torch.manual_seed`, `np.random.seed`, `random.seed`, `pl.seed_everything`).
- [ ] Log dataset hash + split file alongside the checkpoint.
- [ ] Pin Python, PyTorch, CUDA, `scvi-tools`, `transformers` versions in a lockfile.
- [ ] Use `cudnn.deterministic = True` for the final reported run.
- [ ] Track runs in MLflow / W&B; tag the git SHA.
- [ ] Save the entire calibration recipe (which validation split, which scaler).

A complete experiment is not "the weights" — it is the weights, the data, the splits, the code SHA, the lockfile, the calibrator, and the run log. Anything less and you cannot reproduce yourself, let alone be reproduced by reviewers.

## References

[^focal]: Lin T-Y, Goyal P, Girshick R, He K, Dollár P. Focal Loss for Dense Object Detection. *ICCV.* 2017. [arXiv:1708.02002](https://doi.org/10.48550/arXiv.1708.02002)
[^combat]: Johnson WE, Li C, Rabinovic A. Adjusting batch effects in microarray expression data using empirical Bayes methods. *Biostatistics.* 2007;8(1):118-127. [doi:10.1093/biostatistics/kxj037](https://doi.org/10.1093/biostatistics/kxj037)
[^harmony]: Korsunsky I, Millard N, Fan J, et al. Fast, sensitive and accurate integration of single-cell data with Harmony. *Nat Methods.* 2019;16(12):1289-1296. [doi:10.1038/s41592-019-0619-0](https://doi.org/10.1038/s41592-019-0619-0)
[^dann]: Ganin Y, Ustinova E, Ajakan H, et al. Domain-adversarial training of neural networks. *JMLR.* 2016;17:1-35. [arXiv:1505.07818](https://doi.org/10.48550/arXiv.1505.07818)
[^kendall]: Kendall A, Gal Y, Cipolla R. Multi-task learning using uncertainty to weigh losses for scene geometry and semantics. *CVPR.* 2018. [arXiv:1705.07115](https://doi.org/10.48550/arXiv.1705.07115)
[^coteaching]: Han B, Yao Q, Yu X, et al. Co-teaching: Robust training of deep neural networks with extremely noisy labels. *NeurIPS.* 2018. [arXiv:1804.06872](https://doi.org/10.48550/arXiv.1804.06872)

1. **Guo C, Pleiss G, Sun Y, Weinberger KQ.** On Calibration of Modern Neural Networks. *ICML.* 2017. [arXiv:1706.04599](https://doi.org/10.48550/arXiv.1706.04599)
2. **Settles B.** Active Learning Literature Survey. *University of Wisconsin-Madison.* 2009.
3. **Loshchilov I, Hutter F.** Decoupled Weight Decay Regularization (AdamW). *ICLR.* 2019. [arXiv:1711.05101](https://doi.org/10.48550/arXiv.1711.05101)
4. **Smith LN.** Super-convergence: very fast training of neural networks using large learning rates. *arXiv:1708.07120.* 2017. [doi:10.48550/arXiv.1708.07120](https://doi.org/10.48550/arXiv.1708.07120)

## Where to next

[Evaluation pitfalls](evaluation.md) — the harder problem of knowing whether what you've trained actually works.
