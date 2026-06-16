# Multi-omics integration

> Integrate bulk RNA + DNA methylation + proteomics from the same cohort using MOFA+. Discover latent factors, associate them with clinical outcomes, interpret the top features.

This tutorial walks the canonical 3-layer multi-omics workflow on a public dataset, end-to-end. The methodology generalises to any matched-multi-modality study.

## What we'll do

```mermaid
flowchart LR
    R[Bulk RNA<br/>p × n] --> MOFA[MOFA+ fit]
    M[DNA methylation<br/>m × n] --> MOFA
    P[Proteomics<br/>q × n] --> MOFA
    MOFA --> F[K latent factors<br/>per sample]
    F --> S[Survival / Cox<br/>regression]
    F --> E[Pathway<br/>enrichment per factor]
    style R fill:#fff,stroke:#888
    style E fill:#e0fff0,stroke:#444
    style S fill:#e0fff0,stroke:#444
```

The dataset: a CPTAC breast-cancer cohort (122 tumours, ~3 layers, clinical follow-up). Substitute any matched-multi-omics cohort; the code is unchanged.

## Setup

```bash
mkdir -p ~/mofa_demo && cd ~/mofa_demo

# Pre-processed feature matrices and clinical table (~250 MB)
wget https://github.com/phindagijimana/omics_stack/raw/main/fixtures/cptac-brca/rna.parquet
wget https://github.com/phindagijimana/omics_stack/raw/main/fixtures/cptac-brca/meth.parquet
wget https://github.com/phindagijimana/omics_stack/raw/main/fixtures/cptac-brca/prot.parquet
wget https://github.com/phindagijimana/omics_stack/raw/main/fixtures/cptac-brca/clinical.parquet
```

Each `*.parquet` is a `(features × samples)` table with shared sample IDs.

## Load and preprocess

```python
import numpy as np
import pandas as pd
import muon as mu
import mudata as md
import anndata as ad

# 1. Load each layer
rna   = pd.read_parquet("rna.parquet").T      # samples × genes (log2 vst)
meth  = pd.read_parquet("meth.parquet").T     # samples × CpGs (beta-value logit)
prot  = pd.read_parquet("prot.parquet").T     # samples × proteins (log2 ratio)
clin  = pd.read_parquet("clinical.parquet")   # samples × clinical vars

# 2. Standardise per feature (Z-score), within each layer
for df in (rna, meth, prot):
    df.loc[:, :] = (df - df.mean()) / df.std()
    df.fillna(0, inplace=True)

# 3. Keep the intersection of samples
common = set(rna.index) & set(meth.index) & set(prot.index) & set(clin.index)
samples = sorted(common)
rna, meth, prot, clin = [df.loc[samples] for df in (rna, meth, prot, clin)]
print(f"Cohort size: {len(samples)} samples")

# 4. Select most-variable features per layer (manageable size for MOFA)
top = {"rna": 5000, "meth": 5000, "prot": 2000}
def keep_top_variable(df, k):
    var = df.var(axis=0).sort_values(ascending=False)
    return df[var.index[:k]]
rna  = keep_top_variable(rna,  top["rna"])
meth = keep_top_variable(meth, top["meth"])
prot = keep_top_variable(prot, top["prot"])

# 5. Build a MuData object
mdata = md.MuData({
    "rna":  ad.AnnData(rna),
    "meth": ad.AnnData(meth),
    "prot": ad.AnnData(prot),
})
mdata.obs = clin.loc[samples]
mdata.write_h5mu("cptac_brca.h5mu")
```

## Fit MOFA+

[MOFA+][mofa2]^[mofa] is a Bayesian sparse-factor model for multi-omics: it learns latent factors that capture *shared* and *layer-specific* variation.

```python
from mofapy2.run.entry_point import entry_point

ent = entry_point()
ent.set_data_options(scale_views=False)
ent.set_data_df(
    [rna.T.reset_index().melt("index").rename(columns={"index": "feature", "variable": "sample"})
        .assign(view="rna", group="all"),
     meth.T.reset_index().melt("index").rename(columns={"index": "feature", "variable": "sample"})
        .assign(view="meth", group="all"),
     prot.T.reset_index().melt("index").rename(columns={"index": "feature", "variable": "sample"})
        .assign(view="prot", group="all")],
)
ent.set_model_options(factors=15, spikeslab_weights=True, ard_factors=True)
ent.set_train_options(iter=1000, convergence_mode="medium", seed=42)
ent.build()
ent.run()
ent.save("mofa_model.hdf5")
```

For convenience, the Python `mofax` wrapper inspects the saved model:

```python
import mofax as mfx

m = mfx.mofa_model("mofa_model.hdf5")
print(m)            # number of factors, samples, features per view
mfx.plot_variance_explained(m)   # save the bar chart
```

A useful diagnostic: how much of *each layer*'s variance is captured by each factor. Layers that explain very little variance probably haven't been informative.

## Associate factors with clinical outcomes

```python
import statsmodels.api as sm
from lifelines import CoxPHFitter

# 1. Pull factor scores
Z = m.get_factors()         # samples × factors (DataFrame)

# 2. Add clinical covariates
df = clin.loc[Z.index].join(Z, rsuffix="_Z")

# 3. Logistic regression: factor vs subtype
for f in [c for c in Z.columns if c.startswith("Factor")]:
    y = (df["pam50"] == "Basal").astype(int)
    X = sm.add_constant(df[[f, "age", "stage"]])
    res = sm.Logit(y, X).fit(disp=False)
    if res.pvalues[f] < 0.05:
        print(f"{f}: beta={res.params[f]:.2f} p={res.pvalues[f]:.3g}")

# 4. Cox regression: factor vs overall survival
cph = CoxPHFitter()
for f in Z.columns:
    df_f = df[[f, "age", "stage", "os_time", "os_event"]].dropna()
    df_f.columns = ["factor", "age", "stage", "T", "E"]
    cph.fit(df_f, duration_col="T", event_col="E")
    p = cph.summary.loc["factor", "p"]
    hr = cph.summary.loc["factor", "exp(coef)"]
    if p < 0.05:
        print(f"{f}: HR={hr:.2f} p={p:.3g}")
```

Expected output: 1-3 factors strongly associated with PAM50 subtype, 1-2 factors associated with survival. Each is a candidate biomarker.

## Interpret top features per factor

```python
import scanpy as sc

W = m.get_weights()      # nested dict {view: features × factors}

def top_features(view, factor, n=20):
    w = W[view][factor]
    abs_w = w.abs().sort_values(ascending=False)
    return abs_w.head(n)

print("Top RNA features for Factor3:")
print(top_features("rna", "Factor3", n=20))
```

For each interesting factor:

1. Identify the top features per layer.
2. Run gene-set enrichment on the top RNA / methylation / proteomics features (Reactome, Hallmark).
3. Cross-validate against orthogonal biology: do the top RNA genes overlap with the top proteins? Does the methylation signature point to the same pathway?

```python
import gseapy as gp

top_rna_genes = top_features("rna", "Factor3", n=200).index.tolist()
enrich = gp.enrich(
    gene_list=top_rna_genes,
    gene_sets="MSigDB_Hallmark_2020",
    organism="human", outdir="enrich_factor3",
)
print(enrich.results.sort_values("Adjusted P-value").head(10))
```

## Pitfalls

- **Forgetting to scale per layer.** MOFA assumes Gaussian-like inputs. Beta-value methylation → logit transform; raw protein intensities → log2-ratio. Skipping this lets the highest-variance layer dominate.
- **Too many features.** MOFA can ingest 50k features per layer but the runtime and interpretation difficulty scale roughly quadratically. Pre-select top-variable features (5k RNA, 5k methylation, 2k proteomics is a good starting point).
- **Treating factors as ground truth.** A factor is a latent dimension explained by the model; whether it's biologically meaningful is a separate question requiring orthogonal validation.
- **Re-running and getting different factors.** MOFA is stochastic. Fix `seed=42`. For final results, run with multiple seeds and check factor robustness (`mofax.compare_factors`).
- **Confusing prognostic and predictive factors.** A factor associated with survival in untreated patients is *prognostic*; associated with survival *only* in a treatment arm is *predictive*. The distinction matters clinically.

## Alternatives if MOFA isn't the right tool

| Method | Strength |
|---|---|
| **iClusterBayes** | Cohort subtyping with integrated CNV + RNA + methylation |
| **SNF** | Sample-similarity-based integration; robust to layer scaling |
| **DIABLO (mixOmics)** | Supervised — when you have a known outcome to predict |
| **totalVI / MultiVI** | Single-cell paired-modality only |
| **JIVE / MFA** | Classical orthogonal decomposition |

For unsupervised discovery on bulk cohorts, MOFA+ is the modern default. See [Multi-omics → Integration](../multi-omics/integration.md) for the wider menu.

## Reproducibility

Pin: `mofapy2 0.7.0`, `mofax 0.4.0`, `muon 0.1.6`, `lifelines 0.27`. Seed every fit. Save the trained model (`mofa_model.hdf5`) and commit a `manifest.json` describing input file checksums and software versions ([Computing → Reproducibility](../computing/reproducibility.md)).

## What you just did

- Loaded matched RNA + methylation + proteomics from a real cohort.
- Standardised within layer and selected top-variable features.
- Fit MOFA+ for 15 latent factors.
- Associated each factor with subtype (logistic) and survival (Cox).
- Identified candidate prognostic factors and explored top features.

This is the workflow behind many recent multi-omics biomarker papers. The biology is in the orthogonal interpretation, not the model.

## References

[mofa2]: https://biofam.github.io/MOFA2/
[^mofa]: Argelaguet R, Arnol D, Bredikhin D, et al. MOFA+: a statistical framework for comprehensive integration of multi-modal single-cell data. *Genome Biol.* 2020;21:111. [doi:10.1186/s13059-020-02015-1](https://doi.org/10.1186/s13059-020-02015-1)

1. **Argelaguet R, Velten B, Arnol D, et al.** Multi-Omics Factor Analysis — a framework for unsupervised integration of multi-omic data sets. *Mol Syst Biol.* 2018;14:e8124. [doi:10.15252/msb.20178124](https://doi.org/10.15252/msb.20178124)
2. **Wang B, Mezlini AM, Demir F, et al.** Similarity network fusion for aggregating data types on a genomic scale. *Nat Methods*. 2014;11:333-337. [doi:10.1038/nmeth.2810](https://doi.org/10.1038/nmeth.2810)
3. **Mertins P, Mani DR, Ruggles KV, et al.** Proteogenomics connects somatic mutations to signalling in breast cancer. *Nature*. 2016;534:55-62. [doi:10.1038/nature18003](https://doi.org/10.1038/nature18003)

## Where to next

[Capstone — FASTQ to clinical report](capstone.md) — the synthesis tutorial that combines variant calling, annotation, and reporting.
