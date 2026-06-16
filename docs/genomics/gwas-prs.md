# GWAS & polygenic risk

> Population-scale association — the workhorse of statistical genetics — and the polygenic scores that are starting to land in clinical practice. Plus the portability problem that has always quietly limited both.

A genome-wide association study (GWAS) asks: across millions of common variants, which are statistically associated with a trait? A polygenic risk score (PRS) sums weighted alleles into a per-individual estimate. Both have grown from cottage-industry early-2000s methods to biobank-scale, cloud-native analyses with their own ecosystem.

This chapter assumes you have called, annotated, and (for cohorts) joint-genotyped variants — see [Variant calling](variant-calling.md) and [Variant annotation](annotation.md). The unit of analysis here is the *variant column* across thousands of individuals, not the individual variant.

## The additive model

The core GWAS regression for variant $j$:

$$ y_i = \beta_0 + \beta_j x_{ij} + \sum_k \gamma_k z_{ik} + \epsilon_i $$

where $y_i$ is the phenotype (continuous or binary via logistic regression), $x_{ij} \in \{0, 1, 2\}$ is the dosage of the effect allele, and $z_{ik}$ are covariates: age, sex, genotyping batch, and *principal components* of genome-wide variation to control for ancestry. Run this regression at every variant; report $\beta_j$, its standard error, and a p-value.

```mermaid
flowchart LR
    GENO["Genotypes<br/>(N samples × M variants)"] --> QC["Quality control<br/>(MAF, HWE, missingness)"]
    PHENO["Phenotype + covariates"] --> ASSOC
    QC --> ASSOC["Per-variant association<br/>(linear / logistic / LMM)"]
    PCA["Principal components<br/>(ancestry)"] --> ASSOC
    ASSOC --> SUMSTAT["Summary statistics<br/>(β, SE, p)"]
    SUMSTAT --> MAN["Manhattan + QQ"]
    SUMSTAT --> FM["Fine-mapping"]
    SUMSTAT --> HER["Heritability (LDSC)"]
    SUMSTAT --> PRS["Polygenic score"]
    style SUMSTAT fill:#cfe,stroke:#444
```

## Quality control

Before any association you must filter at three levels:

- **Variant** — MAF (typically `> 1%` for common-variant GWAS), missingness (`< 2%`), Hardy-Weinberg equilibrium p-value (`> 1e-6` in controls), imputation INFO score (`> 0.8`).
- **Sample** — heterozygosity (`±3 SD`), sex check (genotype vs reported), genotype missingness (`< 3%`), relatedness (keep one of each PI_HAT > 0.185 pair), ancestry outliers via PCA against 1000G reference.
- **Cohort** — batch effects (look at PC vs batch); case-control batch confounds are silent killers of false-positive p-values.

The `plink2` or `regenie`-prep workflows automate these. Cuts are conventional; document yours.

## Principal-components correction for ancestry

The classical confounder. If cases and controls have slightly different ancestry composition, every variant whose allele frequency varies between ancestries shows up as associated — without being causal. Patterson, Price, and Reich's[^pca_pop_strat] use of PCA on common variants for ancestry correction (`smartpca`, `EIGENSOFT`) is the standard solution.

Standard practice: compute the top 10-20 PCs from LD-pruned common variants, include them as covariates in every regression. For multi-ancestry studies, more PCs (up to 40) may be needed.

### Genomic-control lambda

After running the full GWAS, compute $\lambda_{GC}$ = median observed $\chi^2$ / 0.456 (the median of $\chi^2_1$). Values $\lambda > 1.1$ indicate residual inflation from population structure or unaccounted relatedness. The mixed-model methods below largely solved this; pre-2010 GWAS papers that report $\lambda > 1.2$ should be re-read with caution.

## The mixed-model era — BOLT-LMM, SAIGE, REGENIE

The 2005-era assumption — samples are unrelated, controls and cases are matched — broke as biobanks grew. UK Biobank, FinnGen, All of Us all include related individuals; case rates for rare diseases are highly unbalanced; cohort sizes are >= 500,000. Three tools enabled biobank-scale GWAS:

| Tool | Notes |
| --- | --- |
| **BOLT-LMM**[^bolt_lmm] | First scalable linear mixed model; handles relatedness via genetic relationship matrix; mixed-model residual is regressed on each variant |
| **SAIGE**[^saige] | Generalised LMM for unbalanced case-control (e.g. 1:500); saddlepoint approximation prevents inflation at extreme MAFs |
| **REGENIE**[^regenie] | Two-step whole-genome regression; both linear and logistic; the current de facto workhorse for biobank GWAS at UKB / FinnGen / All of Us |

REGENIE step 1 builds a leave-one-chromosome-out polygenic predictor; step 2 regresses each variant on the residual phenotype with the predictor as a covariate. The result is calibrated p-values even for very rare variants and very unbalanced case-control ratios, at a fraction of BOLT-LMM's compute cost.

```bash
# REGENIE step 1: whole-genome ridge regression
regenie \
  --step 1 \
  --bed cohort.qc \
  --phenoFile pheno.txt --phenoCol BMI \
  --covarFile covar.txt --covarColList age,sex,PC1-PC10 \
  --bsize 1000 \
  --out cohort_step1

# REGENIE step 2: per-variant association with step-1 LOCO predictions
regenie \
  --step 2 \
  --bgen chr1.bgen --sample chr1.sample \
  --phenoFile pheno.txt --phenoCol BMI \
  --covarFile covar.txt --covarColList age,sex,PC1-PC10 \
  --pred cohort_step1_pred.list \
  --bsize 400 \
  --out cohort_chr1
```

## Imputation

Genotyping arrays measure ~700k-2M variants. Imputation expands this to ~50M sites by leveraging a sequenced reference panel. The pattern: phase the array data, then for each missing site infer the genotype distribution using haplotype frequencies in the panel.

Three public servers do this routinely:

| Server | Reference panels |
| --- | --- |
| **TOPMed Imputation Server** | TOPMed reference (~133k WGS); current default |
| **Michigan Imputation Server** | HRC, 1000G, CAAPA, others |
| **Sanger Imputation Service** | HRC, 1000G, UK10K |

Upload phased VCF, receive imputed dosage VCF. Filter on `INFO >= 0.8` (or `0.7` for rare variants) before association. Without a reasonable reference panel for the cohort's ancestry, imputation accuracy collapses — see the portability section below.

## Genome-wide significance — the 5e-8 threshold

The Bonferroni correction for 1 million independent common-variant tests (the rough number of LD-independent blocks in the European genome) gives $\alpha = 0.05 / 10^6 = 5 \times 10^{-8}$. This threshold (introduced by Dudbridge & Gusnanto[^dudbridge_2008] and Pe'er et al.[^peer_2008]) is now the convention regardless of cohort or trait.

For trans-ancestry or rare-variant studies the threshold should be lower (~5e-9 for whole-genome sequencing of all common + low-frequency variants); be explicit about which threshold you use.

## Manhattan + QQ plots

The two-plot summary:

```python
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns

ss = pd.read_csv("cohort_chr1_BMI.regenie.gz", sep=" ")
ss["logp"] = -np.log10(ss["LOG10P"].rpow(10))  # if LOG10P is provided

# QQ plot
expected = -np.log10((np.arange(1, len(ss)+1) - 0.5) / len(ss))
observed = -np.log10(np.sort(ss["LOG10P"].rpow(10)))[::-1]
plt.scatter(expected, observed, s=2)
plt.plot([0, expected.max()], [0, expected.max()], "r--")
plt.xlabel("Expected -log10(p)"); plt.ylabel("Observed -log10(p)")

# Manhattan: x is genomic position, y is -log10(p), colour by chromosome
```

The QQ plot is the diagnostic. Inflation across the entire distribution = population stratification or relatedness; inflation only in the tail = real signal. A flat line is honest, an early-rising tail is the discovery.

## Fine-mapping

A GWAS peak is a region of correlated variants, not a single causal variant. Fine-mapping ranks the variants by posterior inclusion probability for being causal.

| Tool | Notes |
| --- | --- |
| **SuSiE**[^susie] | Sum of single-effects regression; fast; supports multiple causal variants per locus |
| **FINEMAP**[^finemap] | Bayesian search over configurations; well-cited |
| **CAVIAR / CAVIARBF** | Earlier methods; widely cited but slower |
| **PolyFun + SuSiE** | Adds functional priors (deepSEA, BaselineLD) to upweight likely-causal variants |

Modern practice: SuSiE on the summary statistics + LD matrix from the cohort (or a reference panel) emits per-variant credible sets. The 95% credible set is "the smallest set of variants whose summed posterior >= 0.95".

## Heritability — LD score regression

How much of the trait variance is explained by additive genetics? LD score regression[^bulik_2015] gives an answer from summary statistics alone. The intuition: variants in high-LD regions tag more causal signal; if you regress $\chi^2$ on LD score, the slope is heritability and the intercept measures confounding.

```bash
# LDSC: heritability from summary stats
munge_sumstats.py --sumstats BMI_gwas.tsv.gz --out BMI_munged
ldsc.py --h2 BMI_munged.sumstats.gz \
  --ref-ld-chr eur_w_ld_chr/ --w-ld-chr eur_w_ld_chr/ \
  --out BMI_h2
```

LDSC also performs *genetic correlation* between two traits ($r_g$). Critical caveat: LDSC requires the cohort's LD structure to match the reference panel; cross-ancestry application without matched references is wrong.

## Polygenic risk scores

A PRS sums weighted alleles:

$$ \text{PRS}_i = \sum_j \hat{\beta}_j x_{ij} $$

where $\hat{\beta}_j$ is an estimated effect, ideally adjusted for LD.

### Four PRS methods you should know

| Method | Approach |
| --- | --- |
| **Clumping + thresholding (C+T)** | Take the GWAS summary statistics, LD-clump to independent variants below a p-value threshold, sum. Simple, robust, often a strong baseline. |
| **PRS-CS**[^prs_cs] | Bayesian shrinkage with a continuous shrinkage prior. Strong empirical performance; widely cited. |
| **LDpred-2**[^ldpred2] | Bayesian model with grid of sparsity priors; auto-tuned variants and a per-individual continuous predictor; common biobank default. |
| **PRS-CSx**[^prs_csx] | Cross-population extension of PRS-CS; jointly models multiple ancestries' summary statistics. |

C+T remains a sensible default for prototyping. For final scores on biobank-scale data, LDpred-2 or PRS-CS perform measurably better. PRS-CSx is the cross-ancestry workhorse.

```bash
# PRS-CS example
PRScs.py \
  --ref_dir ldblk_1kg_eur \
  --bim_prefix target.qc \
  --sst_file gwas_sumstats.txt \
  --n_gwas 250000 \
  --out_dir output/PRS
```

```python
# Apply scored weights to the cohort
import pandas as pd
weights = pd.read_csv("output/PRS_pst_eff_a1_b0.5_phiauto.txt", sep="\t",
                     names=["CHR","SNP","BP","A1","A2","BETA"])
# Multiply against dosage matrix to get per-sample PRS
```

## The portability problem

PRS performance — the variance explained on a target sample — drops by a factor of 2-4 when the GWAS is trained in one ancestry (typically European) and applied to another (African, South Asian, East Asian, Latino). The Martin et al.[^martin_2019] analysis was the field's reckoning: more than 80% of GWAS participants are of European ancestry; transferring those scores to non-European individuals systematically under-performs.

The problem has three causes, none of which has a clean fix:

1. **LD differs across populations.** A variant tagging a causal signal in Europeans may tag a different signal (or none) in Africans.
2. **Effect sizes can differ.** Most additive effects appear to transfer reasonably well; some do not.
3. **Allele frequencies differ.** A variant near-fixed in one population is uninformative in another.

The clinical implication: deploying PRS without ancestry-stratified training and evaluation worsens existing health disparities. Multi-ancestry biobanks (All of Us, MVP, B4-FAIR, H3Africa, GBMI) and cross-ancestry methods (PRS-CSx, BridgePRS) are how the field is moving forward; do not deploy an EUR-trained PRS on a non-EUR patient without explicit calibration.

## Pitfalls

- **Population stratification not handled.** Always include 10+ PCs; check $\lambda_{GC}$; use a mixed-model method for any cohort with relatedness.
- **Imputation accuracy filter forgotten.** Sub-INFO 0.7 variants contribute noise; the apparent signal at a locus may be entirely imputation artefacts.
- **Phenotype heterogeneity.** "BMI" measured at age 21 vs age 60 is two different phenotypes. Be explicit.
- **Multiple-testing on derived phenotypes.** If you ran 10 GWAS for 10 dietary phenotypes, the genome-wide threshold is 5e-9, not 5e-8.
- **Cohort-vs-server build mismatch.** Imputation servers expect a defined build (TOPMed uses GRCh38); converting between is error-prone.
- **Using a PRS as a clinical test without external validation.** PRS performance in a held-out sample is the relevant number; in-sample fit is misleading.
- **Reporting odds ratios for very rare variants from a linear model.** SAIGE / REGENIE solve this; older logistic-regression scripts inflate at extreme MAF.
- **Conflating heritability and predictability.** A trait can be 60% heritable and current PRS predict 5% of variance. Heritability is the ceiling; PRS the floor.

!!! warning "Summary statistics aren't always safe to share"
    GWAS summary statistics can leak individual genotypes when the cohort is small, when raw covariates leak, or under sophisticated linkage attacks. The standard public summary-statistic format (GWAS Catalog format) is fine for large cohorts; small-cohort releases need risk review.

## References

[^pca_pop_strat]: **Price AL, Patterson NJ, Plenge RM, Weinblatt ME, Shadick NA, Reich D.** Principal components analysis corrects for stratification in genome-wide association studies. *Nat Genet.* 2006;38(8):904-909. [doi:10.1038/ng1847](https://doi.org/10.1038/ng1847)
[^bolt_lmm]: **Loh P-R, Tucker G, Bulik-Sullivan BK, et al.** Efficient Bayesian mixed-model analysis increases association power in large cohorts. *Nat Genet.* 2015;47:284-290. [doi:10.1038/ng.3190](https://doi.org/10.1038/ng.3190)
[^saige]: **Zhou W, Nielsen JB, Fritsche LG, et al.** Efficiently controlling for case-control imbalance and sample relatedness in large-scale genetic association studies. *Nat Genet.* 2018;50:1335-1341. [doi:10.1038/s41588-018-0184-y](https://doi.org/10.1038/s41588-018-0184-y)
[^regenie]: **Mbatchou J, Barnard L, Backman J, et al.** Computationally efficient whole-genome regression for quantitative and binary traits. *Nat Genet.* 2021;53:1097-1103. [doi:10.1038/s41588-021-00870-7](https://doi.org/10.1038/s41588-021-00870-7)
[^dudbridge_2008]: **Dudbridge F, Gusnanto A.** Estimation of significance thresholds for genomewide association scans. *Genet Epidemiol.* 2008;32(3):227-234. [doi:10.1002/gepi.20297](https://doi.org/10.1002/gepi.20297)
[^peer_2008]: **Pe'er I, Yelensky R, Altshuler D, Daly MJ.** Estimation of the multiple testing burden for genomewide association studies of nearly all common variants. *Genet Epidemiol.* 2008;32(4):381-385. [doi:10.1002/gepi.20303](https://doi.org/10.1002/gepi.20303)
[^susie]: **Wang G, Sarkar A, Carbonetto P, Stephens M.** A simple new approach to variable selection in regression, with application to genetic fine mapping. *J R Stat Soc B.* 2020;82(5):1273-1300. [doi:10.1111/rssb.12388](https://doi.org/10.1111/rssb.12388)
[^finemap]: **Benner C, Spencer CCA, Havulinna AS, Salomaa V, Ripatti S, Pirinen M.** FINEMAP: efficient variable selection using summary data from genome-wide association studies. *Bioinformatics.* 2016;32(10):1493-1501. [doi:10.1093/bioinformatics/btw018](https://doi.org/10.1093/bioinformatics/btw018)
[^bulik_2015]: **Bulik-Sullivan BK, Loh P-R, Finucane HK, et al.** LD score regression distinguishes confounding from polygenicity in genome-wide association studies. *Nat Genet.* 2015;47:291-295. [doi:10.1038/ng.3211](https://doi.org/10.1038/ng.3211)
[^prs_cs]: **Ge T, Chen C-Y, Ni Y, Feng Y-CA, Smoller JW.** Polygenic prediction via Bayesian regression and continuous shrinkage priors. *Nat Commun.* 2019;10:1776. [doi:10.1038/s41467-019-09718-5](https://doi.org/10.1038/s41467-019-09718-5)
[^ldpred2]: **Privé F, Arbel J, Vilhjálmsson BJ.** LDpred2: better, faster, stronger. *Bioinformatics.* 2021;36(22-23):5424-5431. [doi:10.1093/bioinformatics/btaa1029](https://doi.org/10.1093/bioinformatics/btaa1029)
[^prs_csx]: **Ruan Y, Lin Y-F, Feng Y-CA, et al.** Improving polygenic prediction in ancestrally diverse populations. *Nat Genet.* 2022;54:573-580. [doi:10.1038/s41588-022-01054-7](https://doi.org/10.1038/s41588-022-01054-7)
[^martin_2019]: **Martin AR, Kanai M, Kamatani Y, Okada Y, Neale BM, Daly MJ.** Clinical use of current polygenic risk scores may exacerbate health disparities. *Nat Genet.* 2019;51:584-591. [doi:10.1038/s41588-019-0379-x](https://doi.org/10.1038/s41588-019-0379-x)

16. **Visscher PM, Wray NR, Zhang Q, et al.** 10 years of GWAS discovery: biology, function, and translation. *Am J Hum Genet.* 2017;101(1):5-22. [doi:10.1016/j.ajhg.2017.06.005](https://doi.org/10.1016/j.ajhg.2017.06.005)
17. **Sudlow C, Gallacher J, Allen N, et al.** UK Biobank: an open access resource for identifying the causes of a wide range of complex diseases of middle and old age. *PLoS Med.* 2015;12(3):e1001779. [doi:10.1371/journal.pmed.1001779](https://doi.org/10.1371/journal.pmed.1001779)

## Where to next

[Cancer genomics](cancer.md) — when the variants are somatic and arrived during the patient's lifetime rather than inherited.
