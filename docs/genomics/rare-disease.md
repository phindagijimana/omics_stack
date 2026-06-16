# Rare disease & clinical genomics

> Trio analysis, *de novo* calling, phenotype-driven prioritisation, and the diagnostic odyssey that drives modern clinical genomics. The chapter where pipeline, ontology, and clinical judgement meet.

A child arrives in clinic with developmental delay, dysmorphic features, or seizures. Whole-exome (WES) or whole-genome (WGS) sequencing is ordered on the proband and (ideally) both parents. The lab will return five or six candidate variants from millions; the clinician must decide which, if any, explains the disease. This is the core workflow of clinical rare-disease genomics, and it has been refined into a remarkably mature pipeline.

This chapter builds on every preceding genomics chapter and especially on [Variant interpretation (ACMG/AMP)](interpretation.md), the framework that ultimately classifies each candidate.

## The trio

A trio is the proband plus both biological parents. Trio sequencing transforms rare-disease analysis in three ways:

1. **De novo identification** — variants present in the proband and absent in both parents. The de novo mutation rate is ~70-100 per genome per generation; against this baseline, a de novo in a constrained gene is a strong candidate.
2. **Inheritance-pattern filtering** — recessive inheritance (compound-heterozygous, homozygous) is determined by checking the parents' genotypes; without parents you cannot reliably phase.
3. **Mendelian-error catch** — sample mix-ups are detected automatically. Empirically, ~1% of clinical sequencing samples are mislabelled; trio reveals this immediately.

```mermaid
flowchart LR
    P["Proband sequencing"] --> JOINT["Joint genotyping<br/>(GATK / GLnexus)"]
    F["Father sequencing"] --> JOINT
    M["Mother sequencing"] --> JOINT
    JOINT --> DN["De novo detection<br/>(DeNovoGear / DeepTrio / GATK PossibleDeNovo)"]
    JOINT --> INH["Inheritance filter<br/>(AR, AD, XR, XLR)"]
    JOINT --> ANN["Annotation"]
    DN --> CAND["Candidate list"]
    INH --> CAND
    ANN --> CAND
    HPO["HPO phenotypes"] --> RANK["Phenotype prioritisation<br/>(Exomiser, LIRICAL)"]
    CAND --> RANK
    RANK --> REVIEW["Clinical review"]
    style REVIEW fill:#cfe,stroke:#444
```

## De novo calling

A de novo variant is one present in the proband and absent in both parents. The simple intersection — proband has it, parents do not — is unreliable: low coverage in a parent looks like absence, and somatic mosaicism in a parent (a real biological phenomenon) violates the assumption.

Three approaches:

| Tool | Approach | Notes |
| --- | --- | --- |
| **DeNovoGear**[^denovogear] | Likelihood ratio over genotype configurations across the trio | Foundational; well-cited |
| **GATK PossibleDeNovo** | Filter on `Mendel violation` annotation from `VariantsToTable` after joint-genotyping | Simple; integrates with GATK best-practices |
| **DeepTrio**[^deeptrio] | Modified DeepVariant trained on trio pileup; jointly genotypes all three | Highest precision in benchmarks; current best practice |

The empirical de novo rate is ~1-2 per coding exome and ~70-100 per genome. False-positive de novos cluster in segmental duplications and STRs; restrict to high-confidence regions before downstream filtering. A clean trio call set should give the ~1-2 coding de novos; if your filter produces 50, the filter is broken.

## HPO — phenotype as a structured ontology

The Human Phenotype Ontology[^hpo] (HPO) describes patient phenotypes in a standardised, computable vocabulary. Each term is an HP ID (e.g. `HP:0001263 — Global developmental delay`) with synonyms, definitions, and a position in a directed acyclic graph of relationships (`is-a`, `part-of`).

Clinical assessments are increasingly captured as HPO term lists rather than free-text. Once a patient's phenotype is an HPO set, it can be matched algorithmically to:

- **Gene-to-phenotype mappings** (HPO Annotations / OMIM / Orphanet) — what diseases produce overlapping HPO terms?
- **Phenotype similarity** — Resnik / Jiang-Conrath / Lin similarities allow ranking.
- **Phenotype-driven gene prioritisation** — see Exomiser et al. below.

The HPO is maintained collaboratively (Monarch Initiative); the 2026-era version contains > 17,000 terms with curated linkages to ~9,000 rare diseases.

## Phenotype-driven variant prioritisation

A typical trio WES emits 100-300 rare, predicted-functional variants. Without phenotype information, you cannot rank them — phenotype is the dominant signal that converts "100 candidates" to "1 likely cause".

| Tool | Approach | Notes |
| --- | --- | --- |
| **Exomiser**[^exomiser] | Combines variant-level pathogenicity, gene-phenotype similarity (HPO), inheritance pattern; outputs ranked candidates | The single most widely used tool in rare-disease research and clinical labs |
| **LIRICAL**[^lirical] | Likelihood ratio approach; outputs interpretable per-disease scores | More transparent than Exomiser; modern Monarch-Initiative tool |
| **AMELIE**[^amelie] | Trained on published variant-disease associations; scores genes by literature relevance | Useful for ultrarare diseases with sparse curated annotation |
| **Phen2Gene**[^phen2gene] | Quick HPO-to-gene scoring; useful as a rapid first-pass |
| **Xrare, GeneMatcher Phen2Gene** | Alternative scoring approaches; less widely used |

For most clinical pipelines the answer is **Exomiser with PhenIX and HiPhive priorities**, with **LIRICAL** as a transparent corroborator. Run both; investigate where they disagree.

```bash
# Exomiser example — runs the entire pipeline
java -jar exomiser-cli-13.3.0.jar \
  --analysis trio_analysis.yml
```

The YAML specifies the VCF, the proband HPO set, the inheritance modes to consider, the prioritisers to run, and the output formats. The result is a ranked list of (gene, variant, score) tuples for clinical review.

## CMA — the baseline chromosomal microarray

Despite the move to sequencing, **chromosomal microarray (CMA)** remains a first-tier test for unexplained developmental delay and congenital anomalies, recommended by the ACMG[^miller_2010]. CMA detects copy-number variants down to ~100 kb and uniparental disomy. WES alone misses most of these (and even WGS struggles below 1 kb without long reads — see [Structural variants](structural-variants.md)).

A modern rare-disease workup is CMA + trio WES/WGS in series or in parallel; "negative on both" remains common.

## The diagnostic odyssey

A patient's path from first symptom to genetic diagnosis is, on average, **5-7 years** and crosses several specialists, multiple genetic tests, and dozens of differential diagnoses. The Wright et al.[^wright_2018] (DDD), Clark et al.[^clark_2018], and 100,000 Genomes Project[^100kgp] papers established the canonical success rates:

| Test | Approximate diagnostic yield |
| --- | --- |
| **Single-gene panel** (well-targeted) | 30-50% (when the phenotype is highly specific) |
| **Chromosomal microarray** | 15-20% in unexplained developmental delay |
| **Whole-exome sequencing** (singleton) | 20-25% |
| **Trio WES** | 30-40% |
| **Trio WGS** | 35-45% (modest WES uplift, mostly from non-coding and SVs) |
| **Trio WGS + RNA-seq + methylation + long-read** | 50-60% |
| **iterative re-analysis after 1-2 years** | +5-15% (gene-disease curation advances) |

The "negative WES" patient is not finished. RNA-seq for splice-disrupting and expression-altering variants, methylation arrays for imprinting and epigenetic syndromes, optical mapping for SVs, and long-read sequencing for repeat expansions and complex events are the second-tier work-up. Re-analysis after the gene-disease knowledge base has advanced adds another 5-15% yield.

### RNA-seq for splice-altering variants

Cummings et al.[^cummings_2017] established that muscle RNA-seq diagnoses ~35% of previously WES-negative rare neuromuscular disease — predominantly through detection of splice-disrupting variants invisible to coding-only analysis. The pattern has generalised: RNA-seq from an accessible affected tissue (fibroblast, muscle, blood) reveals aberrant splicing events, allele-specific expression, and gene-expression outliers. The Tier-2 splice-aware diagnostic pipeline is now standard at major centres (Yepez et al.[^yepez_2022]; DROP framework[^drop]).

## MatchMaker Exchange

For ultrarare diseases the diagnostic problem is genetic: only a handful of patients worldwide may carry a variant in the same gene. **MatchMaker Exchange (MME)**[^mme] is a federated network of databases (GeneMatcher, MyGene2, DECIPHER, PhenomeCentral, Matchbox, RD-Connect GPAP) where clinicians submit anonymised gene + phenotype profiles. Cross-matches across databases enable cohort-building from globally distributed singletons — the path from "one patient with a candidate variant in gene X" to "a published case series of 12 patients with overlapping phenotypes".

A typical MME workflow: clinician submits via GeneMatcher; periodic notifications alert when a match arises in another node; matched clinicians coordinate directly. The result has been the rapid characterisation of dozens of novel genetic syndromes since 2015.

## A practical trio pipeline

```bash
# 1. Per-sample BAMs, joint-genotyped with GATK or GLnexus
# (See variant-calling.md for the per-sample side)

gatk GenotypeGVCFs \
  -R GRCh38.fa \
  -V proband.g.vcf.gz -V father.g.vcf.gz -V mother.g.vcf.gz \
  -O trio.vcf.gz

# 2. Annotate Mendel violations
gatk VariantAnnotator \
  -R GRCh38.fa -V trio.vcf.gz \
  --resource:trio trio.vcf.gz \
  -A PossibleDeNovo \
  -ped trio.ped \
  -O trio.annot.vcf.gz

# 3. Normalise + decompose
bcftools norm -m -any -f GRCh38.fa trio.annot.vcf.gz -Oz -o trio.norm.vcf.gz
tabix trio.norm.vcf.gz

# 4. Annotate (VEP with the full clinical plugin set — see annotation.md)
vep --input_file trio.norm.vcf.gz --output_file trio.vep.vcf.gz ...

# 5. Slivar — filter rare variants by inheritance pattern
slivar expr --vcf trio.vep.vcf.gz --ped trio.ped \
  --js slivar-functions.js \
  --pass-only \
  --info 'INFO.gnomad_popmax_af < 0.001 && INFO.impactful' \
  --trio 'denovo:fam.proband.GQ > 20 && fam.proband.AB > 0.25 && kid.AD[1] > 5
          && fam.dad.AD[1] == 0 && fam.mom.AD[1] == 0' \
  --trio 'recessive:fam.proband.HOM_ALT && fam.dad.HET && fam.mom.HET' \
  --pass-only -o trio.candidates.vcf

# 6. Exomiser with HPO phenotype set
java -jar exomiser-cli-13.3.0.jar --analysis exomiser_analysis.yml
```

The output is a ranked candidate list, typically 1-10 variants for clinical review. The reviewer applies the ACMG/AMP framework ([Variant interpretation](interpretation.md)) to assign a tier, then drafts the report.

## Re-analysis

A rare-disease lab should have a defined re-analysis policy. Variants reclassified upward (LB to VUS to LP) over time generate patient re-contact obligations; conversely, novel gene-disease associations published since the initial report may explain a previously negative case. The published yield from systematic re-analysis is 5-15% of previously unsolved cases per cycle. The Solve-RD consortium[^solve_rd] and the 100,000 Genomes Project re-analysis pipelines have established re-analysis as standard practice in mature programmes.

## Pitfalls

- **Forgetting trio PED file at joint-genotyping.** Without the pedigree, GATK can't compute Mendel violations and slivar can't filter by inheritance.
- **Filtering too aggressively on AF.** A `popmax < 0.0001` filter excludes some plausible recessive candidates (where AF can sit between 0.001 and 0.01 in the carrier population). Tune by inheritance pattern, not globally.
- **De novo from incomplete trios.** Without both parents, "looks de novo" calls are mostly noise. Document that the case is a singleton.
- **HPO phenotype set too small.** Three HPO terms is not enough for Exomiser to discriminate; aim for 10-30 well-chosen terms that capture the dominant phenotype.
- **HPO phenotype set too generic.** "HP:0001249 — Intellectual disability" matches thousands of conditions. Mix specific (`HP:0008940 — Generalized myoclonic seizures`) with broad terms.
- **Ignoring CMA.** A patient with WES-negative results and unexplained developmental delay needs a CMA if not already done; large CNVs are still under-detected in WES pipelines.
- **Trusting an automated ACMG-rule firing without curation.** The candidate list from Exomiser is a *prioritisation*; the classification is the curator's call.
- **Not flagging incidental findings.** Variants in the ACMG SF v3.x list (medically actionable secondary findings) need a defined return-of-results policy. Set it before running.

!!! warning "Phenotype drives the result"
    Two labs given the same VCF and the same HPO terms can deliver different conclusions; two labs given the same VCF and *different* HPO terms will deliver substantially different conclusions. The quality of the phenotype list is the quality of the diagnosis. Spend time on it.

## Where AI helps in rare disease

- **HPO term extraction from clinical notes** — LLM-based extractors (ClinPhen, PhenoML, MedLM) save hours of manual curation; verify all extracted terms.
- **Variant prioritisation** — Exomiser, LIRICAL, AMELIE all use learned components; their published F1 on PIPER/Synthea benchmarks beats simple rule-based ranking.
- **Literature triage** — LLMs for first-pass extraction of gene-disease evidence from publications; always verify.
- **Phenotype matching across MME** — language-model embeddings of HPO sets enable better-than-string-match similarity.

What AI does *not* do: replace the clinical geneticist for the final diagnosis. The diagnostic responsibility, the patient communication, and the variant classification rest with the human team.

## References

[^denovogear]: **Ramu A, Noordam MJ, Schwartz RS, et al.** DeNovoGear: de novo indel and point mutation discovery and phasing. *Nat Methods.* 2013;10:985-987. [doi:10.1038/nmeth.2611](https://doi.org/10.1038/nmeth.2611)
[^deeptrio]: **Kolesnikov A, Goel S, Nattestad M, et al.** DeepTrio: variant calling in families improves variant detection. *bioRxiv.* 2021. [doi:10.1101/2021.04.05.438434](https://doi.org/10.1101/2021.04.05.438434)
[^hpo]: **Köhler S, Gargano M, Matentzoglu N, et al.** The Human Phenotype Ontology in 2021. *Nucleic Acids Res.* 2021;49(D1):D1207-D1217. [doi:10.1093/nar/gkaa1043](https://doi.org/10.1093/nar/gkaa1043)
[^exomiser]: **Smedley D, Jacobsen JOB, Jäger M, et al.** Next-generation diagnostics and disease-gene discovery with the Exomiser. *Nat Protoc.* 2015;10:2004-2015. [doi:10.1038/nprot.2015.124](https://doi.org/10.1038/nprot.2015.124)
[^lirical]: **Robinson PN, Ravanmehr V, Jacobsen JOB, et al.** Interpretable clinical genomics with a likelihood ratio paradigm. *Am J Hum Genet.* 2020;107(3):403-417. [doi:10.1016/j.ajhg.2020.06.021](https://doi.org/10.1016/j.ajhg.2020.06.021)
[^amelie]: **Birgmeier J, Haeussler M, Deisseroth CA, et al.** AMELIE speeds Mendelian diagnosis by matching patient phenotype and genotype to primary literature. *Sci Transl Med.* 2020;12(544):eaau9113. [doi:10.1126/scitranslmed.aau9113](https://doi.org/10.1126/scitranslmed.aau9113)
[^phen2gene]: **Zhao M, Havrilla JM, Fang L, et al.** Phen2Gene: rapid phenotype-driven gene prioritization for rare diseases. *NAR Genom Bioinform.* 2020;2(2):lqaa032. [doi:10.1093/nargab/lqaa032](https://doi.org/10.1093/nargab/lqaa032)
[^miller_2010]: **Miller DT, Adam MP, Aradhya S, et al.** Consensus statement: chromosomal microarray is a first-tier clinical diagnostic test for individuals with developmental disabilities or congenital anomalies. *Am J Hum Genet.* 2010;86(5):749-764. [doi:10.1016/j.ajhg.2010.04.006](https://doi.org/10.1016/j.ajhg.2010.04.006)
[^wright_2018]: **Wright CF, McRae JF, Clayton S, et al.** Making new genetic diagnoses with old data: iterative reanalysis and reporting from genome-wide data in 1,133 families with developmental disorders. *Genet Med.* 2018;20(10):1216-1223. [doi:10.1038/gim.2017.246](https://doi.org/10.1038/gim.2017.246)
[^clark_2018]: **Clark MM, Stark Z, Farnaes L, et al.** Meta-analysis of the diagnostic and clinical utility of genome and exome sequencing and chromosomal microarray in children with suspected genetic diseases. *NPJ Genom Med.* 2018;3:16. [doi:10.1038/s41525-018-0053-8](https://doi.org/10.1038/s41525-018-0053-8)
[^100kgp]: **100,000 Genomes Project Pilot Investigators.** 100,000 Genomes Pilot on Rare-Disease Diagnosis in Health Care — Preliminary Report. *N Engl J Med.* 2021;385(20):1868-1880. [doi:10.1056/NEJMoa2035790](https://doi.org/10.1056/NEJMoa2035790)
[^cummings_2017]: **Cummings BB, Marshall JL, Tukiainen T, et al.** Improving genetic diagnosis in Mendelian disease with transcriptome sequencing. *Sci Transl Med.* 2017;9(386):eaal5209. [doi:10.1126/scitranslmed.aal5209](https://doi.org/10.1126/scitranslmed.aal5209)
[^yepez_2022]: **Yépez VA, Gusic M, Kopajtich R, et al.** Clinical implementation of RNA sequencing for Mendelian disease diagnostics. *Genome Med.* 2022;14:38. [doi:10.1186/s13073-022-01019-9](https://doi.org/10.1186/s13073-022-01019-9)
[^drop]: **Yépez VA, Mertes C, Müller MF, et al.** Detection of aberrant gene expression events in RNA sequencing data. *Nat Protoc.* 2021;16:1276-1296. [doi:10.1038/s41596-020-00462-5](https://doi.org/10.1038/s41596-020-00462-5)
[^mme]: **Philippakis AA, Azzariti DR, Beltran S, et al.** The Matchmaker Exchange: a platform for rare disease gene discovery. *Hum Mutat.* 2015;36(10):915-921. [doi:10.1002/humu.22858](https://doi.org/10.1002/humu.22858)
[^solve_rd]: **Zurek B, Ellwanger K, Vissers LELM, et al.** Solve-RD: systematic Pan-European data sharing and collaborative analysis to solve rare diseases. *Eur J Hum Genet.* 2021;29:1325-1331. [doi:10.1038/s41431-021-00859-0](https://doi.org/10.1038/s41431-021-00859-0)

16. **Miller DT, Lee K, Abul-Husn NS, et al.** ACMG SF v3.2 list for reporting of secondary findings in clinical exome and genome sequencing. *Genet Med.* 2023;25(8):100866. [doi:10.1016/j.gim.2023.100866](https://doi.org/10.1016/j.gim.2023.100866)
17. **Splinter K, Adams DR, Bacino CA, et al.** Effect of genetic diagnosis on patients with previously undiagnosed disease. *N Engl J Med.* 2018;379:2131-2139. [doi:10.1056/NEJMoa1714458](https://doi.org/10.1056/NEJMoa1714458)
18. **Köhler S, Schulz MH, Krawitz P, et al.** Clinical diagnostics in human genetics with semantic similarity searches in ontologies. *Am J Hum Genet.* 2009;85(4):457-464. [doi:10.1016/j.ajhg.2009.09.003](https://doi.org/10.1016/j.ajhg.2009.09.003)

## Where to next

That closes the Genomics section. From here, [Transcriptomics → Bulk RNA-seq](../transcriptomics/bulk-rnaseq.md) is the natural next layer — the second-tier diagnostic for splice-altering variants in rare disease and a research workhorse in its own right.
