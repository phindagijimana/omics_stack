# Variant annotation

> A variant is `(chrom, pos, ref, alt)`. Everything else — gene, protein change, allele frequency, pathogenicity score — is a prediction layered on top, and the layer is not neutral.

A raw VCF contains coordinates and genotypes. To turn it into something a biologist or clinician can act on, every record needs three things: where in the genome it falls (gene, transcript, protein consequence), how often it occurs in the population, and the prediction of effect from the available computational models. That layering is *annotation*, and the choices made at each level — which transcript, which population, which predictor — propagate into every downstream decision.

This chapter assumes variant calling and structural-variant calling are done (see [Variant calling](variant-calling.md) and [Structural variants](structural-variants.md)). The output is a normalised, decomposed VCF; annotation is the next pass.

## The annotation pipeline

```mermaid
flowchart LR
    VCF["VCF (called, normalised)"] --> TX["Transcript consequence<br/>(VEP / snpEff / ANNOVAR)"]
    VCF --> AF["Population frequency<br/>(gnomAD, TOPMed)"]
    VCF --> CLIN["Clinical evidence<br/>(ClinVar, OMIM, HGMD)"]
    VCF --> PRED["Pathogenicity scores<br/>(REVEL, CADD, AlphaMissense, SpliceAI)"]
    VCF --> CONS["Conservation<br/>(PhyloP, GERP)"]
    TX --> ANN["Annotated VCF"]
    AF --> ANN
    CLIN --> ANN
    PRED --> ANN
    CONS --> ANN
    style ANN fill:#cfe,stroke:#444
```

Every column of an annotated VCF is a prediction or a database lookup; the variant itself remains four fields wide.

## Transcript-level annotation: VEP vs snpEff vs ANNOVAR

The three classical engines all do the same job — map a variant to overlapping transcripts, predict the protein consequence, classify it (missense / synonymous / nonsense / frameshift / splice-region). They differ in transcript sources, defaults, and plugin ecosystems.

| Tool | Transcript source | Strengths | Notes |
| --- | --- | --- | --- |
| **Ensembl VEP**[^vep] | Ensembl + RefSeq; plugin system for everything | Most extensible; first-class HGVS; AlphaMissense / SpliceAI plugins maintained | The clinical default for most labs today |
| **snpEff**[^snpeff] | Ensembl, RefSeq, custom GTF | Fast, simple, good HGVS | Lighter ecosystem; common in non-human and microbial pipelines |
| **ANNOVAR**[^annovar] | RefSeq, Ensembl, UCSC | Mature, scriptable, table-output friendly | Licence is academic-only for commercial use; check before deploying |

For clinical reporting the answer is **VEP with the plugin set you need** (AlphaMissense, SpliceAI, REVEL, CADD, Conservation, LOEUF, gnomAD constraint). Snpeff is the lighter alternative when you are not in a clinical pipeline.

### MANE Select — pick one transcript

A single gene has many transcripts. Different annotators may pick different *representative* transcripts, producing inconsistent c./p. nomenclature across reports. The community fix is the **MANE Select**[^mane] (Matched Annotation from NCBI and EMBL-EBI) set: one Ensembl + one RefSeq transcript per gene, chosen jointly. Where a MANE Select transcript exists, use it. Where it doesn't (a small minority of genes), document the chosen transcript explicitly.

VEP flag: `--mane`. The `MANE_SELECT` column in the output lets you filter to the canonical representation in one step.

## Population frequencies

Allele frequency is the single most powerful filter in rare-disease and clinical interpretation. The principle: a variant common in the general population is unlikely to cause a rare disease.

| Resource | Population | Notes |
| --- | --- | --- |
| **gnomAD v4**[^gnomad] | ~807,000 exomes + WGS, multi-ancestry | The default population reference; v4 doubled the exome cohort over v2 |
| **TOPMed Bravo**[^topmed] | ~133,000 WGS | Strong non-European representation; allele counts only, no genotypes |
| **ALFA** (dbSNP) | Multi-cohort aggregation | Useful when gnomAD lacks coverage |
| **UK Biobank** | ~500,000 WGS (DRAGEN re-call) | British-ancestry skew; available via DNAnexus / RAP |
| **All of Us** | Growing US cohort with consent for re-contact | Increasingly central for US clinical genomics |

gnomAD's per-population AF, popmax (highest AF across populations), and constraint metrics (pLI, LOEUF, mis_z) are the workhorses of variant filtering. Annotate them all; filter on popmax rather than overall AF (a variant common in one population is presumptively non-pathogenic for a disease in that population).

A pragmatic threshold for autosomal-dominant adult-onset disease is `popmax_AF < 0.0001`; for autosomal-recessive, `< 0.01`. These are guidelines (ACMG/AMP BA1 / BS1 — see [Variant interpretation](interpretation.md)) — calibrate against the prevalence of the disease.

## Clinical evidence

| Resource | What it is | Caveats |
| --- | --- | --- |
| **ClinVar**[^clinvar] | NCBI-hosted clinical interpretations submitted by labs | Free, indispensable; quality varies — filter by review status (`star`) |
| **OMIM** | Curated gene-disease catalogue | Free for read; the gene-phenotype reference |
| **HGMD Professional** | Commercial mutation database | Comprehensive historic literature mining; subscription required |
| **DECIPHER** | Patient phenotypes + variants for rare disease | Free, browse-only without authorisation |
| **LOVD** | Locus-specific databases | Variable quality; gene-by-gene |

The minimum for clinical work is ClinVar (every variant gets a ClinVar lookup) plus OMIM (every gene gets a phenotype map). Filter ClinVar by `CLNREVSTAT` — the four-star scale runs from "no assertion" through "expert panel" / "practice guideline"; many clinical labs only count three-star (multiple submitters, no conflicts) and above as actionable evidence on its own.

## Pathogenicity prediction

The interesting layer. Computational predictors estimate whether a missense (or splice-region) variant is likely to disrupt protein function. The field has gone through four generations:

1. **First wave** — sequence-only physicochemical (SIFT[^sift], PolyPhen-2). Still cited but largely superseded.
2. **Meta-predictors** — combinations of upstream scores (CADD[^cadd], REVEL[^revel]). REVEL is a learned ensemble specifically tuned on rare missense variants; one of the strongest classical scores.
3. **Deep-learning protein models** — AlphaMissense[^alphamissense], ESM-1v[^esm1v], EVE[^eve]. Trained on protein language models or homology-based representations; published F1 on benchmark sets typically beats prior generations.
4. **Multimodal** — PrimateAI-3D[^primateai], CPT — incorporate 3D structure plus evolutionary constraint.

| Score | Best for | Range / interpretation |
| --- | --- | --- |
| **REVEL** | Missense, rare disease | 0-1; >= 0.75 commonly used as PP3-supporting |
| **CADD (PHRED)** | Any variant class | Higher = more deleterious; >= 20 = top 1%; broad but not class-specific |
| **AlphaMissense** | Missense | Calibrated; "likely_pathogenic" / "likely_benign" / "ambiguous" labels |
| **ESM-1v** | Missense, protein function | Zero-shot; useful for variants in proteins with no curated data |
| **EVE** | Missense | Strong on disease-relevant proteins where MSA depth is high |
| **PrimateAI-3D** | Missense | Trained on common primate variants as benign; reduces ancestry bias |

For 2026-era clinical practice the recommendation is to annotate **all of** REVEL + AlphaMissense + CADD; use REVEL as the canonical score for ACMG/AMP PP3/BP4 criteria as the recent ClinGen SVI working-group refinements specify[^pejaver_2022], and use AlphaMissense as a corroborating signal. Never rely on a single score.

### Splice scores

Missense scoring leaves a hole: synonymous and intronic variants that disrupt splicing. Two predictors dominate:

| Score | Notes |
| --- | --- |
| **SpliceAI**[^spliceai] | Deep CNN; outputs delta-scores for acceptor / donor gain / loss at each position; clinical default |
| **MMSplice**[^mmsplice] | Modular deep model; useful for tissue-specific splicing |
| **Pangolin** | Recent improvement on SpliceAI for cross-species splicing |

Threshold: SpliceAI delta-score >= 0.2 is "possible splice impact", >= 0.5 is "likely". Anything >= 0.5 in a splice region almost always warrants confirmatory RNA-seq (see [Rare disease](rare-disease.md)).

## Conservation

Conservation scores quantify how unchanged a position is across evolutionary time — a strong prior for functional importance.

| Score | Source | Notes |
| --- | --- | --- |
| **PhyloP**[^phylop] | 100-way vertebrate alignment | Per-base; positive = conserved |
| **GERP++**[^gerp] | 35-way mammalian | Rejected-substitution score |
| **phastCons** | HMM-based conservation segments | Useful for regulatory regions |

For coding variants the deep-learning scores have largely subsumed conservation as a stand-alone evidence type. Conservation remains important for non-coding interpretation, where pathogenicity models are weaker.

## Putting it together with vcfanno or slivar

You typically need many of the above annotations in one VCF. Running each tool separately and trying to merge the output VCFs leads to header chaos. Two tools solve this cleanly:

- **vcfanno**[^vcfanno] — TOML-configured, annotates a query VCF from a list of source VCFs / BEDs in one pass. Production-grade.
- **slivar**[^slivar] — adds gnomAD allele frequencies + ClinVar + custom filters with a JavaScript-like DSL; widely used in trio analysis.

A minimal `vcfanno` config:

```toml
[[annotation]]
file = "gnomad.exomes.v4.0.sites.vcf.gz"
fields = ["AF", "AF_popmax", "nhomalt"]
ops = ["self", "self", "self"]

[[annotation]]
file = "clinvar.vcf.gz"
fields = ["CLNSIG", "CLNREVSTAT", "CLNDN"]
ops = ["self", "self", "self"]

[[annotation]]
file = "AlphaMissense_hg38.tsv.gz"
columns = [10, 11]
names = ["AM_score", "AM_class"]
ops = ["self", "self"]
```

```bash
vcfanno -p 8 conf.toml sample.vcf.gz | bgzip > sample.annotated.vcf.gz
tabix -p vcf sample.annotated.vcf.gz
```

## A practical recipe: VEP with the clinical plugin set

```bash
vep \
  --input_file sample.vcf.gz \
  --output_file sample.vep.vcf.gz \
  --vcf --compress_output bgzip \
  --species homo_sapiens --assembly GRCh38 \
  --cache --offline --dir_cache /data/vep_cache \
  --fasta GRCh38.fa \
  --mane --hgvs --canonical --symbol --biotype \
  --pick_allele --pick_order mane_select,canonical,appris \
  --af --af_gnomad --af_gnomadg \
  --plugin AlphaMissense,file=AlphaMissense_hg38.tsv.gz \
  --plugin SpliceAI,snv=spliceai_scores.raw.snv.hg38.vcf.gz,indel=spliceai_scores.raw.indel.hg38.vcf.gz \
  --plugin REVEL,file=new_tabbed_revel.tsv.gz \
  --plugin CADD,file=whole_genome_SNVs.tsv.gz,file=gnomad.genomes.r4.0.indel.tsv.gz \
  --plugin Conservation,file=phylop_100way.bw \
  --custom clinvar.vcf.gz,ClinVar,vcf,exact,0,CLNSIG,CLNREVSTAT,CLNDN \
  --fork 8
```

The output is a VCF with `CSQ` INFO containing pipe-delimited annotations. Parse with `bcftools +split-vep` or with pysam in a downstream script.

For the equivalent in snpEff plus snpSift the pattern is the same — annotate transcript consequence with `snpEff`, then layer `snpSift annotate` calls for each external source.

## Pitfalls

- **Forgetting normalisation.** `chr1 100 A AT` and `chr1 99 . TA` are the same insertion; without `bcftools norm -m -any -f ref.fa` the ClinVar lookup misses.
- **Mixing transcript sources.** A variant annotated against Ensembl 110 and a paper citing RefSeq 2018 may report different p. positions. Always pin Ensembl release + RefSeq version + MANE version in the report.
- **Filtering on `AF < 0.01` globally.** AF in the wrong subpopulation is misleading. Use `popmax` and document which populations were excluded (gnomAD's `oth` group has small N; some labs filter it out of popmax).
- **Using AlphaMissense as a classifier.** It outputs a calibrated label, but ACMG/AMP rules treat it as *one piece of evidence*, not the verdict. See [Variant interpretation](interpretation.md).
- **Trusting REVEL on indels.** REVEL is a missense-only score; some pipelines silently zero it out for indels, others propagate `NA`. Know what your VCF's empty field means.
- **Annotating against a non-matching genome build.** GRCh37 VEP on a GRCh38 VCF emits silently nonsensical consequences. The build mismatch is rarely error-checked.
- **Treating a VUS as benign.** Lack of evidence is not evidence of benignity; pathogenicity predictors give scores, not licences to ignore.

!!! tip "One annotated VCF, many reports"
    Maintain a single canonical annotated VCF per cohort, version-pinned. Downstream reports (clinical, research, GWAS) all read from it. This avoids the situation where a re-run two months later gives different annotations because a database silently updated.

## Non-coding annotation

Coding annotation is mostly solved. Non-coding annotation — regulatory variants, eQTLs, TFBS disruption — is not. The state of the art:

- **ENCODE / Roadmap epigenomics** — chromatin state, DNase hypersensitivity, ChIP-seq.
- **GTEx** — tissue-specific eQTLs.
- **DeepSEA / Enformer** — deep learning models predicting regulatory activity from sequence.
- **FANTOM5** — promoter / enhancer atlas.

For most clinical pipelines, non-coding annotation is a low-confidence overlay rather than a primary scoring input. See [Foundation models](../ai/foundation-models.md) for the DNA-language-model approach that is closing this gap.

## References

[^vep]: **McLaren W, Gil L, Hunt SE, et al.** The Ensembl Variant Effect Predictor. *Genome Biol.* 2016;17:122. [doi:10.1186/s13059-016-0974-4](https://doi.org/10.1186/s13059-016-0974-4)
[^snpeff]: **Cingolani P, Platts A, Wang LL, et al.** A program for annotating and predicting the effects of single nucleotide polymorphisms, SnpEff. *Fly.* 2012;6(2):80-92. [doi:10.4161/fly.19695](https://doi.org/10.4161/fly.19695)
[^annovar]: **Wang K, Li M, Hakonarson H.** ANNOVAR: functional annotation of genetic variants from high-throughput sequencing data. *Nucleic Acids Res.* 2010;38(16):e164. [doi:10.1093/nar/gkq603](https://doi.org/10.1093/nar/gkq603)
[^mane]: **Morales J, Pujar S, Loveland JE, et al.** A joint NCBI and EMBL-EBI transcript set for clinical genomics and research. *Nature.* 2022;604:310-315. [doi:10.1038/s41586-022-04558-8](https://doi.org/10.1038/s41586-022-04558-8)
[^gnomad]: **Karczewski KJ, Francioli LC, Tiao G, et al.** The mutational constraint spectrum quantified from variation in 141,456 humans. *Nature.* 2020;581:434-443. [doi:10.1038/s41586-020-2308-7](https://doi.org/10.1038/s41586-020-2308-7)
[^topmed]: **Taliun D, Harris DN, Kessler MD, et al.** Sequencing of 53,831 diverse genomes from the NHLBI TOPMed Program. *Nature.* 2021;590:290-299. [doi:10.1038/s41586-021-03205-y](https://doi.org/10.1038/s41586-021-03205-y)
[^clinvar]: **Landrum MJ, Lee JM, Benson M, et al.** ClinVar: improving access to variant interpretations and supporting evidence. *Nucleic Acids Res.* 2018;46(D1):D1062-D1067. [doi:10.1093/nar/gkx1153](https://doi.org/10.1093/nar/gkx1153)
[^sift]: **Vaser R, Adusumalli S, Leng SN, Sikic M, Ng PC.** SIFT missense predictions for genomes. *Nat Protoc.* 2016;11:1-9. [doi:10.1038/nprot.2015.123](https://doi.org/10.1038/nprot.2015.123)
[^cadd]: **Rentzsch P, Witten D, Cooper GM, Shendure J, Kircher M.** CADD: predicting the deleteriousness of variants throughout the human genome. *Nucleic Acids Res.* 2019;47(D1):D886-D894. [doi:10.1093/nar/gky1016](https://doi.org/10.1093/nar/gky1016)
[^revel]: **Ioannidis NM, Rothstein JH, Pejaver V, et al.** REVEL: an ensemble method for predicting the pathogenicity of rare missense variants. *Am J Hum Genet.* 2016;99(4):877-885. [doi:10.1016/j.ajhg.2016.08.016](https://doi.org/10.1016/j.ajhg.2016.08.016)
[^alphamissense]: **Cheng J, Novati G, Pan J, et al.** Accurate proteome-wide missense variant effect prediction with AlphaMissense. *Science.* 2023;381(6664):eadg7492. [doi:10.1126/science.adg7492](https://doi.org/10.1126/science.adg7492)
[^esm1v]: **Meier J, Rao R, Verkuil R, Liu J, Sercu T, Rives A.** Language models enable zero-shot prediction of the effects of mutations on protein function. *NeurIPS.* 2021. [pdf](https://proceedings.neurips.cc/paper/2021/hash/f51338d736f95dd42427296047067694-Abstract.html)
[^eve]: **Frazer J, Notin P, Dias M, et al.** Disease variant prediction with deep generative models of evolutionary data. *Nature.* 2021;599:91-95. [doi:10.1038/s41586-021-04043-8](https://doi.org/10.1038/s41586-021-04043-8)
[^primateai]: **Gao H, Hamp T, Ede J, et al.** The landscape of tolerated genetic variation in humans and primates. *Science.* 2023;380(6648):eabn8197. [doi:10.1126/science.abn8197](https://doi.org/10.1126/science.abn8197)
[^pejaver_2022]: **Pejaver V, Byrne AB, Feng B-J, et al.** Calibration of computational tools for missense variant pathogenicity classification and ClinGen recommendations for PP3/BP4 criteria. *Am J Hum Genet.* 2022;109(12):2163-2177. [doi:10.1016/j.ajhg.2022.10.013](https://doi.org/10.1016/j.ajhg.2022.10.013)
[^spliceai]: **Jaganathan K, Kyriazopoulou Panagiotopoulou S, McRae JF, et al.** Predicting splicing from primary sequence with deep learning. *Cell.* 2019;176(3):535-548. [doi:10.1016/j.cell.2018.12.015](https://doi.org/10.1016/j.cell.2018.12.015)
[^mmsplice]: **Cheng J, Nguyen TYD, Cygan KJ, et al.** MMSplice: modular modeling improves the predictions of genetic variant effects on splicing. *Genome Biol.* 2019;20:48. [doi:10.1186/s13059-019-1653-z](https://doi.org/10.1186/s13059-019-1653-z)
[^phylop]: **Pollard KS, Hubisz MJ, Rosenbloom KR, Siepel A.** Detection of nonneutral substitution rates on mammalian phylogenies. *Genome Res.* 2010;20(1):110-121. [doi:10.1101/gr.097857.109](https://doi.org/10.1101/gr.097857.109)
[^gerp]: **Davydov EV, Goode DL, Sirota M, Cooper GM, Sidow A, Batzoglou S.** Identifying a high fraction of the human genome to be under selective constraint using GERP++. *PLoS Comput Biol.* 2010;6(12):e1001025. [doi:10.1371/journal.pcbi.1001025](https://doi.org/10.1371/journal.pcbi.1001025)
[^vcfanno]: **Pedersen BS, Layer RM, Quinlan AR.** Vcfanno: fast, flexible annotation of genetic variants. *Genome Biol.* 2016;17:118. [doi:10.1186/s13059-016-0973-5](https://doi.org/10.1186/s13059-016-0973-5)
[^slivar]: **Pedersen BS, Brown JM, Dashnow H, et al.** Effective variant filtering and expected candidate variant yield in studies of rare human disease. *NPJ Genom Med.* 2021;6:60. [doi:10.1038/s41525-021-00227-3](https://doi.org/10.1038/s41525-021-00227-3)

## Where to next

[Variant interpretation (ACMG/AMP)](interpretation.md) — once a variant is annotated, the framework that converts the annotations into a clinical classification.
