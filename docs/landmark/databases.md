# Variant & gene databases

> The clinical-knowledge graphs every interpretation pipeline taps. What each one curates, how to query it, when it is the right authority.

This page is a reference catalogue. Each entry: *scope · query interface · citation · use case*.

## Population frequencies

### gnomAD

- **Scope.** Aggregated allele frequencies from 807,162 exomes + genomes (v4.1, 2024) across populations. Constraint metrics (pLI, LOEUF, MisZ) per gene. SV catalogue (gnomAD-SV).
- **Query.** [gnomad.broadinstitute.org](https://gnomad.broadinstitute.org/), Hail tables, browser, REST API.
- **Citation.** Karczewski et al., *Nature* 2020[^gnomad]; Chen et al., *Nature* 2024[^gnomad4].
- **Use it for.** Filtering common variants in rare-disease pipelines; gene-level intolerance scores; ancestry-stratified AFs.

### TOPMed (Bravo)

- **Scope.** 132,345 WGS samples across diverse US populations.
- **Query.** [bravo.sph.umich.edu](https://bravo.sph.umich.edu/).
- **Citation.** Taliun et al., *Nature* 2021[^topmed].
- **Use it for.** Higher-frequency variant filtering complementary to gnomAD; better representation of African and Hispanic ancestry.

### dbSNP

- **Scope.** NCBI catalogue of short variations (SNVs + small indels). Build 156 has > 1B variants.
- **Query.** [ncbi.nlm.nih.gov/snp](https://www.ncbi.nlm.nih.gov/snp/); VCF distribution.
- **Citation.** Sherry et al., *Nucleic Acids Res.* 2001[^dbsnp].
- **Use it for.** rsID assignment, cross-database linkage. *Not* a primary frequency source post-gnomAD.

### dbVar

- **Scope.** NCBI catalogue of structural variation (≥ 50 bp). Sister to dbSNP.
- **Query.** [ncbi.nlm.nih.gov/dbvar](https://www.ncbi.nlm.nih.gov/dbvar/).
- **Use it for.** Cross-referencing SV calls, population SV frequencies.

## Clinical variant interpretation

### ClinVar

- **Scope.** Submitter-curated variant clinical significance. 4.7M+ records, hundreds of submitters, monthly releases.
- **Query.** [ncbi.nlm.nih.gov/clinvar](https://www.ncbi.nlm.nih.gov/clinvar/); VCF, XML, REST.
- **Citation.** Landrum et al., *Nucleic Acids Res.* 2020[^clinvar].
- **Use it for.** Known clinically-relevant variants, conflicting interpretation flags, submitter-tracking. Always note review status (1-4 stars).

### ClinGen

- **Scope.** Expert-curated gene-disease relationships, dosage sensitivity, ACMG/AMP rule refinements (PVS1, PP3/BP4, PS3/BS3, PM2, etc.). Variant Curation Expert Panels (VCEPs).
- **Query.** [clinicalgenome.org](https://clinicalgenome.org); ClinGen Allele Registry; CIViC integration.
- **Citation.** Rehm et al., *N Engl J Med* 2015[^clingen]; Pejaver et al., *Am J Hum Genet* 2022 PP3/BP4 calibration[^pejaver].
- **Use it for.** The gold standard for variant classification rule-set refinement and for "is this gene actually associated with disease?".

### OMIM

- **Scope.** Online Mendelian Inheritance in Man — gene–phenotype catalogue. ~17,000 phenotypes, ~17,000 genes.
- **Query.** [omim.org](https://www.omim.org/) (license required for bulk download).
- **Citation.** Amberger et al., *Nucleic Acids Res.* 2019[^omim].
- **Use it for.** Gene-phenotype mapping, mode of inheritance, foundational disease annotation. The single most-cited clinical-genetics resource.

### HGMD

- **Scope.** Human Gene Mutation Database — commercial, professional version is far more complete than public.
- **Query.** [hgmd.cf.ac.uk](http://www.hgmd.cf.ac.uk/) (commercial license).
- **Citation.** Stenson et al., *Hum Genet* 2017[^hgmd].
- **Use it for.** Comprehensive published disease-mutation catalogue in commercial labs; public version is years out of date.

### DECIPHER

- **Scope.** Phenotype-linked rare-disease variants (CNVs + SNVs). Mostly paediatric.
- **Query.** [decipher.sanger.ac.uk](https://decipher.sanger.ac.uk/).
- **Citation.** Firth et al., *Am J Hum Genet* 2009[^decipher].
- **Use it for.** Rare CNV interpretation; sharing of de-identified candidate variants between centres.

### Orphanet

- **Scope.** Rare-disease classification, gene-disease relationships, prevalence, ORPHAcodes.
- **Query.** [orpha.net](https://www.orpha.net/).
- **Use it for.** Rare-disease phenotype standardisation; ICD-11 mapping.

### GeneReviews

- **Scope.** Disease-by-disease expert reviews — diagnostic criteria, genetic counselling, management.
- **Query.** [ncbi.nlm.nih.gov/books/NBK1116](https://www.ncbi.nlm.nih.gov/books/NBK1116/).
- **Use it for.** Clinical context once a candidate gene is identified.

## Cancer variant databases

### COSMIC

- **Scope.** Catalogue of Somatic Mutations in Cancer. 12M+ coding mutations, 16K+ samples, mutational signatures, cancer gene census.
- **Query.** [cancer.sanger.ac.uk/cosmic](https://cancer.sanger.ac.uk/cosmic) (academic license).
- **Citation.** Tate et al., *Nucleic Acids Res.* 2019[^cosmic].
- **Use it for.** Somatic variant annotation, signature catalogues (SBS, ID, DBS, CN, SV), Cancer Gene Census driver list.

### OncoKB

- **Scope.** Memorial Sloan Kettering's precision-oncology knowledge base. Variant-level therapeutic / diagnostic / prognostic levels of evidence.
- **Query.** [oncokb.org](https://www.oncokb.org); REST API; license for clinical use.
- **Citation.** Chakravarty et al., *JCO Precis Oncol* 2017[^oncokb].
- **Use it for.** Annotated FDA-approved + investigational therapies per variant; AMP/ASCO/CAP tier mapping.

### CIViC

- **Scope.** Crowdsourced + curator-reviewed clinical interpretation of cancer variants. Free + open.
- **Query.** [civicdb.org](https://civicdb.org); REST API; CWL annotation pipeline.
- **Citation.** Griffith et al., *Nat Genet* 2017[^civic].
- **Use it for.** Open community-curated equivalent to OncoKB; transparent provenance.

### JAX-CKB

- **Scope.** Jackson Lab Clinical Knowledgebase. Tumour-board-style precision oncology curation.
- **Query.** [ckb.jax.org](https://ckb.jax.org/) (subscription).
- **Use it for.** Commercial-grade clinical-trial linkage in tumour-board workflows.

### My Cancer Genome

- **Scope.** Disease- and variant-centred precision-oncology content, Vanderbilt-led.
- **Query.** [mycancergenome.org](https://www.mycancergenome.org/).
- **Use it for.** Patient-facing oncology explainers; supplementary curation.

## Pharmacogenomics

### PharmGKB

- **Scope.** Drug-gene interactions, dosing guidance, allele definitions.
- **Query.** [pharmgkb.org](https://www.pharmgkb.org/).
- **Citation.** Whirl-Carrillo et al., *Clin Pharmacol Ther* 2021[^pharmgkb].
- **Use it for.** Star-allele definitions (CYP2D6, CYP2C19), PGx report drafting.

### CPIC

- **Scope.** Clinical Pharmacogenetics Implementation Consortium — peer-reviewed dosing guidelines.
- **Query.** [cpicpgx.org](https://cpicpgx.org/).
- **Use it for.** Authoritative dosing recommendations referenced in PGx clinical reports.

## Pathway and gene-set databases

### Reactome

- **Scope.** Manually-curated pathway database. ~2,500 pathways, ~14,000 reactions.
- **Query.** [reactome.org](https://reactome.org/); REST; ReactomePA in R.
- **Citation.** Gillespie et al., *Nucleic Acids Res.* 2022[^reactome].
- **Use it for.** Gene-set enrichment, pathway diagrams in papers.

### KEGG

- **Scope.** Pathway maps + module + disease + drug. Commercial license for bulk use; web-API free.
- **Query.** [kegg.jp](https://www.kegg.jp/); REST.
- **Citation.** Kanehisa et al., *Nucleic Acids Res.* 2023[^kegg].
- **Use it for.** Metabolism, signalling, disease maps; ubiquitous in legacy code; still the default in many tools.

### MSigDB

- **Scope.** Molecular Signatures Database — Hallmark (50 curated), C1–C8 collections.
- **Query.** [gsea-msigdb.org](https://www.gsea-msigdb.org/).
- **Citation.** Liberzon et al., *Cell Syst* 2015[^msigdb].
- **Use it for.** GSEA / fgsea / Camera input; the canonical gene-set library.

### WikiPathways

- **Scope.** Open community pathway database.
- **Query.** [wikipathways.org](https://www.wikipathways.org/).
- **Use it for.** Open alternative to Reactome / KEGG; community-curated content.

### BioCyc / MetaCyc

- **Scope.** Metabolic pathways across organisms.
- **Query.** [biocyc.org](https://biocyc.org/).
- **Use it for.** Metabolomics pathway analysis (especially with mummichog).

## Protein and structure

### UniProt

- **Scope.** Universal protein resource. SwissProt (manually reviewed, ~570K) + TrEMBL (~250M).
- **Query.** [uniprot.org](https://www.uniprot.org/); REST; sequence + features + cross-refs.
- **Citation.** UniProt Consortium, *Nucleic Acids Res.* 2023[^uniprot].
- **Use it for.** Canonical protein sequences, domain annotations, PTM sites, cross-database keys.

### PDB

- **Scope.** Protein Data Bank — experimentally-determined structures.
- **Query.** [rcsb.org](https://www.rcsb.org/); PDBe; PDBj.
- **Citation.** Berman et al., *Nucleic Acids Res.* 2000[^pdb].
- **Use it for.** Experimental structures for structural-biology and structural-variant interpretation.

### AlphaFold Protein Structure Database

- **Scope.** AlphaFold-2 predictions for 214M+ UniProt sequences.
- **Query.** [alphafold.ebi.ac.uk](https://alphafold.ebi.ac.uk/).
- **Citation.** Varadi et al., *Nucleic Acids Res.* 2022[^afdb].
- **Use it for.** Almost every "what does this protein look like" question pre-AlphaFold-3.

### InterPro / Pfam

- **Scope.** Protein domains and families.
- **Query.** [ebi.ac.uk/interpro](https://www.ebi.ac.uk/interpro/).
- **Use it for.** Domain annotation; functional inference from sequence.

## Metabolomics and lipidomics

### HMDB

- **Scope.** Human Metabolome Database. >220K metabolites + experimental MS/NMR spectra.
- **Query.** [hmdb.ca](https://hmdb.ca/).
- **Citation.** Wishart et al., *Nucleic Acids Res.* 2022[^hmdb].
- **Use it for.** Compound identification, pathway annotation, NMR spectral matching.

### MetaboLights / Metabolomics Workbench

- **Scope.** Public metabolomics study deposition.
- **Query.** [ebi.ac.uk/metabolights](https://www.ebi.ac.uk/metabolights/); [metabolomicsworkbench.org](https://www.metabolomicsworkbench.org/).
- **Use it for.** Public metabolomics data discovery and deposition.

### GNPS

- **Scope.** Global Natural Products Social Molecular Networking — community spectral library, molecular networking.
- **Query.** [gnps.ucsd.edu](https://gnps.ucsd.edu/).
- **Citation.** Wang et al., *Nat Biotechnol* 2016[^gnps].
- **Use it for.** Tandem-MS annotation, especially natural products and unknowns.

## Single-cell data discovery

### HCA Data Coordination Platform (DCP)

- **Scope.** Human Cell Atlas raw + processed datasets.
- **Query.** [data.humancellatlas.org](https://data.humancellatlas.org/).
- **Use it for.** Reference single-cell atlases per tissue.

### CELLxGENE

- **Scope.** Curated AnnData single-cell collection (CZI). >100M cells.
- **Query.** [cellxgene.cziscience.com](https://cellxgene.cziscience.com/); the CZ Census API.
- **Citation.** Megill et al., *bioRxiv* 2021[^cellxgene].
- **Use it for.** Reference cell-type embeddings for transfer (CellTypist, scANVI, Symphony).

## How to use this page

Treat it as a lookup: the Genomics / Multi-omics chapters refer back here when they say "annotate with ClinVar" or "filter on gnomAD AF < 1e-4". The links go to the authoritative homepage; the citations are the papers to attach in a methods section.

## References

[^gnomad]: Karczewski KJ, Francioli LC, Tiao G, et al. The mutational constraint spectrum quantified from variation in 141,456 humans. *Nature*. 2020;581:434-443. [doi:10.1038/s41586-020-2308-7](https://doi.org/10.1038/s41586-020-2308-7)
[^gnomad4]: Chen S, Francioli LC, Goodrich JK, et al. A genomic mutational constraint map using variation in 76,156 human genomes. *Nature*. 2024;625:92-100. [doi:10.1038/s41586-023-06045-0](https://doi.org/10.1038/s41586-023-06045-0)
[^topmed]: Taliun D, Harris DN, Kessler MD, et al. Sequencing of 53,831 diverse genomes from the NHLBI TOPMed Program. *Nature*. 2021;590:290-299. [doi:10.1038/s41586-021-03205-y](https://doi.org/10.1038/s41586-021-03205-y)
[^dbsnp]: Sherry ST, Ward MH, Kholodov M, et al. dbSNP: the NCBI database of genetic variation. *Nucleic Acids Res.* 2001;29:308-311. [doi:10.1093/nar/29.1.308](https://doi.org/10.1093/nar/29.1.308)
[^clinvar]: Landrum MJ, Lee JM, Benson M, et al. ClinVar: improvements to accessing data. *Nucleic Acids Res.* 2020;48:D835-D844. [doi:10.1093/nar/gkz972](https://doi.org/10.1093/nar/gkz972)
[^clingen]: Rehm HL, Berg JS, Brooks LD, et al. ClinGen — the Clinical Genome Resource. *N Engl J Med*. 2015;372:2235-2242. [doi:10.1056/NEJMsr1406261](https://doi.org/10.1056/NEJMsr1406261)
[^pejaver]: Pejaver V, Byrne AB, Feng BJ, et al. Calibration of computational tools for missense variant pathogenicity classification and ClinGen recommendations for PP3/BP4 criteria. *Am J Hum Genet*. 2022;109:2163-2177. [doi:10.1016/j.ajhg.2022.10.013](https://doi.org/10.1016/j.ajhg.2022.10.013)
[^omim]: Amberger JS, Bocchini CA, Scott AF, Hamosh A. OMIM.org: leveraging knowledge across phenotype-gene relationships. *Nucleic Acids Res.* 2019;47:D1038-D1043. [doi:10.1093/nar/gky1151](https://doi.org/10.1093/nar/gky1151)
[^hgmd]: Stenson PD, Mort M, Ball EV, et al. The Human Gene Mutation Database: towards a comprehensive repository. *Hum Genet*. 2017;136:665-677. [doi:10.1007/s00439-017-1779-6](https://doi.org/10.1007/s00439-017-1779-6)
[^decipher]: Firth HV, Richards SM, Bevan AP, et al. DECIPHER: Database of Chromosomal Imbalance and Phenotype in Humans Using Ensembl Resources. *Am J Hum Genet.* 2009;84:524-533. [doi:10.1016/j.ajhg.2009.03.010](https://doi.org/10.1016/j.ajhg.2009.03.010)
[^cosmic]: Tate JG, Bamford S, Jubb HC, et al. COSMIC: the Catalogue Of Somatic Mutations In Cancer. *Nucleic Acids Res.* 2019;47:D941-D947. [doi:10.1093/nar/gky1015](https://doi.org/10.1093/nar/gky1015)
[^oncokb]: Chakravarty D, Gao J, Phillips SM, et al. OncoKB: a precision oncology knowledge base. *JCO Precis Oncol*. 2017;2017:PO.17.00011. [doi:10.1200/PO.17.00011](https://doi.org/10.1200/PO.17.00011)
[^civic]: Griffith M, Spies NC, Krysiak K, et al. CIViC is a community knowledgebase for expert crowdsourcing the clinical interpretation of variants in cancer. *Nat Genet*. 2017;49:170-174. [doi:10.1038/ng.3774](https://doi.org/10.1038/ng.3774)
[^pharmgkb]: Whirl-Carrillo M, Huddart R, Gong L, et al. An evidence-based framework for evaluating pharmacogenomics knowledge for personalized medicine. *Clin Pharmacol Ther*. 2021;110:563-572. [doi:10.1002/cpt.2350](https://doi.org/10.1002/cpt.2350)
[^reactome]: Gillespie M, Jassal B, Stephan R, et al. The Reactome pathway knowledgebase 2022. *Nucleic Acids Res.* 2022;50:D687-D692. [doi:10.1093/nar/gkab1028](https://doi.org/10.1093/nar/gkab1028)
[^kegg]: Kanehisa M, Furumichi M, Sato Y, Kawashima M, Ishiguro-Watanabe M. KEGG for taxonomy-based analysis of pathways and genomes. *Nucleic Acids Res.* 2023;51:D587-D592. [doi:10.1093/nar/gkac963](https://doi.org/10.1093/nar/gkac963)
[^msigdb]: Liberzon A, Birger C, Thorvaldsdóttir H, et al. The Molecular Signatures Database Hallmark gene set collection. *Cell Syst.* 2015;1:417-425. [doi:10.1016/j.cels.2015.12.004](https://doi.org/10.1016/j.cels.2015.12.004)
[^uniprot]: UniProt Consortium. UniProt: the Universal Protein Knowledgebase in 2023. *Nucleic Acids Res.* 2023;51:D523-D531. [doi:10.1093/nar/gkac1052](https://doi.org/10.1093/nar/gkac1052)
[^pdb]: Berman HM, Westbrook J, Feng Z, et al. The Protein Data Bank. *Nucleic Acids Res.* 2000;28:235-242. [doi:10.1093/nar/28.1.235](https://doi.org/10.1093/nar/28.1.235)
[^afdb]: Varadi M, Anyango S, Deshpande M, et al. AlphaFold Protein Structure Database. *Nucleic Acids Res.* 2022;50:D439-D444. [doi:10.1093/nar/gkab1061](https://doi.org/10.1093/nar/gkab1061)
[^hmdb]: Wishart DS, Guo A, Oler E, et al. HMDB 5.0: the Human Metabolome Database for 2022. *Nucleic Acids Res.* 2022;50:D622-D631. [doi:10.1093/nar/gkab1062](https://doi.org/10.1093/nar/gkab1062)
[^gnps]: Wang M, Carver JJ, Phelan VV, et al. Sharing and community curation of mass spectrometry data with GNPS. *Nat Biotechnol*. 2016;34:828-837. [doi:10.1038/nbt.3597](https://doi.org/10.1038/nbt.3597)
[^cellxgene]: Megill C, Martin B, Weaver C, et al. cellxgene: a performant, scalable exploration platform for high dimensional sparse matrices. *bioRxiv*. 2021. [doi:10.1101/2021.04.05.438318](https://doi.org/10.1101/2021.04.05.438318)

## Where to next

[Consortia & atlases](consortia.md) — the collaborations that produce most of the data these databases ingest.
