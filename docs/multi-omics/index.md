# Multi-omics

> Combining biological data layers. A disease is rarely explained by only one layer; multi-omics lets you see the system.

Each omics layer sees a different slice of the same biology. **Genomics** tells you what *can* happen. **Transcriptomics** tells you what is *being made*. **Proteomics** tells you what is *present and active*. **Metabolomics** tells you the *downstream chemistry*. **Epigenomics** tells you how the program is *regulated*. **Microbiomics** tells you what *other organisms* are doing inside the patient. **Single-cell** versions of each tell you *which cells* are doing it.

```mermaid
flowchart LR
    DNA[Genomics<br/>DNA, variants] --> RNA
    EPI[Epigenomics<br/>methylation, ATAC, ChIP] --> RNA
    RNA[Transcriptomics<br/>RNA, isoforms] --> PROT
    PROT[Proteomics<br/>protein abundance, PTM] --> META
    META[Metabolomics<br/>metabolites, lipids]
    MIC[Microbiomics<br/>16S, shotgun, metatranscriptomics] --> META
    SC[Single-cell layers<br/>scRNA, scATAC, CITE, spatial] -.-> RNA
    style DNA fill:#e0f0ff,stroke:#444
    style META fill:#fff0e0,stroke:#444
```

*<small>The central dogma extended to multi-omics. Layers above feed forward into layers below; epigenomics and microbiomics modulate the flow. Single-cell versions of each layer cross-cut.</small>*

## Chapters

- **[Proteomics](proteomics.md)** — bottom-up vs top-down mass spectrometry, DDA vs DIA, label-free vs TMT / iTRAQ; MaxQuant / FragPipe / DIA-NN; phospho- and ubiquitin-proteomics; protein structure (AlphaFold) as a bridge to function.
- **[Metabolomics](metabolomics.md)** — targeted vs untargeted; LC-MS, GC-MS, NMR; XCMS / MZmine / MetaboAnalyst; pathway-level interpretation (KEGG, HMDB, MetaCyc).
- **[Epigenomics](epigenomics.md)** — bisulfite sequencing (WGBS, RRBS), EPIC arrays, ATAC-seq, ChIP-seq, CUT&Tag; differential methylation, peak calling, motif discovery.
- **[Microbiomics](microbiomics.md)** — 16S rRNA (DADA2, QIIME2), shotgun metagenomics (MetaPhlAn, Kraken2, HUMAnN), metatranscriptomics, host–microbiome integration.
- **[Integration methods](integration.md)** — concatenation, MOFA+, scVI / totalVI / MultiVI, similarity-network fusion (SNF), DIABLO / mixOmics, graph approaches; when each is the right tool.
- **[Disease subtype discovery](subtype-discovery.md)** — consensus clustering, iCluster, NEMO, subtype-validation pipelines; the classic TCGA / METABRIC / CPTAC playbooks.
- **[Biomarker discovery](biomarker-discovery.md)** — supervised vs unsupervised; feature stability; the "validation cohort" problem; reporting standards (REMARK, STARD); turning a discovered biomarker into a clinical test.

## Two organising questions

Every multi-omics project answers one of two questions:

1. **What goes together?** Group patients (or cells) by shared multi-layer signatures. → [Subtype discovery](subtype-discovery.md), unsupervised integration.
2. **What predicts an outcome?** Build a model from multiple layers that predicts disease, response, or survival. → [Biomarker discovery](biomarker-discovery.md), supervised integration.

The integration *method* you reach for depends on which question you're answering. Treating them the same is the single most common mistake.

## A worked example — cancer subtype discovery

> Two patients are diagnosed with the same cancer histologically. A clinical pipeline says they have "the same disease". A multi-omics analysis may show:
>
> - **Patient A** has a *KRAS G12D* mutation, a high mutational burden, an interferon-γ-active immune signature, and elevated tryptophan-pathway metabolites.
> - **Patient B** has wild-type RAS, low TMB, a senescence-associated secretory phenotype in single-cell RNA, a hypermethylated *CDKN2A* promoter, and a markedly altered gut-microbiome composition.
>
> Same histology. Different biology. Likely different optimal therapy.

The chapters teach the methods for getting from raw data to a story like this — *and* the discipline for not overclaiming it.
