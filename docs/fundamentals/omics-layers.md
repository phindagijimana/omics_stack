# The omics layers

> What each omics modality measures, what it cannot see, and why integration is the whole game.

"Omics" is a suffix, not a method. Each layer samples one stratum of the central dogma at one resolution. None of them is enough alone; their integration is where modern translational research lives.

```mermaid
flowchart TB
    subgraph DNA_layer["DNA layer"]
        G["Genomics<br/>WGS / WES / panel"]
        EPI["Epigenomics<br/>methylation, ATAC, ChIP, Hi-C"]
    end
    subgraph RNA_layer["RNA layer"]
        T["Bulk transcriptomics<br/>RNA-seq, microarray"]
        SC["Single-cell / spatial<br/>scRNA, Visium, Xenium"]
    end
    subgraph PROT_layer["Protein layer"]
        P["Proteomics<br/>LC-MS/MS, DIA, Olink, SomaScan"]
    end
    subgraph MET_layer["Metabolite layer"]
        M["Metabolomics<br/>LC-MS, GC-MS, NMR"]
    end
    subgraph MICRO["Ecosystem"]
        MB["Microbiomics<br/>16S, shotgun, MAGs"]
    end
    G -->|expressed as| T
    T -->|translated to| P
    P -->|catalyses| M
    EPI -.->|modulates| G
    EPI -.->|modulates| T
    SC -.->|resolves cell types within| T
    MB -.->|interacts with host| M
    style G fill:#fff,stroke:#888
    style M fill:#e0fff0,stroke:#444
```

*<small>The omics cascade. DNA is the substrate; epigenetics controls access; RNA is the readout; protein is the doer; metabolites are the consequence. Each layer can be measured in bulk or at single-cell resolution, and microbiomics adds the ecological dimension. Original figure.</small>*

## The cheat sheet

| Layer | What it measures | Unit | Typical assay | Primary file | Reveals | Blind to |
| --- | --- | --- | --- | --- | --- | --- |
| **Genomics** | DNA sequence + structure | Nucleotide | WGS, WES, panel, long-read | FASTQ → BAM → VCF | Germline + somatic variants, SVs, CNVs | Expression, regulation, dynamics |
| **Epigenomics** | Methylation, accessibility, histone marks, 3D | Coverage, signal, contact freq | WGBS, EM-seq, ATAC, ChIP-seq, Hi-C | BED, bedGraph, bigWig, .cool | Regulatory state, chromatin, loops | Transcript output |
| **Bulk transcriptomics** | mRNA abundance | TPM / counts | RNA-seq (PE 150) | FASTQ → BAM → counts.tsv | Expression, splicing, fusions | Cellular heterogeneity |
| **Single-cell / spatial** | Per-cell or per-spot mRNA / accessibility | UMI counts per cell | 10x, Parse, Smart-seq, Visium, Xenium | h5ad / 10x H5 / mtx | Cell types, states, trajectories | Low-abundance transcripts, full isoforms |
| **Proteomics** | Protein abundance + PTMs | Intensity, iBAQ, LFQ | LC-MS/MS DDA / DIA, Olink, SomaScan | mzML, mzIdentML, PG.tsv | Effectors, modifications | mRNA-only species, very low-abundance proteins |
| **Metabolomics** | Small molecules | Peak area, conc. | LC-MS, GC-MS, NMR | mzML, .nmr, MAF | Pathway flux, environment | Causality (most are downstream) |
| **Microbiomics** | Microbial community composition / function | Read counts, ASVs, MAGs | 16S, ITS, shotgun, metaproteomics | FASTQ, BIOM, .qza, .gff | Taxonomy, functional potential | Live vs dead cells, strain-level (16S) |

The right column is the column most papers gloss over. Every layer is blind to something. That is why multi-omics integration ([Integration methods](../multi-omics/integration.md)) is not a nice-to-have.

## Genomics

The DNA layer. The genome of any given somatic cell is, to first order, fixed at conception; you measure it once and re-interpret it for life. WGS reads the whole thing (~30× coverage costs ~$200 at 2026 prices), WES targets the ~1.5% that codes (cheaper, blind to non-coding regulation), gene panels target ~50–500 genes (cheapest, used clinically). Long-read WGS resolves SVs and repeats that short reads miss; see [Sequencing technologies](sequencing.md).

What genomics sees: germline variants you inherited, somatic variants a tumour acquired, structural variants, copy-number changes, repeat expansions, sometimes mosaicism.

What genomics does not see: whether the gene is actually expressed in the relevant tissue, what the protein is doing, how the environment is modulating it.

## Epigenomics

The regulatory layer between genome and expression. Methylation is measured base-by-base (bisulfite-seq, EM-seq, or direct on long-read[^simpsonmod]). Accessibility is measured by ATAC-seq[^atac]. Protein-DNA contact is measured by ChIP-seq, CUT&RUN, or CUT&Tag. 3D conformation is measured by Hi-C and Micro-C.

What epigenomics sees: which regulatory regions are active in which cells, how methylation marks segregate across cell types or disease.

What it does not see: whether the regulatory state actually drives the observed phenotype — most epigenomic studies are correlative.

## Bulk transcriptomics

The first omics modality most labs adopt. A few million reads per sample tell you which genes are on, which are off, and which splice isoforms dominate. Standard pipelines: STAR/HISAT2 → featureCounts, or salmon/kallisto → tximport (see [Bulk RNA-seq](../transcriptomics/bulk-rnaseq.md)).

What it sees: a tissue-averaged expression profile, differential expression between groups, splicing, fusions.

What it does not see: cell-type composition. A "downregulated" gene may simply reflect fewer of the cells that express it.

## Single-cell and spatial

scRNA-seq[^smartseq][^10x] gives you a per-cell expression vector for tens of thousands to millions of cells. You can identify cell types, trajectories, rare populations, and stress-response programmes that bulk hides. Spatial methods (Visium, Visium HD, Xenium, MERSCOPE, CosMx, Stereo-seq) add tissue coordinates so you can see *where* a cell type sits — see [Spatial transcriptomics](../single-cell/spatial.md).

What it sees: cellular heterogeneity, cell-state continua, intercellular signalling, niche-specific programmes.

What it does not see: low-abundance transcripts (high dropout), full-length isoforms (most assays are 3'-tagged), all proteins. Cost per sample is still 10–100× bulk.

The community-standard toolkit is `scanpy`[^scanpy] in Python and `Seurat`[^seurat] in R; best practices are catalogued in Heumos et al.[^heumos].

## Proteomics

Proteins are the effectors. mRNA-protein correlation is famously poor (Spearman ~0.4 across most studies[^liu]), because translation rate, decay, and PTMs all vary independently of transcript abundance. If you want to know what a cell is *doing*, measure protein.

LC-MS/MS in data-dependent (DDA) mode samples the most abundant precursors; DIA[^dia] systematically scans every m/z window and lets you re-query historical data. Affinity panels — Olink (PEA), SomaScan (aptamer) — trade discovery breadth for high sensitivity on ~1,500–10,000 pre-selected proteins. See [Proteomics](../multi-omics/proteomics.md).

What it sees: protein abundance, sometimes PTMs (phospho, ubiquitin, acetyl), occasionally protein-protein complexes.

What it does not see: dynamic-range tail (the abundance span is ~10^7^; you measure the top ~10^4^), unannotated proteoforms, spatial distribution at single-cell resolution (yet).

## Metabolomics

The end of the cascade. Metabolites are the immediate substrate of phenotype — they are what bacteria, drugs, and cells consume and produce. LC-MS and GC-MS cover thousands of small molecules; NMR covers fewer but is quantitative and reproducible across labs[^wishart].

What it sees: energy state, lipid composition, microbial-host crosstalk, drug pharmacokinetics, signatures of metabolic disease.

What it does not see: causality. A perturbed metabolite is downstream of many possible enzymes; the inference path back to a gene is long. Annotation is the bottleneck — most LC-MS peaks are still "unknown".

## Microbiomics

The ecosystem. 16S rRNA sequencing gives genus-level taxonomy cheaply; ITS does the equivalent for fungi; shotgun metagenomics resolves strain-level identity and functional potential; MAGs (metagenome-assembled genomes) reconstruct entire microbial genomes from mixed-community reads. Metatranscriptomics, metaproteomics, and metabolomics extend the picture to function. See [Microbiomics](../multi-omics/microbiomics.md).

What it sees: community composition, functional gene content, sometimes strain dynamics.

What it does not see: which microbes are *active* (DNA can be from dead cells), spatial structure within a biofilm, host response (you need paired host RNA-seq for that).

## Why no single layer is enough

A few concrete examples of where one layer lies and another saves you:

- **A gene with a clearly pathogenic variant** but no expression in the relevant tissue (RNA-seq saves you).
- **A highly upregulated transcript** whose protein is not translated, because a uORF blocks initiation (proteomics catches it).
- **A normal proteome** in a cell that is metabolically dying because a single rate-limiting enzyme is inhibited (metabolomics catches it).
- **A "uniform" tumour by bulk RNA-seq** that is actually 80% stroma and 20% malignant cells (single-cell catches it).
- **A "responder" in plasma proteomics** whose response is driven entirely by gut-microbiome-derived metabolites (microbiomics + metabolomics catch it).

This is why every serious translational consortium — TCGA, GTEx, CPTAC, UK Biobank, Human Cell Atlas, HPA — is multi-layer.

## Picking a layer (a decision aid)

| Question you want to answer | Start with |
| --- | --- |
| "Is this person at risk because of a germline variant?" | Genomics (WES / WGS / panel) |
| "Is this tumour driven by a known oncogene?" | Genomics + transcriptomics |
| "Which cell types are present in this tissue?" | scRNA-seq |
| "Where are those cells in the tissue?" | Spatial transcriptomics |
| "Which protein is mediating this phenotype?" | Proteomics |
| "Why is the cell metabolically failing?" | Metabolomics |
| "Is the gut microbiome contributing?" | Microbiomics (shotgun) |
| "How does the regulatory landscape change in disease?" | ATAC-seq + methylation |

Cost, sample availability, and analytical maturity should temper these — but the table is a useful first cut.

## Pitfalls

- **Treating mRNA as a proxy for protein.** It usually isn't.
- **Bulk hiding heterogeneity.** If your sample is a mixture, deconvolute (CIBERSORTx, Scaden) or go single-cell.
- **Cross-omics batch confounding.** If genomics was sequenced in 2018 and proteomics in 2024, the platform changed; account for it.
- **Inconsistent gene/protein identifiers.** Ensembl gene IDs, HGNC symbols, UniProt accessions, Entrez IDs all exist; pick a canonical one and map everything through it.
- **Ignoring assay sensitivity.** "Not detected" in proteomics rarely means "absent" — it means below the dynamic-range floor.

## References

1. **Hasin Y, Seldin M, Lusis A.** Multi-omics approaches to disease. *Genome Biol.* 2017;18:83. [doi:10.1186/s13059-017-1215-1](https://doi.org/10.1186/s13059-017-1215-1)
2. **Liu Y, Beyer A, Aebersold R.** On the dependency of cellular protein levels on mRNA abundance. *Cell.* 2016;165:535-550. [doi:10.1016/j.cell.2016.03.014](https://doi.org/10.1016/j.cell.2016.03.014)[^liu]
3. **Buenrostro JD, Giresi PG, Zaba LC, Chang HY, Greenleaf WJ.** Transposition of native chromatin for fast and sensitive epigenomic profiling. *Nat Methods.* 2013;10:1213-1218. [doi:10.1038/nmeth.2688](https://doi.org/10.1038/nmeth.2688)[^atac]
4. **Macosko EZ, Basu A, Satija R, et al.** Highly parallel genome-wide expression profiling of individual cells using nanoliter droplets. *Cell.* 2015;161:1202-1214. [doi:10.1016/j.cell.2015.05.002](https://doi.org/10.1016/j.cell.2015.05.002)[^10x]
5. **Picelli S, Faridani OR, Björklund ÅK, et al.** Full-length RNA-seq from single cells using Smart-seq2. *Nat Protoc.* 2014;9:171-181. [doi:10.1038/nprot.2014.006](https://doi.org/10.1038/nprot.2014.006)[^smartseq]
6. **Wolf FA, Angerer P, Theis FJ.** SCANPY: large-scale single-cell gene expression data analysis. *Genome Biol.* 2018;19:15. [doi:10.1186/s13059-017-1382-0](https://doi.org/10.1186/s13059-017-1382-0)[^scanpy]
7. **Stuart T, Butler A, Hoffman P, et al.** Comprehensive integration of single-cell data. *Cell.* 2019;177:1888-1902. [doi:10.1016/j.cell.2019.05.031](https://doi.org/10.1016/j.cell.2019.05.031)[^seurat]
8. **Heumos L, Schaar AC, Lance C, et al.** Best practices for single-cell analysis across modalities. *Nat Rev Genet.* 2023;24:550-572. [doi:10.1038/s41576-023-00586-w](https://doi.org/10.1038/s41576-023-00586-w)[^heumos]
9. **Gillet LC, Navarro P, Tate S, et al.** Targeted data extraction of the MS/MS spectra generated by DIA. *Mol Cell Proteomics.* 2012;11:O111.016717. [doi:10.1074/mcp.O111.016717](https://doi.org/10.1074/mcp.O111.016717)[^dia]
10. **Wishart DS, Guo A, Oler E, et al.** HMDB 5.0: the Human Metabolome Database for 2022. *Nucleic Acids Res.* 2022;50(D1):D622-D631. [doi:10.1093/nar/gkab1062](https://doi.org/10.1093/nar/gkab1062)[^wishart]
11. **Simpson JT, Workman RE, Zuzarte PC, et al.** Detecting DNA cytosine methylation using nanopore sequencing. *Nat Methods.* 2017;14:407-410. [doi:10.1038/nmeth.4184](https://doi.org/10.1038/nmeth.4184)[^simpsonmod]

[^liu]: Liu et al. 2016.
[^atac]: Buenrostro et al. 2013.
[^10x]: Macosko et al. 2015.
[^smartseq]: Picelli et al. 2014.
[^scanpy]: Wolf et al. 2018.
[^seurat]: Stuart et al. 2019.
[^heumos]: Heumos et al. 2023.
[^dia]: Gillet et al. 2012.
[^wishart]: Wishart et al. 2022.
[^simpsonmod]: Simpson et al. 2017.

## Where to next

[File formats](file-formats.md) — the exact bytes-on-disk that encode each of these measurements, and how to peek inside them.
