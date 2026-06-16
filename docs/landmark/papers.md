# Foundational papers

> A reading list, ordered roughly by area. Each entry includes a one-sentence "why it matters" and a clickable DOI. Skim the headers; read the starred ones in full.

Citations use AMA-style author list, year, journal, and DOI link.

## Reference-genome milestones

1. **International Human Genome Sequencing Consortium.** Initial sequencing and analysis of the human genome. *Nature.* 2001;409(6822):860-921. [doi:10.1038/35057062](https://doi.org/10.1038/35057062) — the draft genome; the public arm of the race.
2. **Venter JC, Adams MD, Myers EW, et al.** The sequence of the human genome. *Science.* 2001;291(5507):1304-1351. [doi:10.1126/science.1058040](https://doi.org/10.1126/science.1058040) — the Celera draft; whole-genome shotgun proved scalable.
3. **International Human Genome Sequencing Consortium.** Finishing the euchromatic sequence of the human genome. *Nature.* 2004;431(7011):931-945. [doi:10.1038/nature03001](https://doi.org/10.1038/nature03001) — the "finished" euchromatic sequence; 99.7 % accurate, still missing centromeres and acrocentrics.
4. **Nurk S, Koren S, Rhie A, et al.** The complete sequence of a human genome. *Science.* 2022;376(6588):44-53. [doi:10.1126/science.abj6987](https://doi.org/10.1126/science.abj6987) — T2T-CHM13, the first telomere-to-telomere assembly; closed ~200 Mb of previously unresolved sequence.
5. **Liao W-W, Asri M, Ebler J, et al.** A draft human pangenome reference. *Nature.* 2023;617(7960):312-324. [doi:10.1038/s41586-023-05896-x](https://doi.org/10.1038/s41586-023-05896-x) — HPRC year-one release; 47 phased diploid assemblies in a graph. The future of reference genomes is not a string.
6. **Rao SSP, Huntley MH, Durand NC, et al.** A 3D map of the human genome at kilobase resolution reveals principles of chromatin looping. *Cell.* 2014;159(7):1665-1680. [doi:10.1016/j.cell.2014.11.021](https://doi.org/10.1016/j.cell.2014.11.021) — high-resolution Hi-C; the loop / TAD vocabulary the field still uses.

## Variant calling and best practices

7. **Li H, Durbin R.** Fast and accurate short read alignment with Burrows-Wheeler transform. *Bioinformatics.* 2009;25(14):1754-1760. [doi:10.1093/bioinformatics/btp324](https://doi.org/10.1093/bioinformatics/btp324) — BWA; the default short-read aligner for fifteen years.
8. **Li H, Handsaker B, Wysoker A, et al.** The Sequence Alignment/Map format and SAMtools. *Bioinformatics.* 2009;25(16):2078-2079. [doi:10.1093/bioinformatics/btp352](https://doi.org/10.1093/bioinformatics/btp352) — SAM/BAM; the file format every pipeline downstream of alignment reads.
9. **Danecek P, Auton A, Abecasis G, et al.** The variant call format and VCFtools. *Bioinformatics.* 2011;27(15):2156-2158. [doi:10.1093/bioinformatics/btr330](https://doi.org/10.1093/bioinformatics/btr330) — VCF, the lingua franca of variant data.
10. **Danecek P, Bonfield JK, Liddle J, et al.** Twelve years of SAMtools and BCFtools. *GigaScience.* 2021;10(2):giab008. [doi:10.1093/gigascience/giab008](https://doi.org/10.1093/gigascience/giab008) — the modern htslib stack: bcftools, samtools, tabix.
11. **McKenna A, Hanna M, Banks E, et al.** The Genome Analysis Toolkit: a MapReduce framework for analyzing next-generation DNA sequencing data. *Genome Res.* 2010;20(9):1297-1303. [doi:10.1101/gr.107524.110](https://doi.org/10.1101/gr.107524.110) — GATK; the Best-Practices pipeline grew out of this paper.
12. **DePristo MA, Banks E, Poplin R, et al.** A framework for variation discovery and genotyping using next-generation DNA sequencing data. *Nat Genet.* 2011;43(5):491-498. [doi:10.1038/ng.806](https://doi.org/10.1038/ng.806) — the Best-Practices philosophy: BQSR, joint calling, VQSR.
13. **Cibulskis K, Lawrence MS, Carter SL, et al.** Sensitive detection of somatic point mutations in impure and heterogeneous cancer samples. *Nat Biotechnol.* 2013;31(3):213-219. [doi:10.1038/nbt.2514](https://doi.org/10.1038/nbt.2514) — MuTect; the somatic SNV caller.
14. **Benjamin D, Sato T, Cibulskis K, et al.** Calling somatic SNVs and indels with Mutect2. *bioRxiv.* 2019. [doi:10.1101/861054](https://doi.org/10.1101/861054) — Mutect2 with PoN and contamination modelling; current somatic standard in GATK.
15. **Poplin R, Chang P-C, Alexander D, et al.** A universal SNP and small-indel variant caller using deep neural networks. *Nat Biotechnol.* 2018;36(10):983-987. [doi:10.1038/nbt.4235](https://doi.org/10.1038/nbt.4235) — DeepVariant; CNN-on-pileup beats GATK on multiple platforms and won the precisionFDA truth challenge.
16. **Cooke DP, Wedge DC, Lunter G.** A unified haplotype-based method for accurate and comprehensive variant calling. *Nat Biotechnol.* 2021;39(7):885-892. [doi:10.1038/s41587-021-00861-3](https://doi.org/10.1038/s41587-021-00861-3) — Octopus; useful comparator and a good read on haplotype assembly.
17. **Rimmer A, Phan H, Mathieson I, et al.** Integrating mapping-, assembly- and haplotype-based approaches for calling variants in clinical sequencing applications. *Nat Genet.* 2014;46(8):912-918. [doi:10.1038/ng.3036](https://doi.org/10.1038/ng.3036) — Platypus; the local-assembly idea baked into GATK HaplotypeCaller.

## Variant interpretation

18. **Richards S, Aziz N, Bale S, et al.** Standards and guidelines for the interpretation of sequence variants: a joint consensus recommendation of the ACMG/AMP. *Genet Med.* 2015;17(5):405-424. [doi:10.1038/gim.2015.30](https://doi.org/10.1038/gim.2015.30) — the rulebook that every clinical lab uses. Memorise the PVS1/PS1/PM2/PP3/BS1 codes.
19. **Karczewski KJ, Francioli LC, Tiao G, et al.** The mutational constraint spectrum quantified from variation in 141,456 humans. *Nature.* 2020;581(7809):434-443. [doi:10.1038/s41586-020-2308-7](https://doi.org/10.1038/s41586-020-2308-7) — gnomAD v2; pLI, LOEUF, missense-Z.
20. **Chen S, Francioli LC, Goodrich JK, et al.** A genomic mutational constraint map using variation in 76,156 human genomes. *Nature.* 2024;625(7993):92-100. [doi:10.1038/s41586-023-06045-0](https://doi.org/10.1038/s41586-023-06045-0) — gnomAD v4; the current reference for population AF and constraint.
21. **Landrum MJ, Lee JM, Benson M, et al.** ClinVar: improving access to variant interpretations and supporting evidence. *Nucleic Acids Res.* 2018;46(D1):D1062-D1067. [doi:10.1093/nar/gkx1153](https://doi.org/10.1093/nar/gkx1153) — the public archive of pathogenicity interpretations.
22. **Köhler S, Gargano M, Matentzoglu N, et al.** The Human Phenotype Ontology in 2021. *Nucleic Acids Res.* 2021;49(D1):D1207-D1217. [doi:10.1093/nar/gkaa1043](https://doi.org/10.1093/nar/gkaa1043) — HPO; how clinical phenotype is encoded and used in tools like Exomiser.
23. **McLaren W, Gil L, Hunt SE, et al.** The Ensembl Variant Effect Predictor. *Genome Biol.* 2016;17(1):122. [doi:10.1186/s13059-016-0974-4](https://doi.org/10.1186/s13059-016-0974-4) — VEP; the variant annotator most modern pipelines use.
24. **Cheng J, Novati G, Pan J, et al.** Accurate proteome-wide missense variant effect prediction with AlphaMissense. *Science.* 2023;381(6664):eadg7492. [doi:10.1126/science.adg7492](https://doi.org/10.1126/science.adg7492) — uses AlphaFold-2 context; ~32 % more accurate than CADD on ClinVar.
25. **Jaganathan K, Panuganti SK, McRae J, et al.** Predicting splicing from primary sequence with deep learning. *Cell.* 2019;176(3):535-548.e24. [doi:10.1016/j.cell.2018.12.015](https://doi.org/10.1016/j.cell.2018.12.015) — SpliceAI; the splice predictor in every diagnostic pipeline.
26. **Rentzsch P, Witten D, Cooper GM, et al.** CADD: predicting the deleteriousness of variants. *Nucleic Acids Res.* 2019;47(D1):D886-D894. [doi:10.1093/nar/gky1016](https://doi.org/10.1093/nar/gky1016) — CADD v1.6; a useful, well-calibrated meta-score.

## Statistical genetics

27. **Visscher PM, Wray NR, Zhang Q, et al.** 10 Years of GWAS Discovery: Biology, Function, and Translation. *Am J Hum Genet.* 2017;101(1):5-22. [doi:10.1016/j.ajhg.2017.06.005](https://doi.org/10.1016/j.ajhg.2017.06.005) — the canonical review; read this first.
28. **Bulik-Sullivan BK, Loh P-R, Finucane HK, et al.** LD Score regression distinguishes confounding from polygenicity in GWAS. *Nat Genet.* 2015;47(3):291-295. [doi:10.1038/ng.3211](https://doi.org/10.1038/ng.3211) — LDSC; how the field separates stratification from real signal.
29. **Vilhjálmsson BJ, Yang J, Finucane HK, et al.** Modeling linkage disequilibrium increases accuracy of polygenic risk scores. *Am J Hum Genet.* 2015;97(4):576-592. [doi:10.1016/j.ajhg.2015.09.001](https://doi.org/10.1016/j.ajhg.2015.09.001) — LDpred; the first widely used Bayesian PRS method.
30. **Mbatchou J, Barnard L, Backman J, et al.** Computationally efficient whole-genome regression for quantitative and binary traits. *Nat Genet.* 2021;53(7):1097-1103. [doi:10.1038/s41588-021-00870-7](https://doi.org/10.1038/s41588-021-00870-7) — REGENIE; the GWAS engine for UK Biobank-scale cohorts.
31. **Martin AR, Kanai M, Kamatani Y, et al.** Clinical use of current polygenic risk scores may exacerbate health disparities. *Nat Genet.* 2019;51(4):584-591. [doi:10.1038/s41588-019-0379-x](https://doi.org/10.1038/s41588-019-0379-x) — the portability problem; required reading before claiming "PRS for everyone".
32. **Loh P-R, Tucker G, Bulik-Sullivan BK, et al.** Efficient Bayesian mixed-model analysis increases association power in large cohorts. *Nat Genet.* 2015;47(3):284-290. [doi:10.1038/ng.3190](https://doi.org/10.1038/ng.3190) — BOLT-LMM; the LMM that made UKB GWAS practical.
33. **Chang CC, Chow CC, Tellier LCAM, et al.** Second-generation PLINK: rising to the challenge of larger and richer datasets. *GigaScience.* 2015;4:7. [doi:10.1186/s13742-015-0047-8](https://doi.org/10.1186/s13742-015-0047-8) — PLINK 2.0; the workhorse for QC, GWAS, and PRS.

## Bulk RNA-seq

34. **Mortazavi A, Williams BA, McCue K, Schaeffer L, Wold B.** Mapping and quantifying mammalian transcriptomes by RNA-Seq. *Nat Methods.* 2008;5(7):621-628. [doi:10.1038/nmeth.1226](https://doi.org/10.1038/nmeth.1226) — the first RNA-seq paper; coined RPKM.
35. **Trapnell C, Pachter L, Salzberg SL.** TopHat: discovering splice junctions with RNA-Seq. *Bioinformatics.* 2009;25(9):1105-1111. [doi:10.1093/bioinformatics/btp120](https://doi.org/10.1093/bioinformatics/btp120) — TopHat; first widely used spliced aligner. Now deprecated in favour of STAR/HISAT.
36. **Anders S, Huber W.** Differential expression analysis for sequence count data. *Genome Biol.* 2010;11(10):R106. [doi:10.1186/gb-2010-11-10-r106](https://doi.org/10.1186/gb-2010-11-10-r106) — DESeq; introduced the negative-binomial framework.
37. **Love MI, Huber W, Anders S.** Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2. *Genome Biol.* 2014;15(12):550. [doi:10.1186/s13059-014-0550-8](https://doi.org/10.1186/s13059-014-0550-8) — DESeq2; the default DE tool in Bioconductor.
38. **Robinson MD, McCarthy DJ, Smyth GK.** edgeR: a Bioconductor package for differential expression analysis. *Bioinformatics.* 2010;26(1):139-140. [doi:10.1093/bioinformatics/btp616](https://doi.org/10.1093/bioinformatics/btp616) — edgeR; the empirical-Bayes alternative.
39. **Ritchie ME, Phipson B, Wu D, et al.** limma powers differential expression analyses for RNA-sequencing and microarray studies. *Nucleic Acids Res.* 2015;43(7):e47. [doi:10.1093/nar/gkv007](https://doi.org/10.1093/nar/gkv007) — limma-voom; the linear-model framework.
40. **Bray NL, Pimentel H, Melsted P, Pachter L.** Near-optimal probabilistic RNA-seq quantification. *Nat Biotechnol.* 2016;34(5):525-527. [doi:10.1038/nbt.3519](https://doi.org/10.1038/nbt.3519) — kallisto; pseudo-alignment, 30× faster than STAR.
41. **Patro R, Duggal G, Love MI, Irizarry RA, Kingsford C.** Salmon provides fast and bias-aware quantification of transcript expression. *Nat Methods.* 2017;14(4):417-419. [doi:10.1038/nmeth.4197](https://doi.org/10.1038/nmeth.4197) — Salmon; selective alignment with bias models.
42. **Dobin A, Davis CA, Schlesinger F, et al.** STAR: ultrafast universal RNA-seq aligner. *Bioinformatics.* 2013;29(1):15-21. [doi:10.1093/bioinformatics/bts635](https://doi.org/10.1093/bioinformatics/bts635) — STAR; the spliced aligner ENCODE chose, and so do most pipelines now.
43. **Soneson C, Love MI, Robinson MD.** Differential analyses for RNA-seq: transcript-level estimates improve gene-level inferences. *F1000Res.* 2015;4:1521. [doi:10.12688/f1000research.7563.2](https://doi.org/10.12688/f1000research.7563.2) — tximport; how to feed Salmon/kallisto into DESeq2 correctly.

## Single-cell

44. **Tang F, Barbacioru C, Wang Y, et al.** mRNA-Seq whole-transcriptome analysis of a single cell. *Nat Methods.* 2009;6(5):377-382. [doi:10.1038/nmeth.1315](https://doi.org/10.1038/nmeth.1315) — the first scRNA-seq paper.
45. **Macosko EZ, Basu A, Satija R, et al.** Highly parallel genome-wide expression profiling of individual cells using nanoliter droplets. *Cell.* 2015;161(5):1202-1214. [doi:10.1016/j.cell.2015.05.002](https://doi.org/10.1016/j.cell.2015.05.002) — Drop-seq; the droplet-microfluidic blueprint.
46. **Zheng GXY, Terry JM, Belgrader P, et al.** Massively parallel digital transcriptional profiling of single cells. *Nat Commun.* 2017;8:14049. [doi:10.1038/ncomms14049](https://doi.org/10.1038/ncomms14049) — 10x Chromium; the platform that made scRNA-seq routine.
47. **Wolf FA, Angerer P, Theis FJ.** SCANPY: large-scale single-cell gene expression data analysis. *Genome Biol.* 2018;19:15. [doi:10.1186/s13059-017-1382-0](https://doi.org/10.1186/s13059-017-1382-0) — Scanpy; the Python single-cell stack.
48. **Stuart T, Butler A, Hoffman P, et al.** Comprehensive integration of single-cell data. *Cell.* 2019;177(7):1888-1902.e21. [doi:10.1016/j.cell.2019.05.031](https://doi.org/10.1016/j.cell.2019.05.031) — Seurat v3; the R-native equivalent.
49. **Lopez R, Regier J, Cole MB, Jordan MI, Yosef N.** Deep generative modeling for single-cell transcriptomics. *Nat Methods.* 2018;15(12):1053-1058. [doi:10.1038/s41592-018-0229-2](https://doi.org/10.1038/s41592-018-0229-2) — scVI; the probabilistic VAE framework that dominates atlas integration.
50. **Heumos L, Schaar AC, Lance C, et al.** Best practices for single-cell analysis across modalities. *Nat Rev Genet.* 2023;24(8):550-572. [doi:10.1038/s41576-023-00586-w](https://doi.org/10.1038/s41576-023-00586-w) — the consensus current-practice review. Required.
51. **Theodoris CV, Xiao L, Chopra A, et al.** Transfer learning enables predictions in network biology. *Nature.* 2023;618(7965):616-624. [doi:10.1038/s41586-023-06139-9](https://doi.org/10.1038/s41586-023-06139-9) — Geneformer; the first widely cited single-cell foundation model.
52. **Cui H, Wang C, Maan H, et al.** scGPT: toward building a foundation model for single-cell multi-omics using generative AI. *Nat Methods.* 2024;21(8):1470-1480. [doi:10.1038/s41592-024-02201-0](https://doi.org/10.1038/s41592-024-02201-0) — scGPT; generative pretraining at cell-token granularity.
53. **Polański K, Park J-E, Young MD, et al.** BBKNN: fast batch alignment of single cell transcriptomes. *Bioinformatics.* 2020;36(3):964-965. [doi:10.1093/bioinformatics/btz625](https://doi.org/10.1093/bioinformatics/btz625) — BBKNN; the lightweight integration baseline.
54. **Domínguez Conde C, Xu C, Jarvis LB, et al.** Cross-tissue immune cell analysis reveals tissue-specific features in humans. *Science.* 2022;376(6594):eabl5197. [doi:10.1126/science.abl5197](https://doi.org/10.1126/science.abl5197) — CellTypist; principled cross-dataset annotation.

## Multi-omics

55. **Argelaguet R, Velten B, Arnol D, et al.** Multi-Omics Factor Analysis—a framework for unsupervised integration of multi-omics data sets. *Mol Syst Biol.* 2018;14(6):e8124. [doi:10.15252/msb.20178124](https://doi.org/10.15252/msb.20178124) — MOFA; group sparse factor analysis across modalities.
56. **Argelaguet R, Arnol D, Bredikhin D, et al.** MOFA+: a statistical framework for comprehensive integration of multi-modal single-cell data. *Genome Biol.* 2020;21:111. [doi:10.1186/s13059-020-02015-1](https://doi.org/10.1186/s13059-020-02015-1) — MOFA+; sparse + groups across cells.
57. **Wang B, Mezlini AM, Demir F, et al.** Similarity network fusion for aggregating data types on a genomic scale. *Nat Methods.* 2014;11(3):333-337. [doi:10.1038/nmeth.2810](https://doi.org/10.1038/nmeth.2810) — SNF; the canonical fusion-by-similarity baseline.
58. **Shen R, Olshen AB, Ladanyi M.** Integrative clustering of multiple genomic data types using a joint latent variable model with application to breast and lung cancer subtype analysis. *Bioinformatics.* 2009;25(22):2906-2912. [doi:10.1093/bioinformatics/btp543](https://doi.org/10.1093/bioinformatics/btp543) — iCluster; latent factors before MOFA made it slick.
59. **Singh A, Shannon CP, Gautier B, et al.** DIABLO: an integrative approach for identifying key molecular drivers from multi-omics assays. *Bioinformatics.* 2019;35(17):3055-3062. [doi:10.1093/bioinformatics/bty1054](https://doi.org/10.1093/bioinformatics/bty1054) — DIABLO; supervised multi-block sparse PLS-DA, part of mixOmics.
60. **Bredikhin D, Kats I, Stegle O.** MUON: multimodal omics analysis framework. *Genome Biol.* 2022;23:42. [doi:10.1186/s13059-021-02577-8](https://doi.org/10.1186/s13059-021-02577-8) — muon; the AnnData-multi-modal data container the field is converging on.

## Proteomics and metabolomics

61. **Cox J, Mann M.** MaxQuant enables high peptide identification rates, individualized p.p.b.-range mass accuracies and proteome-wide protein quantification. *Nat Biotechnol.* 2008;26(12):1367-1372. [doi:10.1038/nbt.1511](https://doi.org/10.1038/nbt.1511) — MaxQuant; the canonical LFQ workflow.
62. **Demichev V, Messner CB, Vernardis SI, Lilley KS, Ralser M.** DIA-NN: neural networks and interference correction enable deep proteome coverage in high throughput. *Nat Methods.* 2020;17(1):41-44. [doi:10.1038/s41592-019-0638-x](https://doi.org/10.1038/s41592-019-0638-x) — DIA-NN; the DIA workflow that out-paces MaxQuant on Orbitrap and timsTOF.
63. **Kong AT, Leprevost FV, Avtonomov DM, Mellacheruvu D, Nesvizhskii AI.** MSFragger: ultrafast and comprehensive peptide identification in mass spectrometry-based proteomics. *Nat Methods.* 2017;14(5):513-520. [doi:10.1038/nmeth.4256](https://doi.org/10.1038/nmeth.4256) — MSFragger; the engine inside FragPipe.
64. **Smith CA, Want EJ, O'Maille G, Abagyan R, Siuzdak G.** XCMS: processing mass spectrometry data for metabolite profiling using nonlinear peak alignment, matching, and identification. *Anal Chem.* 2006;78(3):779-787. [doi:10.1021/ac051437y](https://doi.org/10.1021/ac051437y) — XCMS; the peak-picking workhorse for untargeted LC-MS.
65. **Wang M, Carver JJ, Phelan VV, et al.** Sharing and community curation of mass spectrometry data with Global Natural Products Social Molecular Networking. *Nat Biotechnol.* 2016;34(8):828-837. [doi:10.1038/nbt.3597](https://doi.org/10.1038/nbt.3597) — GNPS; community spectral library + molecular networking.

## Cancer genomics

66. **Cancer Genome Atlas Research Network.** Comprehensive genomic characterization defines human glioblastoma genes and core pathways. *Nature.* 2008;455(7216):1061-1068. [doi:10.1038/nature07385](https://doi.org/10.1038/nature07385) — the first TCGA marker paper; the template for every disease atlas since.
67. **ICGC/TCGA Pan-Cancer Analysis of Whole Genomes Consortium.** Pan-cancer analysis of whole genomes. *Nature.* 2020;578(7793):82-93. [doi:10.1038/s41586-020-1969-6](https://doi.org/10.1038/s41586-020-1969-6) — PCAWG flagship; 2,658 whole genomes across 38 tumour types.
68. **Alexandrov LB, Nik-Zainal S, Wedge DC, et al.** Signatures of mutational processes in human cancer. *Nature.* 2013;500(7463):415-421. [doi:10.1038/nature12477](https://doi.org/10.1038/nature12477) — the original SBS signatures decomposition.
69. **Alexandrov LB, Kim J, Haradhvala NJ, et al.** The repertoire of mutational signatures in human cancer. *Nature.* 2020;578(7793):94-101. [doi:10.1038/s41586-020-1943-3](https://doi.org/10.1038/s41586-020-1943-3) — the COSMIC v3 signatures; SBS, DBS, ID.
70. **Bailey MH, Tokheim C, Porta-Pardo E, et al.** Comprehensive characterization of cancer driver genes and mutations. *Cell.* 2018;173(2):371-385.e18. [doi:10.1016/j.cell.2018.02.060](https://doi.org/10.1016/j.cell.2018.02.060) — the canonical Pan-Cancer driver gene list.
71. **Hoadley KA, Yau C, Hinoue T, et al.** Cell-of-origin patterns dominate the molecular classification of 10,000 tumors from 33 types of cancer. *Cell.* 2018;173(2):291-304.e6. [doi:10.1016/j.cell.2018.03.022](https://doi.org/10.1016/j.cell.2018.03.022) — TCGA Pan-Cancer integrated subtypes.

## Foundation models for biology

72. **Jumper J, Evans R, Pritzel A, et al.** Highly accurate protein structure prediction with AlphaFold. *Nature.* 2021;596(7873):583-589. [doi:10.1038/s41586-021-03819-2](https://doi.org/10.1038/s41586-021-03819-2) — AlphaFold-2; the field-changing structural prediction model.
73. **Lin Z, Akin H, Rao R, et al.** Evolutionary-scale prediction of atomic-level protein structure. *Science.* 2023;379(6637):1123-1130. [doi:10.1126/science.ade2574](https://doi.org/10.1126/science.ade2574) — ESM-2 / ESMFold; MSA-free, sequence-only prediction.
74. **Avsec Ž, Agarwal V, Visentin D, et al.** Effective gene expression prediction from sequence by integrating long-range interactions. *Nat Methods.* 2021;18(10):1196-1203. [doi:10.1038/s41592-021-01252-x](https://doi.org/10.1038/s41592-021-01252-x) — Enformer; long-range sequence-to-expression.
75. **Linder J, Srivastava D, Yuan H, et al.** Predicting RNA-seq coverage from DNA sequence as a unifying model of gene regulation. *Nat Genet.* 2025;57(4):949-961. [doi:10.1038/s41588-024-02053-6](https://doi.org/10.1038/s41588-024-02053-6) — Borzoi; the successor that predicts RNA-seq coverage end-to-end.
76. **Abramson J, Adler J, Dunger J, et al.** Accurate structure prediction of biomolecular interactions with AlphaFold 3. *Nature.* 2024;630(8016):493-500. [doi:10.1038/s41586-024-07487-w](https://doi.org/10.1038/s41586-024-07487-w) — AlphaFold-3; proteins, nucleic acids, ligands.
77. **Hayes T, Rao R, Akin H, et al.** Simulating 500 million years of evolution with a language model. *bioRxiv.* 2024. [doi:10.1101/2024.07.01.600583](https://doi.org/10.1101/2024.07.01.600583) — ESM-3; multi-modal protein generative model.
78. **Nguyen E, Poli M, Durrant MG, et al.** Sequence modeling and design from molecular to genome scale with Evo. *Science.* 2024;386(6723):eado9336. [doi:10.1126/science.ado9336](https://doi.org/10.1126/science.ado9336) — Evo; 7B-parameter DNA language model with 131 k context.
79. **Brixi G, Durrant MG, Ku J, et al.** Genome modeling and design across all domains of life with Evo 2. *bioRxiv.* 2025. [doi:10.1101/2025.02.18.638918](https://doi.org/10.1101/2025.02.18.638918) — Evo-2; 40B parameters, 1 Mb context, eukaryotes included.

## Pipelines and reproducibility

80. **Di Tommaso P, Chatzou M, Floden EW, et al.** Nextflow enables reproducible computational workflows. *Nat Biotechnol.* 2017;35(4):316-319. [doi:10.1038/nbt.3820](https://doi.org/10.1038/nbt.3820) — Nextflow; the workflow language nf-core is built on.
81. **Ewels PA, Peltzer A, Fillinger S, et al.** The nf-core framework for community-curated bioinformatics pipelines. *Nat Biotechnol.* 2020;38(3):276-278. [doi:10.1038/s41587-020-0439-x](https://doi.org/10.1038/s41587-020-0439-x) — nf-core; the curation layer on top of Nextflow.
82. **Köster J, Rahmann S.** Snakemake — a scalable bioinformatics workflow engine. *Bioinformatics.* 2012;28(19):2520-2522. [doi:10.1093/bioinformatics/bts480](https://doi.org/10.1093/bioinformatics/bts480) — Snakemake; the Python-native alternative.
83. **Wilkinson MD, Dumontier M, Aalbersberg IJ, et al.** The FAIR Guiding Principles for scientific data management and stewardship. *Sci Data.* 2016;3:160018. [doi:10.1038/sdata.2016.18](https://doi.org/10.1038/sdata.2016.18) — FAIR; cite it whenever you write a "Data availability" section.
84. **Sandve GK, Nekrutenko A, Taylor J, Hovig E.** Ten simple rules for reproducible computational research. *PLoS Comput Biol.* 2013;9(10):e1003285. [doi:10.1371/journal.pcbi.1003285](https://doi.org/10.1371/journal.pcbi.1003285) — the lab-poster rules. Pin them above your desk.
85. **Mölder F, Jablonski KP, Letcher B, et al.** Sustainable data analysis with Snakemake. *F1000Res.* 2021;10:33. [doi:10.12688/f1000research.29032.2](https://doi.org/10.12688/f1000research.29032.2) — modern Snakemake; runs on K8s.
86. **Kurtzer GM, Sochat V, Bauer MW.** Singularity: scientific containers for mobility of compute. *PLoS One.* 2017;12(5):e0177459. [doi:10.1371/journal.pone.0177459](https://doi.org/10.1371/journal.pone.0177459) — Singularity / Apptainer; the container runtime HPC actually allows.

## How to read this list

If you're starting out, take them in roughly this order: 1 / 4 → 18 → 19 → 21 → 11 → 15 → 24 → 27 → 37 → 46 → 50 → 80 / 81 → 83. That gives you the reference genome, the clinical interpretation rules, the variant-calling stack, the GWAS framework, the RNA-seq stack, single-cell, and the modern pipeline/reproducibility expectations in roughly a weekend.

If you're a PhD student doing single-cell work: 44 → 46 → 47 → 48 → 49 → 50 → 51 → 52 → 56. That's the canonical lineage from the first scRNA-seq experiment to the current foundation models.

If you're a clinical genomics engineer: 7, 8, 10, 11, 15, 18, 19, 21, 22, 23, 24, 25, 80, 81. That's enough to defend every choice in a diagnostic pipeline.

## Where to next

[Reference datasets](datasets.md) — the public cohorts and atlases these papers benchmark on.
