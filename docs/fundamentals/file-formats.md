# File formats

> The exact bytes-on-disk you will meet, how to peek inside, and the index files you'll forget to make and then regret.

Every omics pipeline is a transformation between a small number of file formats. Learn them at the byte level once and you will save yourself years of head-scratching.

```mermaid
flowchart LR
    FASTA["FASTA<br/>(reference)"] -. index .-> FAI[".fai"]
    FQ["FASTQ<br/>(raw reads)"] -->|aligner| BAM["BAM / CRAM"]
    BAM -. index .-> BAI[".bai / .crai"]
    BAM -->|variant caller| VCF["VCF / BCF"]
    VCF -. index .-> TBI[".tbi / .csi"]
    VCF -->|annotate, somatic| MAF["MAF"]
    FQ -->|pseudoaligner| MTX["MTX / h5 / h5ad"]
    BED["BED / GFF / GTF<br/>(intervals)"] -. index .-> TBI2[".tbi"]
    MZ["mzML / MGF<br/>(mass-spec)"] -->|search engine| IDX["idXML / mzIdentML"]
    style FASTA fill:#fff,stroke:#888
    style MTX fill:#e0fff0,stroke:#444
```

*<small>The transformation graph. Indexes are dotted lines — they aren't data but you can't query without them. Original figure.</small>*

## FASTA — the reference

Plain-text, two-line-per-record. The header starts with `>` and is everything up to the first whitespace; the rest of the line is free-form description.

```text
>chr1 dna:chromosome chromosome:GRCh38:1:1:248956422:1 REF
NNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNN
TAACCCTAACCCTAACCCTAACCCTAACCCTAACCCTAACCCTAACCCTAACCCTAACCC
...
```

You will encounter `.fa` / `.fasta` (DNA), `.faa` (protein), `.ffn` (coding nucleotide), `.fna` (nucleic acid generic). They are usually bgzipped to `.fa.gz` for random access.

**Index** with `samtools faidx ref.fa` → `ref.fa.fai`. The `.fai` lets `pysam` jump to `chr3:1,000,000-1,001,000` without reading the whole file.

```python
import pysam
fa = pysam.FastaFile("GRCh38.fa")
print(fa.references[:3])             # ['chr1', 'chr2', 'chr3']
print(fa.fetch("chr1", 1_000_000, 1_000_050))
```

## FASTQ — raw reads

The format every sequencer (or its conversion tool) emits. Four lines per record, always:

```text
@A00123:45:H7M2DSX2:1:1101:1217:1000 1:N:0:ATCACG+CGATGT
NNGATACGGGCCTGAGTGTTTGTGAGCAGGTACCAGGAGGCGGGAATG
+
##FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF
```

Line 1: `@` then the read ID and an optional Illumina-style descriptor. Line 2: the read. Line 3: `+` (optionally repeating the ID). Line 4: per-base quality in Phred+33 ASCII (`!` = Q0, `I` = Q40). Paired-end is two files (`_R1.fastq.gz`, `_R2.fastq.gz`) with matched record order; some platforms emit interleaved.

Quality `Q = -10 log10(P_error)`. Q30 = 1 error in 1,000 bases. Modern Illumina is mostly Q30+; PacBio HiFi is Q30+; nanopore basecallers in 2026 are pushing Q20–Q30. See [Sequencing technologies](sequencing.md).

```bash
zcat sample_R1.fastq.gz | head -8
seqkit stats sample_R1.fastq.gz       # read count, length, GC, Q score
fastqc sample_R1.fastq.gz             # full HTML QC report
```

## SAM / BAM / CRAM — alignments

SAM is the human-readable specification[^samtools]; BAM is its bgzipped binary form; CRAM is a reference-compressed form that is ~30–60% smaller still. All three encode the same information.

### Header

```text
@HD VN:1.6 SO:coordinate
@SQ SN:chr1 LN:248956422 M5:6aef897c3d6ff0c78aff06ac189178dd
@SQ SN:chr2 LN:242193529
...
@RG ID:A1 SM:SAMPLE001 LB:lib1 PL:ILLUMINA PU:H7M2DSX2.1
@PG ID:bwa PN:bwa VN:0.7.17 CL:bwa mem -t 16 ref.fa R1.fq.gz R2.fq.gz
@PG ID:MarkDuplicates VN:4.5.0
```

- `@HD` — file-level header. `SO:coordinate` means sorted by position.
- `@SQ` — one per reference contig with name and length. `M5` is the MD5 of the sequence; CRAM needs it.
- `@RG` — read groups. `SM` (sample) is the field every variant caller cares about; missing or duplicated `SM` is the #1 reason "my BAM produced an empty VCF".
- `@PG` — programs that touched the file. Audit trail.

### Records

Eleven mandatory tab fields plus optional `TAG:TYPE:VALUE` extensions:

```text
A00123:45:...:1217 99 chr1 13567 60 150M = 13720 303 GATAC... FFFF... NM:i:0 MD:Z:150 AS:i:150 RG:Z:A1
```

The **FLAG** (here `99`) is a 12-bit bitfield. Useful values:

| Bit | Hex | Meaning |
| --- | --- | --- |
| 0x1 | 1 | paired |
| 0x2 | 2 | proper pair |
| 0x4 | 4 | unmapped |
| 0x8 | 8 | mate unmapped |
| 0x10 | 16 | reverse strand |
| 0x40 | 64 | first in pair (R1) |
| 0x80 | 128 | second in pair (R2) |
| 0x100 | 256 | secondary alignment |
| 0x400 | 1024 | PCR / optical duplicate |
| 0x800 | 2048 | supplementary (chimeric) |

`samtools flagstat` decodes the whole file at once. Remember: secondary, supplementary, and duplicate reads are usually *excluded* from variant calling — make sure your caller's filters match your intent.

**Index** BAM with `samtools index file.bam` → `file.bam.bai`; CRAM uses `.crai`. Both let you query by region.

```python
import pysam
bam = pysam.AlignmentFile("sample.bam", "rb")
for r in bam.fetch("chr7", 117_559_500, 117_559_700):
    if r.is_secondary or r.is_duplicate:
        continue
    print(r.query_name, r.reference_start, r.cigarstring, r.mapping_quality)
```

CRAM[^cram] requires the exact reference FASTA (matched by MD5) to decompress. Lose that FASTA and you lose your data — always archive the reference alongside CRAM.

## VCF / BCF — variants

VCF is the standard variant format[^danecek]. BCF is its binary form. Always bgzipped (`.vcf.gz`) plus a tabix index (`.tbi`) or CSI (`.csi`) for random access.

```text
##fileformat=VCFv4.3
##reference=file:///refs/GRCh38.fa
##contig=<ID=chr1,length=248956422>
##INFO=<ID=AF,Number=A,Type=Float,Description="Allele frequency">
##INFO=<ID=DP,Number=1,Type=Integer,Description="Total depth">
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allelic depth (ref,alt)">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Read depth">
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype quality">
#CHROM POS    ID         REF ALT  QUAL FILTER INFO            FORMAT      SAMPLE001
chr7   117559590 rs113993960 G   A    99.7 PASS   AF=0.0001;DP=42 GT:AD:DP:GQ 0/1:21,21:42:99
```

Key conventions:

- **POS is 1-based, inclusive.** A SNV `chr1:100 A>G` is at the 100th base.
- **REF and ALT include any anchor base** for indels. A deletion of `CT` after position 100 is written `100 ACT A`.
- **Multi-allelic sites** can be split (`bcftools norm -m -`) or joined (`-m +`). Most downstream tools assume biallelic; normalise.
- **GT** uses `/` (unphased) or `|` (phased). `./.` is missing.
- **PASS** in FILTER means "this caller is comfortable with it" — not "this is real".

```python
from cyvcf2 import VCF
vcf = VCF("calls.vcf.gz")
print(vcf.samples)
for v in vcf("chr7:117559500-117560000"):
    print(v.CHROM, v.POS, v.REF, v.ALT, v.gt_types, v.INFO.get("DP"))
```

Use `bcftools` for everything else — view, filter, annotate, merge, intersect. See [Variant calling](../genomics/variant-calling.md).

## MAF — TCGA-flavoured somatic tables

Mutation Annotation Format is what TCGA, PCAWG, and most cancer consortia emit downstream of VCFs. It is tab-delimited, ~130 columns by spec, and oriented per-variant-per-sample.

```text
Hugo_Symbol Entrez_Gene_Id Chromosome Start_Position End_Position Variant_Classification Variant_Type Reference_Allele Tumor_Seq_Allele1 Tumor_Seq_Allele2 Tumor_Sample_Barcode HGVSp_Short t_depth t_ref_count t_alt_count
TP53        7157           chr17      7674220        7674220      Missense_Mutation      SNP          C                C                 T                 TCGA-AB-2802         p.R248Q     120     60          58
```

Generated by `vcf2maf` (which calls VEP underneath) or by direct caller output. Cancer-genomics tooling (`maftools`, cBioPortal) consumes MAF natively.

## BED / GFF / GTF — intervals

The trio for "regions on the genome". They look similar, behave differently.

| Format | Coords | Typical use |
| --- | --- | --- |
| **BED** | **0-based, half-open** | Generic intervals: exons, peaks, blacklists, capture targets |
| **GFF3** | **1-based, inclusive** | Hierarchical annotation (gene → transcript → exon) |
| **GTF** | **1-based, inclusive** | GENCODE / Ensembl gene annotation; flavour of GFF2 |

```text
# BED (0-based)
chr1  11873  14409  DDX11L1  0  +

# GTF (1-based)
chr1  HAVANA  gene        11874  14409  .  +  .  gene_id "ENSG00000223972.5"; gene_name "DDX11L1";
chr1  HAVANA  transcript  11874  14409  .  +  .  gene_id "ENSG00000223972.5"; transcript_id "ENST00000456328.2";
chr1  HAVANA  exon        11874  12227  .  +  .  exon_number 1; transcript_id "ENST00000456328.2";
```

The same exon appears in BED as `11873–14409` and in GTF as `11874–14409`. This is the single most common source of off-by-one bugs in genomics. See [Reference genomes & coordinates](reference-genomes.md).

Tabix-index for random query:

```bash
sort -k1,1 -k2,2n peaks.bed | bgzip > peaks.bed.gz
tabix -p bed peaks.bed.gz
tabix peaks.bed.gz chr1:1000000-2000000
```

## AnnData / h5ad — single-cell

AnnData[^anndata] is the in-memory standard for single-cell in Python. On disk it is an HDF5 file (`.h5ad`) with a stereotyped layout:

```text
adata
├── X              (n_obs × n_var)   main matrix, often sparse (CSR)
├── obs            (n_obs × ...)     per-cell DataFrame: barcode, n_counts, cluster, sample
├── var            (n_var × ...)     per-gene DataFrame: symbol, ensembl_id, highly_variable
├── layers         dict[str, matrix] alternative matrices: 'counts', 'spliced', 'unspliced'
├── obsm           dict[str, array]  per-cell embeddings: 'X_pca', 'X_umap', 'X_scVI'
├── varm           dict[str, array]  per-gene matrices: 'PCs'
├── obsp           dict[str, sparse] per-cell graphs: 'connectivities', 'distances'
├── uns            dict[str, any]    free-form: cluster colours, pipeline params
└── raw            optional snapshot of X before normalisation
```

```python
import anndata as ad
adata = ad.read_h5ad("pbmc.h5ad")
print(adata)
print(adata.obs.head())
print(adata.X[:5, :5].toarray())
adata.layers["counts"] = adata.X.copy()       # snapshot before normalising
adata.write_h5ad("pbmc.processed.h5ad", compression="gzip")
```

**MuData** extends AnnData for multimodal data (RNA + ATAC + protein), with one AnnData per modality joined by shared cell barcodes[^mudata]. See [Single-cell ATAC & multimodal](../single-cell/multiomics.md).

## MTX / 10x H5 — sparse matrices

Cell Ranger and similar pipelines emit either Matrix Market `.mtx` triplet files or HDF5. The `.mtx` layout:

```text
%%MatrixMarket matrix coordinate integer general
%
33538 11769 24884024     # genes, barcodes, non-zero entries
1 1 4
3 1 1
...
```

with sibling `barcodes.tsv.gz` (cell IDs) and `features.tsv.gz` (gene IDs). Read it with `scanpy.read_10x_mtx("filtered_feature_bc_matrix/")`. The 10x H5 (`filtered_feature_bc_matrix.h5`) packs the same content into one HDF5 — `scanpy.read_10x_h5(...)` reads it.

## mzML / MGF — mass spectrometry

The HUPO-PSI mzML standard[^mzml] is the open XML format for raw MS spectra. MGF is a simpler text format used by some search engines (Mascot, MSGF+):

```text
BEGIN IONS
TITLE=Spectrum1 scans:1234
PEPMASS=512.2456 1.5e6
CHARGE=2+
RTINSECONDS=1234.5
123.456 1.0e4
124.789 5.2e3
...
END IONS
```

After a search engine identifies peptides you get **mzIdentML** (open standard) or **idXML** (OpenMS); after protein inference and quant you get tab files like `proteinGroups.txt` (MaxQuant) or `report.pg_matrix.tsv` (DIA-NN). See [Proteomics](../multi-omics/proteomics.md).

```python
from pyteomics import mzml
with mzml.read("run.mzML") as f:
    for spec in f:
        if spec["ms level"] == 2:
            print(spec["id"], spec["m/z array"][:3], spec["intensity array"][:3])
            break
```

## OME-Zarr — imaging-omics

For spatial transcriptomics (Xenium, MERSCOPE, CosMx), high-content imaging, and digital pathology, **OME-Zarr**[^omezarr] is becoming the standard. It is a chunked, pyramidal, cloud-native representation of multi-dimensional image data:

```text
study.ome.zarr/
├── .zattrs                    OME-NGFF metadata: axes, multiscales
├── 0/                          full-resolution pyramid level
├── 1/                          half resolution
├── 2/
└── labels/                     segmentation masks
```

Read with `ome_zarr` or `tifffile`; analyse with `dask-image` and `napari`. See [Spatial transcriptomics](../single-cell/spatial.md).

## The indexes you must remember

| Format | Index | Tool that makes it |
| --- | --- | --- |
| FASTA | `.fai` | `samtools faidx` |
| BAM | `.bai` | `samtools index` |
| CRAM | `.crai` | `samtools index` |
| bgzipped VCF/BED/GFF | `.tbi` or `.csi` | `tabix` / `bcftools index` |
| BCF | `.csi` | `bcftools index` |
| BigWig / BigBed | self-indexed | `bedGraphToBigWig`, `bedToBigBed` |

Without these, every "fetch this region" call reads the whole file. Make them at the moment you make the data and ship them together.

## Common pitfalls

- **Editing a sorted file by hand.** It breaks the index. Re-sort and re-index.
- **Mixing BED and VCF coordinates.** They differ by one. Always test on a known SNV.
- **Splitting a multi-allelic VCF inconsistently.** Different tools split differently; canonicalise with `bcftools norm -m - -f ref.fa`.
- **Losing the FASTA that goes with a CRAM.** The data becomes unreadable. Archive together.
- **Letting AnnData layers drift.** Always snapshot raw counts in `layers["counts"]` before normalising.

## References

1. **Li H, Handsaker B, Wysoker A, et al.** The Sequence Alignment/Map format and SAMtools. *Bioinformatics.* 2009;25:2078-2079. [doi:10.1093/bioinformatics/btp352](https://doi.org/10.1093/bioinformatics/btp352)[^samtools]
2. **Bonfield JK, Marshall J, Danecek P, et al.** HTSlib: C library for reading/writing high-throughput sequencing data. *GigaScience.* 2021;10:giab007. [doi:10.1093/gigascience/giab007](https://doi.org/10.1093/gigascience/giab007)[^cram]
3. **Danecek P, Bonfield JK, Liddle J, et al.** Twelve years of SAMtools and BCFtools. *GigaScience.* 2021;10:giab008. [doi:10.1093/gigascience/giab008](https://doi.org/10.1093/gigascience/giab008)[^danecek]
4. **Virshup I, Rybakov S, Theis FJ, Angerer P, Wolf FA.** anndata: Annotated data. *bioRxiv.* 2021. [doi:10.1101/2021.12.16.473007](https://doi.org/10.1101/2021.12.16.473007)[^anndata]
5. **Bredikhin D, Kats I, Stegle O.** MUON: multimodal omics analysis framework. *Genome Biol.* 2022;23:42. [doi:10.1186/s13059-021-02577-8](https://doi.org/10.1186/s13059-021-02577-8)[^mudata]
6. **Martens L, Chambers M, Sturm M, et al.** mzML — a community standard for mass spectrometry data. *Mol Cell Proteomics.* 2011;10:R110.000133. [doi:10.1074/mcp.R110.000133](https://doi.org/10.1074/mcp.R110.000133)[^mzml]
7. **Moore J, Allan C, Besson S, et al.** OME-NGFF: a next-generation file format for expanding bioimaging data-access strategies. *Nat Methods.* 2021;18:1496-1498. [doi:10.1038/s41592-021-01326-w](https://doi.org/10.1038/s41592-021-01326-w)[^omezarr]
8. **Cock PJA, Fields CJ, Goto N, Heuer ML, Rice PM.** The Sanger FASTQ file format. *Nucleic Acids Res.* 2010;38:1767-1771. [doi:10.1093/nar/gkp1137](https://doi.org/10.1093/nar/gkp1137)

[^samtools]: Li et al. 2009.
[^cram]: Bonfield et al. 2021.
[^danecek]: Danecek et al. 2021.
[^anndata]: Virshup et al. 2021.
[^mudata]: Bredikhin et al. 2022.
[^mzml]: Martens et al. 2011.
[^omezarr]: Moore et al. 2021.

## Where to next

[Reference genomes & coordinates](reference-genomes.md) — now you know the file formats, learn the coordinate systems they encode and how to translate between them.
