# Your first FASTQ

> Load, count, and QC raw sequencing reads. The "Hello, world" of genomics.

The FASTQ file is the universal output of a sequencer. Once you can open one, count its reads, and look at its quality scores, every later chapter is downhill.

## What a FASTQ record looks like

A FASTQ record is **four lines per read**:

```text
@SRR123456.1 HWI-ST1234:1:1101:1234:1234/1
GATTACAGATTACAGATTACAGATTACAGATTACA
+
IIIIIIIIIIHHHHHHGGGGGGFFFFFFEEEEEEE
```

| Line | Meaning |
|---|---|
| 1 | `@` + read identifier (machine, lane, tile, x/y coordinates, paired-end mate) |
| 2 | The base sequence (A/C/G/T/N) |
| 3 | A literal `+` (sometimes followed by a repeat of the ID) |
| 4 | Per-base quality scores encoded as ASCII (Phred+33) |

### What is a Phred score?

A quality character of `I` (ASCII 73) means Phred = 73 − 33 = **40**, which means the probability the base is wrong is **10⁻⁴ = 1 in 10,000**. A `#` (ASCII 35) means Phred = 2, probability ≈ 0.63 — almost certainly wrong.

The math:

$$
Q = -10 \log_{10} P_{\text{error}}
\qquad
P_{\text{error}} = 10^{-Q/10}
$$

## Get a tiny example

```bash
# 1,000-read subset on chr22 — fits in a fraction of a second
wget https://github.com/phindagijimana/omics_stack/raw/main/fixtures/sub-tiny/sub-tiny_R1.fastq.gz
wget https://github.com/phindagijimana/omics_stack/raw/main/fixtures/sub-tiny/sub-tiny_R2.fastq.gz
```

(Or substitute any small paired-end FASTQ you have.)

## Count reads — the four ways everyone tries

```bash
# 1. The naive way — slow on real data, fine for tiny files
zcat sub-tiny_R1.fastq.gz | wc -l    # divide by 4

# 2. seqkit — fast, vectorised
seqkit stats sub-tiny_R1.fastq.gz

# 3. samtools — also reads BAM
samtools fastq -c sub-tiny_R1.fastq.gz | wc -l   # still /4

# 4. Python with pysam
python - <<'PY'
import pysam
with pysam.FastxFile("sub-tiny_R1.fastq.gz") as fh:
    n = sum(1 for _ in fh)
print(n, "reads")
PY
```

For anything beyond a few million reads, **`seqkit stats`** is the right answer.

## Quality check with FastQC + MultiQC

```bash
fastqc sub-tiny_R1.fastq.gz sub-tiny_R2.fastq.gz -o fastqc_out/
multiqc fastqc_out/ -o multiqc_report/
open multiqc_report/multiqc_report.html
```

What to look at:

- **Per-base sequence quality** — should be ≥ Q30 across most of the read length. Drops at the 3′ end are normal on Illumina.
- **Per-base GC content** — should match the species (~41% for human). Bimodal? Sample contamination.
- **Adapter content** — if non-zero, you need to trim before alignment ([Fundamentals → Preprocessing](../fundamentals/preprocessing.md)).
- **Overrepresented sequences** — usually adapters, rRNA, or PCR duplicates.
- **Duplication level** — high duplication is normal for amplicon / targeted sequencing, suspicious for whole-genome.

## A 15-line Python plot

```python
import pysam
import matplotlib.pyplot as plt
import numpy as np

quals = []
with pysam.FastxFile("sub-tiny_R1.fastq.gz") as fh:
    for read in fh:
        # read.quality is the Phred-decoded string; convert to ints
        quals.append([ord(c) - 33 for c in read.quality])

# pad to equal length and take per-position mean
maxlen = max(len(q) for q in quals)
arr = np.full((len(quals), maxlen), np.nan)
for i, q in enumerate(quals):
    arr[i, :len(q)] = q

plt.plot(np.nanmean(arr, axis=0))
plt.xlabel("Position in read")
plt.ylabel("Mean Phred quality")
plt.title("Per-position quality profile")
plt.axhline(30, ls="--", color="grey")
plt.savefig("quality_profile.png", dpi=150, bbox_inches="tight")
```

You now have a quality-profile plot — the exact picture FastQC shows you, computed from the raw bytes.

## What can go wrong

- **Wrong quality offset.** Old Illumina (pre-2011) used Phred+64. Modern data is Phred+33. If the QC looks impossibly bad, check the encoding (`seqkit stats` reports it).
- **Mixed paired-end mates.** If `R1` and `R2` differ in read count, something has been re-sorted incorrectly. Re-pair before alignment (`seqkit pair`).
- **Truncated file.** A FASTQ ending mid-record breaks aligners. `seqkit stats` catches it.
- **`N`-only reads.** Some sequencers emit reads that are all `N`s when the cluster failed. Filter them (`fastp --trim_poly_x`).

## Where to next

[Your first variant call](first-variant.md) — align these reads to chr22 and call your first variants.
