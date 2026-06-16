# Reproducibility checklist

> The discipline that makes the analysis you ran in 2024 still produce the same number in 2027.

Almost every genomics finding eventually gets re-run — by a reviewer, by a collaborator, by your future self, by a regulator. The cost of that re-run is set by what you pinned today. This chapter is the checklist.

## The minimal artifact set

A reproducible analysis ships with:

```text
project/
├── README.md            # how to run it, in one paragraph
├── pyproject.toml       # or environment.yml, plus a lock file
├── uv.lock              # exact resolved versions (or conda-lock.yml)
├── container.def        # Apptainer / Dockerfile (or pinned image digest)
├── data/
│   └── checksums.txt    # sha256 of every input
├── refs/
│   └── manifest.json    # reference accessions + checksums + URLs
├── code/
│   ├── pipeline.nf      # or Snakefile / WDL / main.py
│   └── seeds.json       # every RNG seed used
├── results/
│   ├── *.parquet        # outputs
│   └── manifest.json    # run hash, git SHA, container digest, runtime
└── CITATION.cff
```

If any of those are missing, you're handing your future self a debugging job.

## Pinned versions, not floating tags

The most common reproducibility failure: `pip install scanpy` today gets 1.10.5, in six months gets 1.11.0, and a benchmark "improves" because the underlying clustering changed. Always:

```toml
# pyproject.toml
[project]
dependencies = [
    "scanpy==1.10.5",
    "scvi-tools==1.2.0",
    "anndata==0.10.9",
    "numpy==1.26.4",
    "pandas==2.2.2",
]
```

With `uv`:

```bash
uv lock                    # produces uv.lock with exact resolved versions
uv sync                    # installs exactly the lock file
```

With `conda`:

```bash
conda env export --no-builds > environment.yml
conda-lock --file environment.yml --lockfile conda-lock.yml
```

The lock file is the artifact future-you needs. Re-creating an environment from an unlocked `environment.yml` is a different environment.

## Pinned containers, not floating tags

Same logic, more important:

```bash
# Wrong — :latest can be anything
apptainer pull docker://broadinstitute/gatk:latest

# Still wrong — the tag can be repushed
apptainer pull docker://broadinstitute/gatk:4.5.0.0

# Right — digests are immutable
apptainer pull docker://broadinstitute/gatk@sha256:7f6a1c...
```

Nextflow's `wave` and `nf-core` pipelines pin digests automatically. Capture them in your run manifest.

## Reference-genome accession and checksum

`chr22.fa` from UCSC and `chr22.fa` from Ensembl are byte-different (case, contig naming). Pin the source:

```json
{
  "reference": "GRCh38.p14",
  "source": "Ensembl release 112",
  "url": "https://ftp.ensembl.org/pub/release-112/fasta/homo_sapiens/dna/Homo_sapiens.GRCh38.dna.primary_assembly.fa.gz",
  "sha256": "5a8b4d3...",
  "contig_naming": "1, 2, ..., X, Y, MT",
  "decoys": false
}
```

For clinical work, also pin the `dbsnp` build, the `gnomAD` release, and the `ClinVar` snapshot. The same VCF run through ClinVar from January and ClinVar from December classifies different variants differently.

## Random seeds

Every stochastic step gets a seed *and the seed is logged*:

```python
import numpy as np
import torch
import random

SEED = 42
random.seed(SEED)
np.random.seed(SEED)
torch.manual_seed(SEED)
torch.cuda.manual_seed_all(SEED)
torch.use_deterministic_algorithms(True, warn_only=True)
```

scvi-tools, scanpy, and most R libraries take a `seed=` argument; set it. Save the seed file alongside the output.

## Data checksums

```bash
sha256sum data/*.fastq.gz > data/checksums.txt
```

When you receive a FASTQ from a sequencing core, verify the checksum the core sent. When you stage to scratch, verify after. A truncated upload is a silent bug.

## The run manifest

Every pipeline run should emit a JSON describing exactly what produced its output:

```json
{
  "pipeline": "nf-core/sarek",
  "pipeline_version": "3.4.2",
  "git_sha": "a1b2c3d",
  "container_digest": "sha256:7f6a1c...",
  "reference": "GRCh38.p14",
  "dbsnp": "b156",
  "gnomad": "v4.1",
  "clinvar": "20240101",
  "input_checksums": {"sample_R1.fastq.gz": "sha256:..."},
  "parameters": {"min_depth": 10, "min_quality": 20},
  "seed": 42,
  "started": "2026-06-16T03:14:00Z",
  "completed": "2026-06-16T05:42:11Z",
  "runtime_seconds": 8891,
  "host": "node-23.cluster.example.org",
  "user": "pndagiji",
  "exit_code": 0
}
```

Nextflow's built-in `manifest` / `report` produce most of this. The Snakemake `report` directive does the same. For Python pipelines, log it yourself.

## The "one-command reproduce" test

Before declaring a project reproducible, run it on a clean machine you've never touched. If it doesn't run with one command, it isn't reproducible:

```bash
git clone https://github.com/yourlab/study-2026
cd study-2026
make reproduce
```

The `make reproduce` target should: pull containers, fetch references, fetch test data, run the pipeline, compare outputs to the manifest. If any step needs human intervention, fix it.

## The figure-design checklist

Reproducible *numbers* aren't enough; reproducible *figures* matter too:

- [ ] **Use a colour-blind-safe palette.** `viridis`, `cividis`, ColorBrewer. The `matplotlib` `tab20` default fails for ~8% of male readers.
- [ ] **Embed fonts in PDFs.** `mpl.rcParams['pdf.fonttype'] = 42`. Otherwise editors see boxes when fonts are missing.
- [ ] **Save at the size you'll use.** A figure rasterised at 5cm wide and inserted at 10cm wide is half-resolution.
- [ ] **Use vector formats for line art** (SVG, PDF); raster only for heatmaps and dense scatterplots.
- [ ] **Annotate units and *n*.** "Counts" without units, "RNA-seq" without sample size — non-reproducible by inspection.
- [ ] **Save the data behind the figure.** `df.to_parquet("fig3a.parquet")`. Future-you (or a reviewer) will ask.
- [ ] **Use a script, not a hand-edit.** A figure edited in Illustrator after generation is not reproducible. Edit the code; regenerate.
- [ ] **Test on greyscale.** A figure that survives greyscale is colour-blind friendly and prints correctly.

## FAIR principles, briefly

[FAIR](https://doi.org/10.1038/sdata.2016.18) (Wilkinson et al., 2016) — Findable, Accessible, Interoperable, Reusable. In practice for genomics:

- **Findable** — deposit raw reads in **SRA / ENA** with a study accession the moment the paper drafts. Cite the accession.
- **Accessible** — Controlled-access (dbGaP / EGA) for de-identifiable data; open (GEO / ArrayExpress) for everything else.
- **Interoperable** — standard formats (FASTQ, BAM, VCF, h5ad, mzML, AnnData, MuData), not proprietary blobs.
- **Reusable** — license everything (data, code, containers), provide a README, provide one-command reproduce.

## Deposition timing

| Resource | Deposit when |
|---|---|
| Raw reads (SRA / ENA / EGA) | At submission, with reviewer access |
| Processed data (GEO, ArrayExpress, PRIDE, MetaboLights) | At submission |
| Code (GitHub / Zenodo) | At submission; pin a Zenodo DOI for the version |
| Containers (BioContainers, GHCR, Quay) | At submission; pin a digest |
| Lab protocols (protocols.io) | At submission |

A paper without deposition accessions is incomplete. Reviewers increasingly enforce this; cBioPortal and HCA both refuse data without manifests.

## The "ten simple rules" body of work

A short list of papers worth re-reading:

- **Wilson et al. (2017).** Good enough practices in scientific computing. *PLoS Comput Biol.*[^wilson]
- **Sandve et al. (2013).** Ten simple rules for reproducible computational research.[^sandve]
- **Goodman et al. (2014).** Ten simple rules for the care and feeding of scientific data.[^goodman]
- **Beg et al. (2021).** Using Jupyter for reproducible scientific workflows.[^beg]

Together they fit on one page. Re-read them quarterly.

## References

[^wilson]: Wilson G, Bryan J, Cranston K, et al. Good enough practices in scientific computing. *PLoS Comput Biol.* 2017;13:e1005510. [doi:10.1371/journal.pcbi.1005510](https://doi.org/10.1371/journal.pcbi.1005510)
[^sandve]: Sandve GK, Nekrutenko A, Taylor J, Hovig E. Ten simple rules for reproducible computational research. *PLoS Comput Biol.* 2013;9:e1003285. [doi:10.1371/journal.pcbi.1003285](https://doi.org/10.1371/journal.pcbi.1003285)
[^goodman]: Goodman A, Pepe A, Blocker AW, et al. Ten simple rules for the care and feeding of scientific data. *PLoS Comput Biol.* 2014;10:e1003542. [doi:10.1371/journal.pcbi.1003542](https://doi.org/10.1371/journal.pcbi.1003542)
[^beg]: Beg M, Taka J, Kluyver T, et al. Using Jupyter for reproducible scientific workflows. *Comput Sci Eng.* 2021;23:36-46. [doi:10.1109/MCSE.2021.3052101](https://doi.org/10.1109/MCSE.2021.3052101)

1. **Wilkinson MD, Dumontier M, Aalbersberg IJ, et al.** The FAIR guiding principles for scientific data management and stewardship. *Sci Data.* 2016;3:160018. [doi:10.1038/sdata.2016.18](https://doi.org/10.1038/sdata.2016.18)

## Where to next

That closes the Computing section. From here, [Landmark → Major pipelines](../landmark/pipelines.md) catalogs the production pipelines whose digests you should be pinning, and [Data engineering → Reliability](../data-engineering/reliability.md) shows how the manifest pattern integrates with monitoring and audit.
