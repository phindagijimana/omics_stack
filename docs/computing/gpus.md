# GPUs for omics

> Where the GPU wins, where it doesn't, and which one to buy.

The GPU revolution arrived in genomics later than in vision and language, but it has arrived. Variant callers, alignment, protein structure, and the entire single-cell foundation-model wave are now GPU-first. Most VCF manipulation, most short-read aligners, and most R-based statistics are still happily CPU-bound.

## Where GPUs actually help

| Workload | CPU baseline | GPU speedup | Tool |
|---|---|---|---|
| DeepVariant inference | ~4 h / WGS | ~10× | [DeepVariant](https://github.com/google/deepvariant) |
| GATK HaplotypeCaller | ~10 h / WGS | ~15-50× | [Parabricks `haplotypecaller`](https://docs.nvidia.com/clara/parabricks/) |
| BWA-MEM alignment | ~6 h / WGS | ~10× | Parabricks `fq2bam` |
| Mutect2 somatic | ~12 h / WGS pair | ~15× | Parabricks `mutectcaller` |
| AlphaFold-2 (one protein) | days | ~hours | OpenFold, ColabFold |
| AlphaFold-3 / AlphaFold-Multimer | impractical | minutes-hours | DeepMind weights, OpenFold |
| ESM-2 / ESM-3 embedding | impractical | minutes per 10⁴ proteins | facebookresearch/esm |
| scVI training | hours | minutes | scvi-tools (lightning) |
| scGPT / Geneformer fine-tune | impractical | hours-day | scGPT, Geneformer |
| RFdiffusion protein design | impractical | minutes per design | RFdiffusion |
| Spatial transcriptomics deconvolution (cell2location, Tangram) | hours | minutes | scvi-tools, Tangram |

## Where GPUs *don't* help

- Most VCF manipulation (bcftools, vcftools, vcfanno) — CPU + memory.
- samtools / bcftools sort, index, view — CPU + I/O.
- STAR / HISAT2 RNA alignment — CPU; the GPU port (STAR-CUDA) has not become a default.
- Most R-based statistics (DESeq2, edgeR, limma) — CPU + memory.
- Most workflow orchestration (Nextflow, Snakemake) — CPU + scheduling.
- ATAC-seq peak calling (MACS3) — CPU.
- Variant annotation (VEP, snpEff, vcfanno) — CPU + database I/O.

The pattern: if the algorithm is **per-record sequential or memory-traversal heavy**, the GPU is wasted silicon. If the algorithm is **a deep neural network or a dense linear-algebra kernel** at the heart, a GPU is a 10-100× speedup.

## Picking the right GPU

A non-exhaustive shopping guide as of 2026:

| GPU | VRAM | FP16/BF16 TFLOPs | $$$ | Sweet spot |
|---|---|---|---|---|
| **NVIDIA H100 (SXM/PCIe)** | 80 GB HBM3 | ~990 | Very high | scGPT / Geneformer training, AF-3 production, Parabricks at scale |
| **NVIDIA H200** | 141 GB HBM3e | ~1000 | Very high | Memory-bound LLM-style models, ESM-3 inference |
| **NVIDIA L40S** | 48 GB GDDR6 | ~360 | High | scVI training, RNAfold inference, on-prem inference servers |
| **NVIDIA A100 (40/80 GB)** | 40/80 GB HBM2e | ~312 | High, older | Still excellent for DeepVariant + Parabricks; widespread in HPC |
| **NVIDIA RTX 6000 Ada** | 48 GB GDDR6 | ~360 | Mid-high | Single-workstation scVI, AlphaFold, small fine-tunes |
| **NVIDIA RTX 4090 / 5090** | 24 GB / 32 GB GDDR7 | ~330/~420 | Mid | Dev workstation, small models, prototyping |
| **NVIDIA RTX 3090 / older** | 24 GB | ~140 | Used | Adequate for DeepVariant, scVI, small AF-2 runs |
| **AMD MI250X / MI300X** | 64-128 GB HBM | ~300-650 | High | ROCm-supported workloads; limited bioinformatics ecosystem |

Pragmatic rules:

- **VRAM is the binding constraint.** Single-cell foundation models, AlphaFold-3, large ESM, all need ≥ 40 GB. A 24 GB card forces gradient checkpointing or model sharding.
- **HBM matters when memory-bound.** ESM inference, AF-3, single-cell FM fine-tuning are bandwidth-bound — H100 / H200 dominate.
- **Compute matters when FLOPs-bound.** DeepVariant, Parabricks, scVI are FLOPs-bound — L40S / A100 / 4090 are excellent value.
- **Consumer cards on cluster nodes are usually disallowed.** Plan around A100 / H100 / L40S in shared HPC contexts.

## Parabricks — the GATK accelerator

NVIDIA Parabricks reimplements the GATK Best Practices on GPU. Same input (FASTQ), same output (VCF, identical to GATK at the byte level for the supported tools), 15-50× faster.

```bash
apptainer pull docker://nvcr.io/nvidia/clara/clara-parabricks:4.3.0-1

apptainer exec --nv \
    --bind /data:/data \
    clara-parabricks_4.3.0-1.sif \
    pbrun fq2bam \
        --ref /data/ref/GRCh38.fa \
        --in-fq /data/sample_R1.fq.gz /data/sample_R2.fq.gz \
        --out-bam /data/sample.bam

apptainer exec --nv \
    clara-parabricks_4.3.0-1.sif \
    pbrun deepvariant \
        --ref /data/ref/GRCh38.fa \
        --in-bam /data/sample.bam \
        --out-variants /data/sample.vcf.gz
```

On a single A100, a 30× WGS goes FASTQ → VCF in ~45 minutes. CPU equivalent is ~30 hours. The per-sample cost on a $3/hour A100 instance is ~$2.25 of compute. The Parabricks license is per-GPU per year.

## Mixed precision and memory tricks

For training (scVI, scGPT, ESM fine-tune):

```python
import torch
from torch.cuda.amp import autocast, GradScaler

scaler = GradScaler()
for x, y in loader:
    optimiser.zero_grad()
    with autocast(dtype=torch.bfloat16):
        out = model(x)
        loss = criterion(out, y)
    scaler.scale(loss).backward()
    scaler.step(optimiser)
    scaler.update()
```

BF16 (Brace-Float) is the modern default on H100 / L40S / 4090 — wider dynamic range than FP16, fewer NaN headaches. Mixed precision halves memory and roughly doubles throughput.

For inference on memory-bound models (large ESM, AF-3, scGPT):

- **Gradient checkpointing** — trade 25-50% throughput for ~3× memory savings.
- **Flash Attention 3 / xFormers** — drop-in attention replacement with much lower memory.
- **Quantisation (INT8 / INT4)** — `bitsandbytes`, AWQ, GPTQ. Mostly for LLMs but increasingly used for protein and single-cell models.
- **Tensor / sequence parallelism** — for genuinely too-large models, split across multiple GPUs (DeepSpeed, FSDP, Megatron-LM).

## Profiling

Before optimising, measure. Two tools:

```bash
# What is the GPU doing right now
nvidia-smi dmon -s pucvmet     # power, util, clock, voltage, memory, etc.
nvtop                          # htop for GPUs
```

```python
# In code
from torch.profiler import profile, ProfilerActivity
with profile(activities=[ProfilerActivity.CUDA], record_shapes=True) as prof:
    model(batch)
print(prof.key_averages().table(sort_by="cuda_time_total", row_limit=10))
```

If `nvidia-smi` shows 30% utilisation and `nvtop` shows high memory, the bottleneck is *data loading*, not compute. Move preprocessing to the dataloader workers; use `pin_memory=True`; use `num_workers ≥ 8`. The single most common GPU bottleneck in scVI / scGPT training is the CPU-side dataloader.

## When *not* to buy a GPU

- You're calling variants once a month on a few samples. Use a cloud A100 for an hour; you'll spend less than the electricity on an on-prem card.
- Your workload is pandas, R, samtools. A 64-core CPU node is better value.
- You need 1 PB of VRAM. A100/H100 nodes with 8-way NVLink are the only credible answer; budget accordingly.

## References

1. **Bell C, Petros M, Boyd I, et al.** NVIDIA Parabricks: scalable GPU-accelerated genomics. *NVIDIA Developer*. 2023. [https://developer.nvidia.com/clara/parabricks](https://developer.nvidia.com/clara/parabricks)
2. **Poplin R, Chang PC, Alexander D, et al.** A universal SNP and small-indel variant caller using deep neural networks. *Nat Biotechnol.* 2018;36:983-987. [doi:10.1038/nbt.4235](https://doi.org/10.1038/nbt.4235)
3. **Jumper J, Evans R, Pritzel A, et al.** Highly accurate protein structure prediction with AlphaFold. *Nature.* 2021;596:583-589. [doi:10.1038/s41586-021-03819-2](https://doi.org/10.1038/s41586-021-03819-2)
4. **Abramson J, Adler J, Dunger J, et al.** Accurate structure prediction of biomolecular interactions with AlphaFold 3. *Nature.* 2024;630:493-500. [doi:10.1038/s41586-024-07487-w](https://doi.org/10.1038/s41586-024-07487-w)
5. **Lopez R, Regier J, Cole MB, Jordan MI, Yosef N.** Deep generative modeling for single-cell transcriptomics. *Nat Methods.* 2018;15:1053-1058. [doi:10.1038/s41592-018-0229-2](https://doi.org/10.1038/s41592-018-0229-2)
6. **Dao T, Fu DY, Ermon S, Rudra A, Ré C.** FlashAttention: fast and memory-efficient exact attention with IO-awareness. *NeurIPS.* 2022. [arXiv:2205.14135](https://arxiv.org/abs/2205.14135)

## Where to next

[Reproducibility checklist](reproducibility.md) — locking GPU runs to specific CUDA + driver + library versions so the model you trained today reproduces tomorrow.
