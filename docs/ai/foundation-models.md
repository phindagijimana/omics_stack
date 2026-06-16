# Foundation models

> Large pre-trained DNA, protein, single-cell, and clinical-text models — when adapting one beats training your own, and when the hype outpaces the result.

A **foundation model** is a model pre-trained on a large, diverse corpus with a self-supervised objective and then adapted to many downstream tasks. The genomics community is mid-shift from "train your own CNN" to "adapt a pre-trained encoder". The shift is real but uneven — for some modalities (protein structure, single-cell embedding) the new generation has clearly won; for others (variant effect from non-coding DNA) careful benchmarks show no win at all over task-specific baselines.

This chapter is the honest version of that picture.

## Why omics needs foundation models

- **Pre-training has seen more biology than any one lab cohort.** ESM-2 trained on UniRef encodes coevolution across 60+ M sequences; no in-house dataset gets close.
- **Sample-efficient downstream.** Fine-tuning a strong encoder on 200 labelled proteins regularly beats training from scratch on 5,000.
- **Cross-modality transfer.** The same protein encoder powers stability, fitness, localisation, and function heads with a different MLP each.
- **Zero-shot variant effect.** Sequence likelihood under a protein language model correlates with experimental fitness — usable without any task-specific labels.

## The landscape (as of 2026)

### DNA foundation models

| Model | Pre-training | Strength | Limit |
| --- | --- | --- | --- |
| **DNABERT** / **DNABERT-2**[^dnabert2] | Human genome, k-mer / BPE tokens | Promoter / TF binding fine-tunes | Short context (~4–10 kb effective) |
| **GENA-LM**[^gena] | Multi-species, sparse attention | 32 kb context, strong on Polish benchmarks | Less ecosystem support |
| **Nucleotide Transformer**[^nt] | ~3,200 genomes, 2.5 B params | Multi-species pre-training, strong cross-species | Compute-heavy fine-tuning |
| **HyenaDNA**[^hyena] | Human genome, implicit conv | 1 M bp context, single-nucleotide tokens | Generative quality lags transformers |
| **Evo** / **Evo 2**[^evo] | Bacterial → eukaryotic genomes | Multi-scale; generates whole genes / operons | Eukaryotic regulation still weak |

The "is this better than Basenji / Enformer for cis-regulatory prediction?" question is genuinely open — Kedzierska et al. (2023[^kedzierska]) and follow-ups show that on several benchmarks, supervised models on the right data still beat zero-shot or fine-tuned DNA LMs. Run the baseline.

### Protein foundation models

| Model | Pre-training | Strength | Limit |
| --- | --- | --- | --- |
| **ESM-2**[^esm2] | UniRef50, up to 15 B params | Embeddings, contact maps, ESMFold single-sequence structure | No structure conditioning at inference |
| **ESM-3**[^esm3] | Sequence + structure + function tokens | Multi-modal generation, programmable design | Closed-weights tiers; license terms vary |
| **ProtTrans**[^prottrans] | UniRef + BFD, encoder-decoder family | T5 / BERT / Albert variants for downstream | Older; ESM-2 usually dominates |
| **ProGen** / **ProGen2**[^progen] | Sequence, conditional on family tags | Generative; tag-conditional synthesis | Quality varies across families |
| **SaProt**[^saprot] | Sequence + Foldseek structure tokens | Structure-aware embedding, strong on function | Requires structure to tokenise |
| **AlphaFold 2 / 3**[^af3] | Sequence + MSA + templates | Best structures end-to-end | Multimer / ligand quality lags monomers |

Practical workflow: ESM-2 embeddings + a small head for any function / fitness task on < 10k labels; ESM-3 or RFdiffusion when you need to *generate*; AlphaFold 3 for structure.

### Single-cell foundation models

| Model | Pre-training | Strength | Limit |
| --- | --- | --- | --- |
| **scGPT**[^scgpt] | 33 M cells, gene-token transformer | Cell-type annotation, perturbation prediction | Sensitive to gene-vocabulary mismatch |
| **Geneformer**[^geneformer] | Genecorpus-30M, rank-encoded transformer | In-silico perturbation, transferability across tissues | Rank encoding loses absolute abundance |
| **Universal Cell Embedding (UCE)**[^uce] | 36 M cells, 8 species | Zero-shot cross-species embedding | Annotation downstream needs labels |
| **CellPLM**[^cellplm] | Spatial + dissociated cells | Spatial-aware embeddings | Smaller corpus than scGPT |
| **scFoundation**[^scfound] | 50 M cells, 100 M params | Read-depth conditioning, scalable | Validation across tasks still emerging |
| **scELMo** | LLM-derived gene embeddings | Gene-name as text token; transferable vocabulary | Heavily depends on LLM choice |

The honest assessment (Kedzierska et al. 2023[^kedzierska]; Boiarsky et al. 2023[^boiarsky]) is that on cell-type annotation benchmarks, a well-tuned scVI + kNN baseline is within noise of the foundation models. The case is stronger for *zero-shot* and *cross-species* transfer, where foundation models clearly help, and weaker for in-domain supervised tasks.

### Multi-omics and clinical models

| Model | Modality | Notes |
| --- | --- | --- |
| **scMulti**, **GeneCompass**[^genecompass] | Joint RNA + ATAC + protein | Multi-modal cell-state representation |
| **Med-PaLM 2**[^medpalm2] | Clinical text | USMLE-level QA; not for variant interpretation |
| **BioMedLM** / **PMC-LLaMA** | Biomedical literature | Open weights; useful for retrieval, summarisation |
| **GatorTron-OG**[^gatortron] | 90 B clinical-note tokens | Clinical NLP; cohort phenotyping; EHR variant linking |

For variant-to-phenotype, the clinical LLMs are useful as retrievers and report drafters, never as primary classifiers.

## Adaptation strategies

```mermaid
flowchart LR
    A[Pre-trained foundation model] --> B{How many labels?}
    B -- "< 50" --> C[Zero-shot scoring or in-context]
    B -- "50 - 5k" --> D[Linear probe or LoRA]
    B -- "5k - 100k" --> E[Full fine-tune or adapters]
    B -- "> 100k" --> F[Consider training from scratch]
```

### Zero-shot

Use the pre-trained model's own likelihood as the score:

- **Variant effect on proteins.** ESM-2 log-likelihood of WT minus mutant ≈ predicted deleteriousness (Meier et al. 2021[^meier]). The basis for **AlphaMissense** (Cheng et al. 2023[^am]).
- **Variant effect on non-coding DNA.** Enformer / Borzoi predicted-track delta; works for some tracks, fails for others.
- **Cell-type annotation.** scGPT / UCE embedding nearest-neighbour to a reference atlas.

Always benchmark against the simplest baseline (CADD, REVEL, scVI + kNN). The win rate is real but task-dependent.

### In-context (few-shot)

Some genomics LMs accept prompts; Evo can be primed with a context and generate completions. In practice, in-context is rarely the right tool for tabular downstream tasks — the LM's gradient-free adaptation is weaker than a 5-minute LoRA.

### Linear probe

Freeze the encoder, train one linear layer on the embedding. This is the *baseline you must run* before claiming a more elaborate adaptation works. If linear probing on the pre-trained embeddings is within 1 point of your fine-tuned model, the fine-tuning did nothing.

```python
import torch
from torch.utils.data import DataLoader
from sklearn.linear_model import LogisticRegression

# Embed once, then train a tiny classifier.
encoder = load_esm2()
encoder.eval()
embeds = []
with torch.no_grad():
    for batch in loader:
        h = encoder(batch["seq"].cuda()).mean(dim=1)
        embeds.append(h.cpu().numpy())
X = np.concatenate(embeds)
clf = LogisticRegression(max_iter=1000, C=1.0).fit(X, y)
```

### LoRA, adapters, prompt tuning

When linear probing is insufficient and full fine-tuning is too expensive:

- **LoRA** (Hu et al. 2022[^lora]) — inject low-rank update matrices into attention and (optionally) MLP projections; train ~0.1–1% of the parameters. Usually within 1 point of full fine-tuning at a fraction of the compute.
- **Adapters** (Houlsby et al. 2019[^adapter]) — insert a small bottleneck MLP between transformer blocks; train those weights.
- **Prefix / prompt tuning** — train a small set of soft prompt tokens prepended to the input; weakest of the three on omics but cheapest.

`peft` (PEFT library) implements all three for the Hugging Face transformer stack, including for ESM-2 / DNABERT-2 / Nucleotide Transformer.

### Full fine-tuning

Worth it when:

- You have > 10k labelled examples.
- The downstream task is far from pre-training (a TF in a non-model organism for a DNA LM; a non-natural amino-acid panel for a protein LM).
- You can afford the GPU time and the validation rigour.

Mixed precision and gradient checkpointing are mandatory; see [training mechanics](training-mechanics.md).

## The "is this really better than a baseline?" critiques

Read these before claiming a foundation-model win:

- **Kedzierska et al. (2023[^kedzierska])** — Zero-shot scGPT / Geneformer underperform simpler baselines on several cell-type annotation benchmarks.
- **Boiarsky et al. (2023[^boiarsky])** — Single-cell foundation models match but rarely beat scVI on in-distribution tasks.
- **Tang & Koo (2023[^tang])** — DNA LMs do not consistently improve over supervised CNN/transformer baselines on chromatin prediction benchmarks.
- **Notin et al. (2023[^proteingym])** — ProteinGym shows that for variant effect, smaller specialised models (EVE, Tranception) can match or beat larger general models on specific assay types.

The pattern: foundation models clearly help when (a) labels are scarce, (b) the task transfers across distributions, or (c) zero-shot is required. They help less, sometimes not at all, when you have abundant labels and an in-distribution test set.

## Honest warnings

- **Domain shift.** A model pre-trained on UniRef does not magically understand antibody CDRs, intrinsically disordered regions, or de novo designs. Validate on a held-out cohort from your population.
- **Licence terms.** ESM-3 has tiered weights with restricted commercial use; Evo and HyenaDNA are research-friendly; Med-PaLM is API-only. Read the licence before integrating into a clinical pipeline.
- **Compute.** Fine-tuning ESM-2 650M on a 10k-protein dataset needs ~16 GB GPU memory; ESM-2 15B needs ~8x A100. Plan compute and storage.
- **Reproducibility.** The pre-training datasets are often only loosely documented. If your downstream test set overlaps the pre-training corpus, the score is meaningless — see [evaluation](evaluation.md).
- **Versioning churn.** Foundation-model APIs change. Pin the model checkpoint hash, the tokenizer version, and the library version. Same discipline as any other dependency.

## Practical workflow

1. **Pick the right pre-trained model.** Match modality and species.
2. **Run linear probing first.** It is the baseline that justifies every more elaborate step.
3. **Add LoRA or adapters.** Train for a few hours; compare to the linear probe.
4. **Only then consider full fine-tuning.** And only if you have the data and the compute.
5. **Evaluate with the rigour from [evaluation](evaluation.md).** Held-out cohort, per-subgroup metrics, calibration. Foundation models do not buy you out of these.

## References

[^dnabert2]: Zhou Z, Ji Y, Li W, et al. DNABERT-2: Efficient Foundation Model and Benchmark For Multi-Species Genome. *ICLR.* 2024. [arXiv:2306.15006](https://doi.org/10.48550/arXiv.2306.15006)
[^gena]: Fishman V, Kuratov Y, Petrov M, et al. GENA-LM: a family of open-source foundational DNA language models for long sequences. *Nucleic Acids Res.* 2025;53(2):gkae1310. [doi:10.1093/nar/gkae1310](https://doi.org/10.1093/nar/gkae1310)
[^nt]: Dalla-Torre H, Gonzalez L, Mendoza-Revilla J, et al. The Nucleotide Transformer: building and evaluating robust foundation models for human genomics. *Nat Methods.* 2024. [doi:10.1038/s41592-024-02523-z](https://doi.org/10.1038/s41592-024-02523-z)
[^hyena]: Nguyen E, Poli M, Faizi M, et al. HyenaDNA: long-range genomic sequence modeling at single nucleotide resolution. *NeurIPS.* 2023. [arXiv:2306.15794](https://doi.org/10.48550/arXiv.2306.15794)
[^evo]: Nguyen E, Poli M, Durrant MG, et al. Sequence modeling and design from molecular to genome scale with Evo. *Science.* 2024;386(6723). [doi:10.1126/science.ado9336](https://doi.org/10.1126/science.ado9336)
[^esm2]: Lin Z, Akin H, Rao R, et al. Evolutionary-scale prediction of atomic-level protein structure. *Science.* 2023;379(6637):1123-1130. [doi:10.1126/science.ade2574](https://doi.org/10.1126/science.ade2574)
[^esm3]: Hayes T, Rao R, Akin H, et al. Simulating 500 million years of evolution with a language model. *bioRxiv.* 2024. [doi:10.1101/2024.07.01.600583](https://doi.org/10.1101/2024.07.01.600583)
[^prottrans]: Elnaggar A, Heinzinger M, Dallago C, et al. ProtTrans: toward understanding the language of life through self-supervised learning. *IEEE TPAMI.* 2021;44(10):7112-7127. [doi:10.1109/TPAMI.2021.3095381](https://doi.org/10.1109/TPAMI.2021.3095381)
[^progen]: Madani A, Krause B, Greene ER, et al. Large language models generate functional protein sequences across diverse families. *Nat Biotechnol.* 2023;41(8):1099-1106. [doi:10.1038/s41587-022-01618-2](https://doi.org/10.1038/s41587-022-01618-2)
[^saprot]: Su J, Han C, Zhou Y, et al. SaProt: Protein language modeling with structure-aware vocabulary. *ICLR.* 2024. [doi:10.1101/2023.10.01.560349](https://doi.org/10.1101/2023.10.01.560349)
[^af3]: Abramson J, Adler J, Dunger J, et al. Accurate structure prediction of biomolecular interactions with AlphaFold 3. *Nature.* 2024;630(8016):493-500. [doi:10.1038/s41586-024-07487-w](https://doi.org/10.1038/s41586-024-07487-w)
[^scgpt]: Cui H, Wang C, Maan H, et al. scGPT: toward building a foundation model for single-cell multi-omics using generative AI. *Nat Methods.* 2024;21(8):1470-1480. [doi:10.1038/s41592-024-02201-0](https://doi.org/10.1038/s41592-024-02201-0)
[^geneformer]: Theodoris CV, Xiao L, Chopra A, et al. Transfer learning enables predictions in network biology. *Nature.* 2023;618(7965):616-624. [doi:10.1038/s41586-023-06139-9](https://doi.org/10.1038/s41586-023-06139-9)
[^uce]: Rosen Y, Roohani Y, Agrawal A, et al. Universal Cell Embeddings: A Foundation Model for Cell Biology. *bioRxiv.* 2023. [doi:10.1101/2023.11.28.568918](https://doi.org/10.1101/2023.11.28.568918)
[^cellplm]: Wen H, Tang W, Dai X, et al. CellPLM: Pre-training of Cell Language Model Beyond Single Cells. *ICLR.* 2024. [doi:10.1101/2023.10.03.560734](https://doi.org/10.1101/2023.10.03.560734)
[^scfound]: Hao M, Gong J, Zeng X, et al. Large-scale foundation model on single-cell transcriptomics. *Nat Methods.* 2024;21(8):1481-1491. [doi:10.1038/s41592-024-02305-7](https://doi.org/10.1038/s41592-024-02305-7)
[^genecompass]: Yang X, Liu G, Feng G, et al. GeneCompass: deciphering universal gene regulatory mechanisms with a knowledge-informed cross-species foundation model. *Cell Res.* 2024;34(12):830-845. [doi:10.1038/s41422-024-01034-y](https://doi.org/10.1038/s41422-024-01034-y)
[^medpalm2]: Singhal K, Tu T, Gottweis J, et al. Towards expert-level medical question answering with large language models. *Nat Med.* 2025;31:943-950. [doi:10.1038/s41591-024-03423-7](https://doi.org/10.1038/s41591-024-03423-7)
[^gatortron]: Yang X, Chen A, PourNejatian N, et al. A large language model for electronic health records. *NPJ Digit Med.* 2022;5(1):194. [doi:10.1038/s41746-022-00742-2](https://doi.org/10.1038/s41746-022-00742-2)
[^kedzierska]: Kedzierska KZ, Crawford L, Amini AP, Lu AX. Assessing the limits of zero-shot foundation models in single-cell biology. *bioRxiv.* 2023. [doi:10.1101/2023.10.16.561085](https://doi.org/10.1101/2023.10.16.561085)
[^boiarsky]: Boiarsky R, Singh N, Buendia A, et al. A deep dive into single-cell RNA sequencing foundation models. *bioRxiv.* 2023. [doi:10.1101/2023.10.19.563100](https://doi.org/10.1101/2023.10.19.563100)
[^tang]: Tang Z, Koo PK. Evaluating the representational power of pre-trained DNA language models for regulatory genomics. *bioRxiv.* 2024. [doi:10.1101/2024.02.29.582810](https://doi.org/10.1101/2024.02.29.582810)
[^proteingym]: Notin P, Kollasch AW, Ritter D, et al. ProteinGym: large-scale benchmarks for protein design and fitness prediction. *NeurIPS.* 2023. [arXiv:2305.06823](https://doi.org/10.48550/arXiv.2305.06823)
[^meier]: Meier J, Rao R, Verkuil R, et al. Language models enable zero-shot prediction of the effects of mutations on protein function. *NeurIPS.* 2021;34. [doi:10.1101/2021.07.09.450648](https://doi.org/10.1101/2021.07.09.450648)
[^am]: Cheng J, Novati G, Pan J, et al. Accurate proteome-wide missense variant effect prediction with AlphaMissense. *Science.* 2023;381(6664):eadg7492. [doi:10.1126/science.adg7492](https://doi.org/10.1126/science.adg7492)
[^lora]: Hu EJ, Shen Y, Wallis P, et al. LoRA: Low-Rank Adaptation of Large Language Models. *ICLR.* 2022. [arXiv:2106.09685](https://doi.org/10.48550/arXiv.2106.09685)
[^adapter]: Houlsby N, Giurgiu A, Jastrzebski S, et al. Parameter-Efficient Transfer Learning for NLP. *ICML.* 2019. [arXiv:1902.00751](https://doi.org/10.48550/arXiv.1902.00751)

## Where to next

[Training mechanics](training-mechanics.md) — class imbalance, batch confounders, calibration, and the engineering details that make any of the above actually train.
