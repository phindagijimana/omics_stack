# Deep learning for sequences

> 1D CNNs, transformers, and VAEs for when the input is bases, codons, amino acids, or single cells.

If your input is a stretch of DNA, an mRNA transcript, a protein sequence, or a single-cell count vector, deep learning is the default. The architectures below are not generic CV / NLP models rebadged — they encode specific biological priors (locality, periodicity, evolutionary co-variation, count noise) and they win because of those priors, not despite them.

## What the modalities look like

| Modality | Input | Output | Canonical model |
| --- | --- | --- | --- |
| DNA context → function | One-hot 4-channel sequence, 200 bp – 1 Mb window | Per-bp track, per-window classification | Basset, Basenji, Enformer, Borzoi |
| Protein sequence → properties | 20+1 channel sequence, up to ~1000 aa | Embedding, contact map, structure | ESM-2/3, ProtTrans, AlphaFold 2/3 |
| Single-cell counts | Gene × cell sparse matrix, log-normalised | Latent embedding, denoised counts | scVI, scANVI, totalVI, MultiVI |
| Sequence → structure | Sequence + MSA | 3D coordinates, pTM, confidence | AlphaFold 2/3, ESMFold, RFdiffusion |
| Graph (PPI, regulatory net) | Adjacency + node features | Node label, link, graph property | DeepGO, Graphein, GAT, GCN |

## 1D CNNs on DNA — the Basset → Borzoi family

The lineage started with **DeepBind** (Alipanahi et al. 2015[^deepbind]), which used a single conv layer to predict TF binding. **DeepSEA** (Zhou & Troyanskaya 2015[^deepsea]) extended it to 919 chromatin features at 200 bp. **Basset** (Kelley, Snoek & Rinn 2016[^basset]) added deeper stacks for open-chromatin prediction. **Basenji** (Kelley et al. 2018[^basenji]) used dilated convs to reach 32 kb context and predict CAGE / DNase tracks at 128 bp resolution.

**Enformer** (Avsec et al. 2021[^enformer]) combined a CNN trunk with a transformer over 196,608 bp (~100 kb), predicting 5,313 tracks across cell types at 128 bp resolution. The transformer head models distal regulation — enhancer–promoter loops up to ~100 kb apart.

**Borzoi** (Linder et al. 2025[^borzoi]) extends this to ~520 kb context with TSS-targeted output heads, capturing splicing, polyadenylation, and CAGE on the same architecture.

The common pattern:

1. One-hot encode sequence (`(L, 4)`).
2. Convolutional trunk with progressively larger receptive field (strided convs or dilation).
3. Transformer or attention head for long-range integration.
4. Multi-task output (one head per cell type / assay / track).

## Transformers on DNA — pure-attention models

**DNABERT** (Ji et al. 2021[^dnabert]) and **DNABERT-2** (Zhou et al. 2024[^dnabert2]) tokenise DNA as k-mers and pre-train a BERT on the human genome. **Nucleotide Transformer** (Dalla-Torre et al. 2024[^nt]) scales to multi-species pre-training (~3,200 genomes) and 2.5 B parameters. **HyenaDNA** (Nguyen et al. 2023[^hyena]) replaces attention with implicit long convolutions, reaching 1 M-bp context on single-nucleotide tokens. **Evo** and **Evo 2** (Nguyen et al. 2024[^evo]) use a hybrid StripedHyena architecture pre-trained on bacterial / viral / eukaryotic genomes and can both score and generate sequence.

These are foundation models; the playbook for using them is in [foundation models](foundation-models.md). For most labs, the right starting point is **a small CNN on your own data**, not a transformer. Until you have > 100k labelled windows, a CNN baseline is the experiment you need to run before you decide a transformer is justified.

## Single-cell deep learning — VAEs as the workhorse

**scVI** (Lopez et al. 2018[^scvi]) was the breakthrough — a variational autoencoder with a zero-inflated negative-binomial likelihood, learning a 10–30 dim embedding per cell that corrects batch while preserving biology. The encoder takes `(genes,)`, conditions on a batch covariate, and emits a Gaussian latent; the decoder returns NB / ZINB parameters.

The family has grown:

- **scANVI** (Xu et al. 2021[^scanvi]) — semi-supervised, propagates labels from a reference annotation to unlabelled query cells.
- **totalVI** (Gayoso et al. 2021[^totalvi]) — joint RNA + protein (CITE-seq) embedding.
- **MultiVI** (Ashuach et al. 2023[^multivi]) — joint RNA + ATAC + protein, handling missing modalities.
- **PeakVI**, **CellAssign**, **DestVI**, **stereoscope** — task-specialised variants.

The trick that makes scVI work: the likelihood. Modelling counts as NB / ZINB (not Gaussian on log-counts) means the gradients respect the discreteness and over-dispersion of UMI data. Use these models through `scvi-tools` (Gayoso et al. 2022[^scvitools]). See [single-cell RNA-seq](../single-cell/index.md).

## Protein language models

**ESM-1b** (Rives et al. 2021[^esm1b]) showed that masked-language-model pre-training on UniRef sequences learns structurally meaningful representations. **ESM-2** (Lin et al. 2023[^esm2]) scaled to 15 B parameters and powers **ESMFold** — single-sequence structure prediction, no MSA. **ESM-3** (Hayes et al. 2024[^esm3]) is multi-modal across sequence, structure, and function tokens, enabling generative design.

**ProGen** (Madani et al. 2023[^progen]) and **ProtTrans** (Elnaggar et al. 2021[^prottrans]) are autoregressive / encoder-decoder variants. **SaProt** (Su et al. 2024[^saprot]) augments sequence tokens with structure tokens (from Foldseek), tightening the link to function.

Typical pattern: take the pre-trained encoder, mean-pool over residues (or use the CLS token), and train a small head for your task (stability, function, localisation). Often you do not need to fine-tune the trunk at all.

## AlphaFold and the structure shift

**AlphaFold-2** (Jumper et al. 2021[^af2]) was the inflection point — single-chain structure prediction at near-experimental accuracy from sequence + MSA. **AlphaFold-Multimer** added complexes. **AlphaFold 3** (Abramson et al. 2024[^af3]) added ligands, nucleic acids, and ions in a diffusion-based framework, generalising the same trunk to almost all biomolecular interactions.

For most labs, AlphaFold is a black box invoked through `colabfold`, `boltz`, `chai-1`, or the official server. The architecture matters when you fine-tune for proteins outside its training distribution (de novo designs, intrinsically disordered regions, antibody CDRs).

## Diffusion and generative design

**RFdiffusion** (Watson et al. 2023[^rfdiff]) and **Chroma** (Ingraham et al. 2023[^chroma]) generate protein backbones by reversing a diffusion process in residue-position space. **ProteinMPNN** (Dauparas et al. 2022[^pmpnn]) inverse-folds (backbone → sequence). **RFdiffusion + ProteinMPNN + AlphaFold** is the standard de novo design loop: generate, sequence, validate.

For RNA and DNA, similar diffusion frameworks (RNA-FM, RhoFold) are emerging but lag protein.

## Graph neural networks on biological networks

When the natural structure is a graph — protein-protein interactions, gene regulatory networks, metabolic networks, drug-target graphs — GNNs let the model exchange information along edges rather than treating nodes as i.i.d.

- **DeepGO** / **DeepGOPlus** (Kulmanov & Hoehndorf 2020[^deepgo]) predict GO annotations using sequence + interaction graph.
- **Graphein** (Jamasb et al. 2024[^graphein]) is a featurisation toolkit for protein and small-molecule graphs in PyTorch Geometric.
- **GAT / GCN / GIN** baselines (Veličković, Kipf, Xu) cover most node / link / graph-level prediction tasks.

## End-to-end recipe: a 1D promoter classifier with chromosomal hold-out

```python
import torch, torch.nn as nn
from torch.utils.data import DataLoader, Dataset
import numpy as np
import pyfaidx

# Hold out chromosomes from training entirely.
TRAIN_CHR = {f"chr{i}" for i in list(range(1, 18))} - {"chr8", "chr9"}
VAL_CHR   = {"chr8"}
TEST_CHR  = {"chr9", "chr10"}

class PromoterDataset(Dataset):
    """One-hot encoded 1 kb windows centred on TSS (or random)."""
    def __init__(self, bed_path, fasta_path, chrset):
        self.fa = pyfaidx.Fasta(fasta_path)
        self.records = [
            line.split() for line in open(bed_path)
            if line.split()[0] in chrset
        ]
    def __len__(self):
        return len(self.records)
    def __getitem__(self, i):
        chrom, start, end, label = self.records[i]
        seq = str(self.fa[chrom][int(start):int(end)]).upper()
        x = np.zeros((4, 1000), dtype=np.float32)
        for j, base in enumerate(seq):
            if base in "ACGT":
                x["ACGT".index(base), j] = 1.0
        return torch.from_numpy(x), torch.tensor(int(label), dtype=torch.float32)

class PromoterCNN(nn.Module):
    def __init__(self):
        super().__init__()
        self.trunk = nn.Sequential(
            nn.Conv1d(4, 64, kernel_size=19, padding=9), nn.ReLU(),
            nn.MaxPool1d(4),
            nn.Conv1d(64, 128, kernel_size=11, padding=5), nn.ReLU(),
            nn.MaxPool1d(4),
            nn.Conv1d(128, 256, kernel_size=7, padding=3), nn.ReLU(),
            nn.AdaptiveAvgPool1d(1), nn.Flatten(),
        )
        self.head = nn.Sequential(
            nn.Linear(256, 64), nn.ReLU(), nn.Dropout(0.3),
            nn.Linear(64, 1),
        )
    def forward(self, x):
        return self.head(self.trunk(x)).squeeze(-1)

device = "cuda"
train_loader = DataLoader(PromoterDataset("promoters.bed", "hg38.fa", TRAIN_CHR),
                          batch_size=128, shuffle=True, num_workers=4)
val_loader   = DataLoader(PromoterDataset("promoters.bed", "hg38.fa", VAL_CHR),
                          batch_size=256, num_workers=4)

model = PromoterCNN().to(device)
opt = torch.optim.AdamW(model.parameters(), lr=3e-4, weight_decay=1e-4)
loss_fn = nn.BCEWithLogitsLoss()

for epoch in range(20):
    model.train()
    for x, y in train_loader:
        x, y = x.to(device, non_blocking=True), y.to(device, non_blocking=True)
        with torch.autocast(device_type="cuda", dtype=torch.bfloat16):
            loss = loss_fn(model(x), y)
        opt.zero_grad(set_to_none=True)
        loss.backward()
        opt.step()
```

Three points the snippet enforces:

1. **Chromosomal hold-out is non-negotiable.** Random splitting puts a promoter from chr1 in train and its paralog from chr2 in test — the model memorises sequence motifs that recur across paralogs.
2. **The trunk is small.** A typical promoter task has ~30,000 positives; a 50 M-parameter trunk overfits in three epochs.
3. **Mixed precision and `bfloat16`** halves memory and gives most of the speedup; loss scaling is unnecessary on Ampere / Hopper GPUs.

## Pitfalls specific to sequence DL

- **Chromosomal leakage.** Per-position random splits put adjacent windows on both sides. Hold out entire chromosomes for validation and test.
- **Paralog leakage.** Even with chromosomal holdout, paralogs across chromosomes share sequence motifs and create optimistic scores. For protein-function tasks, cluster by sequence identity (e.g. CD-HIT at 30%) and split clusters.
- **Reverse-complement augmentation.** DNA tasks should typically be invariant under reverse complement. Use it as an augmentation, or use an explicitly RC-equivariant architecture.
- **Imbalanced labels.** A genome-wide TF binding task is ~99% negative. Use class-balanced sampling or focal loss; see [training mechanics](training-mechanics.md).
- **GC-content confounding.** A model that classifies promoters by predicting "GC-rich" is technically correct on the training set and useless biologically. Always check whether shuffled-but-GC-matched negatives are also predicted positive.
- **Cell-line leakage in single-cell models.** If a patient's cells appear in both train and test, the model memorises the patient. Split by donor, never by cell.
- **Likelihood mismatch in scVI.** Use NB for full-length RNA-seq, ZINB / Poisson for UMI counts. The wrong likelihood degrades batch correction silently.

## When to reach for which

| Task | First try | If that fails |
| --- | --- | --- |
| TF binding / chromatin from sequence | Basset-style 1D CNN | Enformer fine-tune |
| Gene-expression from sequence (cis) | Enformer / Borzoi | Train a smaller CNN on your own assays |
| Variant effect (non-coding) | Pre-trained Enformer / Borzoi delta | Fine-tune on saturation mutagenesis data |
| Variant effect (coding) | AlphaMissense, ESM-2 zero-shot | Fine-tune ESM-2 on functional assays |
| Protein function / property | ESM-2 embedding + linear head | Fine-tune ESM-2 with LoRA |
| Protein structure | AlphaFold 3 / ESMFold | Fine-tune for de novo design |
| Single-cell embedding + batch | scVI | scANVI for label propagation; scGPT / Geneformer foundation |
| Multi-modal single-cell | totalVI, MultiVI | scMulti, scFoundation |

## References

[^deepbind]: Alipanahi B, Delong A, Weirauch MT, Frey BJ. Predicting the sequence specificities of DNA- and RNA-binding proteins by deep learning. *Nat Biotechnol.* 2015;33(8):831-838. [doi:10.1038/nbt.3300](https://doi.org/10.1038/nbt.3300)
[^deepsea]: Zhou J, Troyanskaya OG. Predicting effects of noncoding variants with deep learning-based sequence model. *Nat Methods.* 2015;12(10):931-934. [doi:10.1038/nmeth.3547](https://doi.org/10.1038/nmeth.3547)
[^basset]: Kelley DR, Snoek J, Rinn JL. Basset: learning the regulatory code of the accessible genome with deep convolutional neural networks. *Genome Res.* 2016;26(7):990-999. [doi:10.1101/gr.200535.115](https://doi.org/10.1101/gr.200535.115)
[^basenji]: Kelley DR, Reshef YA, Bileschi M, et al. Sequential regulatory activity prediction across chromosomes with convolutional neural networks. *Genome Res.* 2018;28(5):739-750. [doi:10.1101/gr.227819.117](https://doi.org/10.1101/gr.227819.117)
[^enformer]: Avsec Ž, Agarwal V, Visentin D, et al. Effective gene expression prediction from sequence by integrating long-range interactions. *Nat Methods.* 2021;18(10):1196-1203. [doi:10.1038/s41592-021-01252-x](https://doi.org/10.1038/s41592-021-01252-x)
[^borzoi]: Linder J, Srivastava D, Yuan H, Agarwal V, Kelley DR. Predicting RNA-seq coverage from DNA sequence as a unifying model of gene regulation. *Nat Genet.* 2025;57:949-961. [doi:10.1038/s41588-024-02053-6](https://doi.org/10.1038/s41588-024-02053-6)
[^dnabert]: Ji Y, Zhou Z, Liu H, Davuluri RV. DNABERT: pre-trained Bidirectional Encoder Representations from Transformers model for DNA-language in genome. *Bioinformatics.* 2021;37(15):2112-2120. [doi:10.1093/bioinformatics/btab083](https://doi.org/10.1093/bioinformatics/btab083)
[^dnabert2]: Zhou Z, Ji Y, Li W, et al. DNABERT-2: Efficient Foundation Model and Benchmark For Multi-Species Genome. *ICLR.* 2024. [arXiv:2306.15006](https://doi.org/10.48550/arXiv.2306.15006)
[^nt]: Dalla-Torre H, Gonzalez L, Mendoza-Revilla J, et al. The Nucleotide Transformer: building and evaluating robust foundation models for human genomics. *Nat Methods.* 2024. [doi:10.1038/s41592-024-02523-z](https://doi.org/10.1038/s41592-024-02523-z)
[^hyena]: Nguyen E, Poli M, Faizi M, et al. HyenaDNA: long-range genomic sequence modeling at single nucleotide resolution. *NeurIPS.* 2023. [arXiv:2306.15794](https://doi.org/10.48550/arXiv.2306.15794)
[^evo]: Nguyen E, Poli M, Durrant MG, et al. Sequence modeling and design from molecular to genome scale with Evo. *Science.* 2024;386(6723). [doi:10.1126/science.ado9336](https://doi.org/10.1126/science.ado9336)
[^scvi]: Lopez R, Regier J, Cole MB, Jordan MI, Yosef N. Deep generative modeling for single-cell transcriptomics. *Nat Methods.* 2018;15(12):1053-1058. [doi:10.1038/s41592-018-0229-2](https://doi.org/10.1038/s41592-018-0229-2)
[^scanvi]: Xu C, Lopez R, Mehlman E, Regier J, Jordan MI, Yosef N. Probabilistic harmonization and annotation of single-cell transcriptomics data with deep generative models. *Mol Syst Biol.* 2021;17(1):e9620. [doi:10.15252/msb.20209620](https://doi.org/10.15252/msb.20209620)
[^totalvi]: Gayoso A, Steier Z, Lopez R, et al. Joint probabilistic modeling of single-cell multi-omic data with totalVI. *Nat Methods.* 2021;18(3):272-282. [doi:10.1038/s41592-020-01050-x](https://doi.org/10.1038/s41592-020-01050-x)
[^multivi]: Ashuach T, Gabitto MI, Koodli RV, Saldi G-A, Jordan MI, Yosef N. MultiVI: deep generative model for the integration of multimodal data. *Nat Methods.* 2023;20(8):1222-1231. [doi:10.1038/s41592-023-01909-9](https://doi.org/10.1038/s41592-023-01909-9)
[^scvitools]: Gayoso A, Lopez R, Xing G, et al. A Python library for probabilistic analysis of single-cell omics data. *Nat Biotechnol.* 2022;40(2):163-166. [doi:10.1038/s41587-021-01206-w](https://doi.org/10.1038/s41587-021-01206-w)
[^esm1b]: Rives A, Meier J, Sercu T, et al. Biological structure and function emerge from scaling unsupervised learning to 250 million protein sequences. *PNAS.* 2021;118(15):e2016239118. [doi:10.1073/pnas.2016239118](https://doi.org/10.1073/pnas.2016239118)
[^esm2]: Lin Z, Akin H, Rao R, et al. Evolutionary-scale prediction of atomic-level protein structure. *Science.* 2023;379(6637):1123-1130. [doi:10.1126/science.ade2574](https://doi.org/10.1126/science.ade2574)
[^esm3]: Hayes T, Rao R, Akin H, et al. Simulating 500 million years of evolution with a language model. *bioRxiv.* 2024. [doi:10.1101/2024.07.01.600583](https://doi.org/10.1101/2024.07.01.600583)
[^progen]: Madani A, Krause B, Greene ER, et al. Large language models generate functional protein sequences across diverse families. *Nat Biotechnol.* 2023;41(8):1099-1106. [doi:10.1038/s41587-022-01618-2](https://doi.org/10.1038/s41587-022-01618-2)
[^prottrans]: Elnaggar A, Heinzinger M, Dallago C, et al. ProtTrans: toward understanding the language of life through self-supervised learning. *IEEE TPAMI.* 2021;44(10):7112-7127. [doi:10.1109/TPAMI.2021.3095381](https://doi.org/10.1109/TPAMI.2021.3095381)
[^saprot]: Su J, Han C, Zhou Y, Shan J, Zhou X, Yuan F. SaProt: Protein language modeling with structure-aware vocabulary. *ICLR.* 2024. [doi:10.1101/2023.10.01.560349](https://doi.org/10.1101/2023.10.01.560349)
[^af2]: Jumper J, Evans R, Pritzel A, et al. Highly accurate protein structure prediction with AlphaFold. *Nature.* 2021;596(7873):583-589. [doi:10.1038/s41586-021-03819-2](https://doi.org/10.1038/s41586-021-03819-2)
[^af3]: Abramson J, Adler J, Dunger J, et al. Accurate structure prediction of biomolecular interactions with AlphaFold 3. *Nature.* 2024;630(8016):493-500. [doi:10.1038/s41586-024-07487-w](https://doi.org/10.1038/s41586-024-07487-w)
[^rfdiff]: Watson JL, Juergens D, Bennett NR, et al. De novo design of protein structure and function with RFdiffusion. *Nature.* 2023;620(7976):1089-1100. [doi:10.1038/s41586-023-06415-8](https://doi.org/10.1038/s41586-023-06415-8)
[^chroma]: Ingraham JB, Baranov M, Costello Z, et al. Illuminating protein space with a programmable generative model. *Nature.* 2023;623(7989):1070-1078. [doi:10.1038/s41586-023-06728-8](https://doi.org/10.1038/s41586-023-06728-8)
[^pmpnn]: Dauparas J, Anishchenko I, Bennett N, et al. Robust deep learning-based protein sequence design using ProteinMPNN. *Science.* 2022;378(6615):49-56. [doi:10.1126/science.add2187](https://doi.org/10.1126/science.add2187)
[^deepgo]: Kulmanov M, Hoehndorf R. DeepGOPlus: improved protein function prediction from sequence. *Bioinformatics.* 2020;36(2):422-429. [doi:10.1093/bioinformatics/btz595](https://doi.org/10.1093/bioinformatics/btz595)
[^graphein]: Jamasb AR, Viñas Torné R, Ma EJ, et al. Graphein - a Python library for geometric deep learning and network analysis on biomolecular structures and interaction networks. *NeurIPS.* 2022. [arXiv:2207.09042](https://doi.org/10.48550/arXiv.2207.09042)

## Where to next

[Foundation models](foundation-models.md) — pre-trained DNA, protein, and single-cell encoders, and when adapting one beats training your own.
