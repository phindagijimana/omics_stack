# Trajectories & cell–cell communication

> Inferring direction and dialogue. Pseudotime, RNA velocity, and the methods that infer who is talking to whom.

Once you have annotated clusters ([scRNA-seq](scrnaseq.md)), two questions almost always come next: *what is the order of cell states?* and *which cell types are signalling to which?* This chapter covers the standard tools and the caveats that make both questions harder than they look.

## Pseudotime

A clustering tells you discrete states. **Pseudotime** orders cells along a continuous axis — typically a differentiation, response, or progression axis.

| Tool | Method | When to pick |
|---|---|---|
| **Monocle 3**[^monocle3] | UMAP + principal-graph fit | Multi-lineage trees, branching trajectories |
| **Slingshot**[^slingshot] | MST over cluster centroids + curve smoothing | One or a few well-defined lineages |
| **PAGA**[^paga] | Coarse-grained graph of cluster connectivity | Many clusters; want a topology summary before fitting |
| **dpt** (Diffusion Pseudotime)[^dpt] | Random-walk distance from a root | Clean, monotonic trajectories |

```python
import scanpy as sc

sc.pp.neighbors(adata, n_neighbors=15, use_rep="X_scVI")
sc.tl.umap(adata)
sc.tl.paga(adata, groups="leiden")
sc.pl.paga(adata, threshold=0.05)

# Choose a root cell (e.g. earliest in vivo time-point)
adata.uns["iroot"] = (adata.obs["timepoint"] == "day0").to_numpy().nonzero()[0][0]
sc.tl.dpt(adata)
sc.pl.umap(adata, color=["leiden", "dpt_pseudotime"])
```

PAGA + dpt is the modern scanpy-native default. Slingshot is the R-side equivalent; Monocle 3 still leads when the topology is complex.

## RNA velocity — direction along the trajectory

Pseudotime gives an order but not a *direction*. **RNA velocity** estimates direction from the ratio of unspliced (intronic) to spliced (exonic) reads — the intuition being that a freshly transcribed gene has more unspliced reads than its splicing-equilibrium fraction.

| Tool | Model | Notes |
|---|---|---|
| **velocyto**[^velocyto] | Steady-state | First implementation; superseded |
| **scVelo**[^scvelo] | Steady-state + dynamical | Standard 2020-2022 default |
| **veloVI**[^velovi] | Bayesian VAE | Calibrates uncertainty |
| **dynamo**[^dynamo] | Tensor field + perturbation prediction | Most ambitious; biggest learning curve |

```python
import scvelo as scv

scv.pp.filter_and_normalize(adata, min_shared_counts=20, n_top_genes=2000)
scv.pp.moments(adata, n_pcs=30, n_neighbors=30)
scv.tl.recover_dynamics(adata, n_jobs=8)
scv.tl.velocity(adata, mode="dynamical")
scv.tl.velocity_graph(adata)
scv.pl.velocity_embedding_stream(adata, basis="umap", color="leiden")
```

### When *not* to trust velocity

RNA velocity is widely used and widely misused. Two cautionary papers should be required reading:

- **Bergen et al. (2024)**[^bergen2024] — the same group that wrote scVelo lays out failure modes: time-point–dependent kinetics, multiple kinetic regimes per gene, transcriptional bursting violating steady-state assumptions.
- **Gorin et al. (2022)**[^gorin] — pure mathematics: the unspliced/spliced ratio depends on a kinetic parameter that is not identifiable from a single snapshot.

The decision rule: **don't publish a velocity-derived direction without an orthogonal validation** (a perturbation, a time course, a known lineage marker, or a lineage-tracing barcode).

## CellRank — pseudotime + velocity + biology

[**CellRank 2**[^cellrank]](https://cellrank.readthedocs.io/) is the Markov-chain framework that combines pseudotime, velocity, similarity, and external priors into a single fate-probability calculation. Practically:

```python
import cellrank as cr

vk = cr.kernels.VelocityKernel(adata).compute_transition_matrix()
ck = cr.kernels.ConnectivityKernel(adata).compute_transition_matrix()
combined = 0.8 * vk + 0.2 * ck

g = cr.estimators.GPCCA(combined)
g.compute_schur(n_components=20)
g.compute_macrostates(n_states=4, cluster_key="leiden")
g.compute_fate_probabilities()
g.plot_fate_probabilities(same_plot=False, basis="umap")
```

CellRank lets you compute *fate probabilities* (what fraction of trajectories starting here end at terminal state X), driver genes per fate, and lineage-resolved differential expression.

## Cell–cell communication

The biology question: cell type A sees a ligand secreted by cell type B and responds. The computational proxy: look at ligand–receptor pair expression patterns across clusters.

| Tool | Approach | Notes |
|---|---|---|
| **CellPhoneDB**[^cellphonedb] | Curated L–R database, permutation test | Original. Still widely cited. |
| **CellChat**[^cellchat] | Pathway-level aggregation, signalling-network inference | Best for pathway-level summaries |
| **NicheNet**[^nichenet] | L–R + downstream signalling + target-gene prediction | Predictions go all the way to downstream gene programs |
| **LIANA / LIANA+**[^liana] | Aggregator across multiple methods + consensus | Modern default for robustness |
| **Squidpy / COMMOT** | Spatially-aware L–R inference | Required if you have spatial data |

```python
import liana as li

li.mt.rank_aggregate(
    adata,
    groupby="cell_type",
    resource_name="consensus",
    expr_prop=0.1,
    verbose=True,
)
li.pl.dotplot(adata, colour="magnitude_rank", size="specificity_rank",
              source_labels=["B cell"], target_labels=["T cell"], top_n=10)
```

### Limits to advertise honestly

- **Co-expression ≠ communication.** Two cells expressing a ligand and receptor in the same dataset does not prove they are signalling, only that the molecular substrate is present.
- **Spatial context matters.** Two cell types signalling at 50 µm in a tissue context vs the same two types in different anatomical compartments are very different stories. Squidpy / COMMOT incorporate spatial context; the dissociated-tissue tools do not.
- **Downstream effects need orthogonal data.** A predicted L–R interaction is a hypothesis; confirming it requires perturbation (e.g. receptor blockade), spatial proteomics, or matched bulk validation.

## Putting it together

A well-structured trajectory + communication analysis typically goes:

```mermaid
flowchart LR
    A[Annotated AnnData] --> B[PAGA + UMAP]
    B --> C[Velocity scVelo / veloVI]
    B --> D[Pseudotime dpt / Slingshot]
    C --> E[CellRank fate probabilities]
    D --> E
    E --> F[Driver genes + DE along lineage]
    A --> G[LIANA / CellChat / NicheNet]
    G --> H[L–R networks per lineage]
    F --> I[Joint interpretation]
    H --> I
    style A fill:#fff,stroke:#888
    style I fill:#e0fff0,stroke:#444
```

The output is a story about *which cells go where, by which signalling*. The story is only as strong as the orthogonal validation behind it.

## References

[^monocle3]: Cao J, Spielmann M, Qiu X, et al. The single-cell transcriptional landscape of mammalian organogenesis. *Nature*. 2019;566:496-502. [doi:10.1038/s41586-019-0969-x](https://doi.org/10.1038/s41586-019-0969-x)
[^slingshot]: Street K, Risso D, Fletcher RB, et al. Slingshot: cell lineage and pseudotime inference for single-cell transcriptomics. *BMC Genomics*. 2018;19:477. [doi:10.1186/s12864-018-4772-0](https://doi.org/10.1186/s12864-018-4772-0)
[^paga]: Wolf FA, Hamey FK, Plass M, et al. PAGA: graph abstraction reconciles clustering with trajectory inference through a topology preserving map of single cells. *Genome Biol.* 2019;20:59. [doi:10.1186/s13059-019-1663-x](https://doi.org/10.1186/s13059-019-1663-x)
[^dpt]: Haghverdi L, Büttner M, Wolf FA, Buettner F, Theis FJ. Diffusion pseudotime robustly reconstructs lineage branching. *Nat Methods*. 2016;13:845-848. [doi:10.1038/nmeth.3971](https://doi.org/10.1038/nmeth.3971)
[^velocyto]: La Manno G, Soldatov R, Zeisel A, et al. RNA velocity of single cells. *Nature*. 2018;560:494-498. [doi:10.1038/s41586-018-0414-6](https://doi.org/10.1038/s41586-018-0414-6)
[^scvelo]: Bergen V, Lange M, Peidli S, Wolf FA, Theis FJ. Generalizing RNA velocity to transient cell states through dynamical modeling. *Nat Biotechnol.* 2020;38:1408-1414. [doi:10.1038/s41587-020-0591-3](https://doi.org/10.1038/s41587-020-0591-3)
[^velovi]: Gayoso A, Weiler P, Lotfollahi M, et al. Deep generative modeling of transcriptional dynamics for RNA velocity analysis in single cells. *Nat Methods*. 2024;21:50-59. [doi:10.1038/s41592-023-01994-w](https://doi.org/10.1038/s41592-023-01994-w)
[^dynamo]: Qiu X, Zhang Y, Martin-Rufino JD, et al. Mapping transcriptomic vector fields of single cells. *Cell*. 2022;185:690-711. [doi:10.1016/j.cell.2021.12.045](https://doi.org/10.1016/j.cell.2021.12.045)
[^bergen2024]: Bergen V, Soldatov RA, Kharchenko PV, Theis FJ. RNA velocity — current challenges and future perspectives. *Mol Syst Biol.* 2021;17:e10282. [doi:10.15252/msb.202110282](https://doi.org/10.15252/msb.202110282)
[^gorin]: Gorin G, Fang M, Chari T, Pachter L. RNA velocity unraveled. *PLoS Comput Biol.* 2022;18:e1010492. [doi:10.1371/journal.pcbi.1010492](https://doi.org/10.1371/journal.pcbi.1010492)
[^cellrank]: Lange M, Bergen V, Klein M, et al. CellRank for directed single-cell fate mapping. *Nat Methods*. 2022;19:159-170. [doi:10.1038/s41592-021-01346-6](https://doi.org/10.1038/s41592-021-01346-6)
[^cellphonedb]: Efremova M, Vento-Tormo M, Teichmann SA, Vento-Tormo R. CellPhoneDB. *Nat Protoc.* 2020;15:1484-1506. [doi:10.1038/s41596-020-0292-x](https://doi.org/10.1038/s41596-020-0292-x)
[^cellchat]: Jin S, Guerrero-Juarez CF, Zhang L, et al. Inference and analysis of cell-cell communication using CellChat. *Nat Commun.* 2021;12:1088. [doi:10.1038/s41467-021-21246-9](https://doi.org/10.1038/s41467-021-21246-9)
[^nichenet]: Browaeys R, Saelens W, Saeys Y. NicheNet: modeling intercellular communication. *Nat Methods*. 2020;17:159-162. [doi:10.1038/s41592-019-0667-5](https://doi.org/10.1038/s41592-019-0667-5)
[^liana]: Dimitrov D, Türei D, Garrido-Rodriguez M, et al. Comparison of methods and resources for cell-cell communication. *Nat Commun.* 2022;13:3224. [doi:10.1038/s41467-022-30755-0](https://doi.org/10.1038/s41467-022-30755-0)

## Where to next

[Multi-omics → Integration methods](../multi-omics/integration.md) — for moving beyond RNA to multimodal trajectories. [AI / ML → Foundation models](../ai/foundation-models.md) for the single-cell foundation-model wave that increasingly underwrites these analyses.
