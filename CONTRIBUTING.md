# Contributing to OmicsStack

Thanks for being interested. **OmicsStack** grows by accretion — small additions, corrections, and worked examples are exactly what makes it useful.

## Quick start

```bash
pip install -e ".[docs,dev]"
mkdocs serve
```

## What good contributions look like

- **Pages stay focused.** A page does one thing. If it grows past ~800 lines it probably wants to split.
- **Concepts are anchored in something concrete.** When you introduce a term, give an example from a real pipeline. The trio variant-calling and PBMC scRNA-seq walkthroughs are the running examples; if you contribute a section that uses a different modality, please do the same with that modality.
- **Code that appears in the docs lives in the repo.** If you show a snippet, it should be runnable against the bundled fixture data (or have a one-line download command that fetches a public dataset).
- **Stubs are fine.** A page with a clean scope statement and links to good external references is better than an empty file. Just keep an `!!! info "In development"` admonition until the page is done.

## Style

- Markdown is rendered with **MkDocs Material**. Use admonitions (`!!! note`, `!!! tip`, `!!! warning`) liberally.
- Headings: `H1` is the page title; sub-sections use `H2` and below.
- Code blocks use language fences (` ```python `, ` ```bash `, ` ```r `, etc.).
- Tables for any landscape comparison; bullet lists for short enumerations.
- Cite real peer-reviewed papers with DOIs at the end of each chapter.
- No emojis.

## Filing issues

Use GitHub Issues. Helpful issue contents:

- Page link or section heading you're asking about.
- What's confusing, missing, or wrong.
- A suggestion (even a rough one) if you have it.

## Related projects

OmicsStack is a sibling of [NeuroStack](https://github.com/phindagijimana/neuro_stack); the structure and tone mirror that handbook. Where NeuroStack is about voxels and electrodes, OmicsStack is about bases, transcripts, peptides, metabolites, and cells.
