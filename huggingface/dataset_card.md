---
license: cc-by-4.0
language:
  - en
tags:
  - capsaicin
  - capsaicinoid
  - plant-biology
  - metabolic-engineering
  - flux-balance-analysis
  - crispr
  - rna-seq
  - deseq2
  - synthetic-biology
pretty_name: Scoville Splice Capsaicinoid Dataset
size_categories:
  - 1K<n<10K
task_categories:
  - other
---

# Scoville Splice Capsaicinoid Dataset

**Author:** Priyanca Iyengar Ford · [ORCID 0000-0003-0395-1752](https://orcid.org/0000-0003-0395-1752)  
**Affiliation:** Scoville Splice LLC  
**License:** CC BY 4.0  
**Code:** [github.com/CRIMSON-BENCH/scoville-splice-codes](https://github.com/CRIMSON-BENCH/scoville-splice-codes)

## Papers

- **Main:** [10.5281/zenodo.23743695](https://doi.org/10.5281/zenodo.23743695) — Computational Design of Ten Engineered *Capsicum* Cultivars Spanning 0.87–2.96M SHU
- **Cross-species:** [10.5281/zenodo.23749878](https://doi.org/10.5281/zenodo.23749878) — Capsaicin Without Capsicum

## Dataset Description

Pre-computed computational biology data for the Scoville Splice capsaicinoid engineering project. All files are in open formats (JSON, CSV, TSV) and are directly loadable by the Scoville Splice Codes reproducibility package.

## Files

| File | Description | Rows/Records |
|------|-------------|-------------|
| `fba_results.json` | COBRApy FBA sensitivity analysis; bottleneck ranking; 44-reaction model | 44 reactions |
| `fba_model.json` | Full FBA model (37 metabolites, 44 reactions, bounds, gene associations) | 44 reactions |
| `design_portfolio.json` | 10-cultivar CRISPR design specifications (SHU 3M–13M, ≥95% confidence) | 10 designs |
| `crispr_designs.json` | SpCas9 guide sequences, 4 intervention classes, scored | ~80 guides |
| `deseq2_summary.json` | DESeq2 summary: COMT 69% crash (log2FC −1.71), 24→34 DPA | 18 genes |
| `peak_vs_early_all.csv` | Full DESeq2 results: peak vs early DPA (all genes) | ~28,000 rows |
| `peak_vs_late_all.csv` | Full DESeq2 results: peak vs late DPA (all genes) | ~28,000 rows |
| `placenta_vs_whole_all.csv` | Full DESeq2 results: placenta vs whole fruit (all genes) | ~28,000 rows |
| `pathway_census.tsv` | Capsaicinoid pathway gene copy numbers across 3 *Capsicum* species | 18 genes × 3 spp |
| `ceiling_analysis.json` | Capsaicinoid ceiling estimates per intervention class | 4 classes |
| `coexpression_summary.json` | WGCNA co-expression module summary for pathway genes | — |
| `hub_genes_ranked.csv` | Hub gene ranking by kME within capsaicinoid biosynthesis module | — |
| `final_dossier.json` | Final integrated cultivar dossier | 10 designs |
| `beyond_peppers/` | Cross-species data: 17 organisms, FBA predictions, tomato orthologs | 17 species |

## Key Findings Reproduced

1. **Pun1/AT3 FCC = 0** — flux control coefficient of capsaicin synthase is zero; halving activity has no effect on capsaicinoid output
2. **COMT is the operative bottleneck** — 69% expression crash (24→34 DPA); highest impact in FBA sensitivity ranking
3. **Tomato (T1)** — 8/10 pathway genes endogenous; only pAMT + Pun1 needed for capsaicinoid installation
4. **10-cultivar CRISPR portfolio** — spans 3M–13M SHU at ≥95% design confidence

## Raw Data

RNA-seq FASTQ files (~120 Gb): [NCBI SRA BioProject PRJNA523380](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA523380)  
Genome sequences: NCBI GenBank QB169135–QB169174 (**embargo until October 25, 2027** — patent protection)

## Citation

```bibtex
@article{ford2026capsicum,
  author  = {Ford, Priyanca Iyengar},
  title   = {Computational Design of Ten Engineered {Capsicum} Cultivars
             Spanning 0.87--2.96M {SHU}},
  year    = {2026},
  doi     = {10.5281/zenodo.23743695},
  url     = {https://doi.org/10.5281/zenodo.23743695}
}
```
