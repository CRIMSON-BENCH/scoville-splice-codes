# Scoville Splice Codes

**Author:** Priyanca Iyengar Ford · ORCID [0000-0003-0395-1752](https://orcid.org/0000-0003-0395-1752)  
**Affiliation:** Scoville Splice LLC  
**License:** [CC BY 4.0](LICENSE)

[![Binder](https://mybinder.org/badge_logo.svg)](https://mybinder.org/v2/gh/CRIMSON-BENCH/scoville-splice-codes/main?labpath=notebooks%2FTXOME.py)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.23743695.svg)](https://doi.org/10.5281/zenodo.23743695)

Reproducibility code package for the Scoville Splice / Capsaicin Design Platform publication set.
Six analysis codes reproduce every key computational finding from two peer-reviewed papers.
Named codes (all-caps) follow the Scoville Splice Codes naming convention.

---

## Papers This Code Reproduces

### Main Paper
**Computational Design of Ten Engineered *Capsicum* Cultivars Spanning 0.87–2.96M SHU**  
doi: [10.5281/zenodo.23743695](https://doi.org/10.5281/zenodo.23743695)  
Codes: TXOME · FLUXR · KINET · VRANT · CRISP

### Cross-Species Paper
**Capsaicin Without Capsicum: Cross-Species Capsaicinoid Pathway Engineering Across 17 Plant Species**  
doi: [10.5281/zenodo.23749878](https://doi.org/10.5281/zenodo.23749878)  
Code: XSPLC

### Product Papers (SS-0087 – SS-0096)
| Product | DOI |
|---------|-----|
| SS-0087 Verbal Warning   | [10.5281/zenodo.23272943](https://doi.org/10.5281/zenodo.23272943) |
| SS-0088 Kill Switch      | [10.5281/zenodo.23272946](https://doi.org/10.5281/zenodo.23272946) |
| SS-0089 Hostile Agent    | [10.5281/zenodo.23272953](https://doi.org/10.5281/zenodo.23272953) |
| SS-0090 Containment Breach | [10.5281/zenodo.23272964](https://doi.org/10.5281/zenodo.23272964) |
| SS-0091 System Shock     | [10.5281/zenodo.23272970](https://doi.org/10.5281/zenodo.23272970) |
| SS-0092 Venom Protocol   | [10.5281/zenodo.23272974](https://doi.org/10.5281/zenodo.23272974) |
| SS-0093 Level 4 Pathogen | [10.5281/zenodo.23272980](https://doi.org/10.5281/zenodo.23272980) |
| SS-0094 Collateral Damage | [10.5281/zenodo.23272984](https://doi.org/10.5281/zenodo.23272984) |
| SS-0095 Extinction Protocol | [10.5281/zenodo.23272989](https://doi.org/10.5281/zenodo.23272989) |
| SS-0096 D.N.R.           | [10.5281/zenodo.23272991](https://doi.org/10.5281/zenodo.23272991) |

---

## Key Findings These Codes Reproduce

1. **Pun1/AT3 FCC = 0** — halving capsaicin synthase activity leaves capsaicinoid output unchanged (FLUXR, KINET)
2. **COMT is the operative bottleneck** — 69% expression crash 24→34 DPA; highest impact in FBA sensitivity (TXOME, FLUXR)
3. **1.78× vanillylamine increase** under sustained-COMT ODE kinetics (KINET)
4. **ESM2 triple mutant** S39L+L345G+C175S: 2.86× Pun1 Vmax, organism-independent (VRANT)
5. **10-cultivar CRISPR portfolio** spanning 3–13M SHU, ≥95% design confidence (CRISP)
6. **Tier 1 minimum gene set = 2** — tomato has 8/10 pathway genes endogenous; only pAMT + Pun1 needed (XSPLC)

---

## The Six Codes

| Code | File | What It Does |
|------|------|-------------|
| **TXOME** | `notebooks/TXOME.py` | DESeq2 differential expression, pathway gene census, volcano plots |
| **FLUXR** | `notebooks/FLUXR.py` | COBRApy FBA sensitivity, COMT bottleneck, Pun1 FCC = 0 |
| **KINET** | `notebooks/KINET.py` | scipy ODE kinetics of the vanillylamine branch, COMT crash simulation |
| **VRANT** | `notebooks/VRANT.py` | ESM2 LLR scores for Pun1 variants, triple mutant cumulative Vmax |
| **CRISP** | `notebooks/CRISP.py` | SpCas9 guide scoring, 10-cultivar intervention portfolio |
| **XSPLC** | `notebooks/XSPLC.py` | 17-species tier map, tomato ortholog analysis, cross-species FBA |

---

## Quick Start

```bash
# 1. Create environment (Python 3.11, all deps pinned)
conda env create -f environment.yml
conda activate capsaicin-repro

# 2. Run all six codes
./run_all.sh

# 3. Validate key outputs match paper values
python validate_outputs.py
```

Each `.py` file uses `# %%` cell markers and opens as a Jupyter notebook in VS Code or JupyterLab.

---

## Repository Structure

```
scoville-splice-codes/
├── notebooks/
│   ├── TXOME.py              Transcriptomics
│   ├── FLUXR.py              Flux balance analysis
│   ├── KINET.py              ODE kinetics
│   ├── VRANT.py              ESM2 variant scoring
│   ├── CRISP.py              CRISPR guide design
│   └── XSPLC.py              Cross-species analysis
├── data/
│   ├── fba_results.json      COBRApy sensitivity + bottleneck ranking
│   ├── fba_model.json        Full model (37 metabolites, 44 reactions)
│   ├── design_portfolio.json 10-cultivar design specs
│   ├── ceiling_analysis.json Intervention ceiling estimates
│   ├── crispr_designs.json   SpCas9 guides (4 classes, scored)
│   ├── deseq2_summary.json   DESeq2 summary statistics
│   ├── peak_vs_early_all.csv DESeq2 full result
│   ├── peak_vs_late_all.csv  DESeq2 full result
│   ├── placenta_vs_whole_all.csv DESeq2 full result
│   ├── pathway_census.tsv    Gene copy-number, 3 Capsicum species
│   └── beyond_peppers/       Cross-species data (17 organisms)
│       ├── tomato_ortholog_summary.tsv
│       ├── tomato_fba_predictions.json
│       ├── eggplant_fba_predictions.json
│       └── *_fba.json        14 additional species
├── constructs/
│   ├── pepper/               Pun1 + pAMT protein sequences
│   └── cross_species/        Codon-optimised constructs (15 species)
├── environment.yml           Pinned conda environment
├── run_all.sh                Run all six codes in sequence
├── validate_outputs.py       Assert paper numerical values
└── LICENSE                   CC BY 4.0
```

---

## Raw Data Availability

| Data | Location | Note |
|------|----------|------|
| RNA-seq FASTQ (~120 Gb) | [NCBI SRA BioProject PRJNA523380](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA523380) | Too large for this repo |
| Genome sequences | NCBI GenBank [QB169135–QB169174](https://www.ncbi.nlm.nih.gov/nuccore/QB169135) | Submission SUB16548149 · **Embargo until October 25, 2027** (patent protection) |

---

## Platform

🌶 [scovillesplice.farm](https://scovillesplice.farm) — main site  
🔬 [platform.scovillesplice.farm](https://platform.scovillesplice.farm) — design platform  

---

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

@article{ford2026crossspecies,
  author  = {Ford, Priyanca Iyengar},
  title   = {Capsaicin Without Capsicum: Cross-Species Capsaicinoid
             Pathway Engineering Across 17 Plant Species},
  year    = {2026},
  doi     = {10.5281/zenodo.23749878},
  url     = {https://doi.org/10.5281/zenodo.23749878}
}
```

---

## Legal Note

This repository contains **computational designs for genetic modification of plants only** — no animals, no humans, no pathogens. Plant metabolic engineering research is standard practice in the field. Physical implementation requires appropriate institutional review and regulatory compliance under USDA APHIS (7 CFR Part 340) and applicable jurisdiction requirements.
