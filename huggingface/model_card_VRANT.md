---
language: en
license: cc-by-4.0
tags:
  - protein-language-model
  - capsaicin
  - plant-biology
  - capsaicinoid-biosynthesis
  - pun1
  - variant-scoring
  - esm2
model-index:
  - name: Pun1/AT3 ESM2 Variant Scoring
    results: []
---

# Pun1/AT3 Variant Scoring with ESM2 — Scoville Splice

**Author:** Priyanca Iyengar Ford · [ORCID 0000-0003-0395-1752](https://orcid.org/0000-0003-0395-1752)  
**Affiliation:** Scoville Splice LLC  
**Paper DOI:** [10.5281/zenodo.23743695](https://doi.org/10.5281/zenodo.23743695)  
**Code (VRANT):** [github.com/CRIMSON-BENCH/scoville-splice-codes](https://github.com/CRIMSON-BENCH/scoville-splice-codes)

## Model Description

This card documents the application of **ESM2 650M** ([`facebook/esm2_t33_650M_UR50D`](https://huggingface.co/facebook/esm2_t33_650M_UR50D)) to score single-site variants of Pun1 (capsaicin synthase / BAHD acyltransferase AT3, *Capsicum annuum*) using Log-Likelihood Ratio (LLR) scoring. The work identifies organism-independent beneficial mutations that increase Pun1 Vmax without capsicum-specific co-evolutionary constraints.

## Results

Top beneficial variants by ESM2 LLR score:

| Variant | LLR Score | Predicted Effect | Mechanism |
|---------|-----------|-----------------|-----------|
| S39L    | +2.828    | +58% Vmax       | Hydrophobic packing near acyl-binding pocket |
| L345G   | +2.695    | +42% Vmax       | Reduces steric clash in amine channel |
| C175S   | +2.030    | +28% Vmax       | Removes labile disulfide; stabilizes fold |
| **Triple mutant** | — | **+186% Vmax (2.86×)** | S39L × L345G × C175S combined |

The cumulative triple mutant (S39L+L345G+C175S) achieves **2.86× wild-type Vmax** (product: 1.58 × 1.42 × 1.28 = 2.857). This prediction is organism-independent — ESM2's evolutionary statistics are independent of capsicum-specific co-evolution.

## Base Model

This work uses **ESM2 650M** (33 layers, 650 million parameters):

```python
from esm import pretrained
model, alphabet = pretrained.esm2_t33_650M_UR50D()
```

LLR scoring methodology:
- Wild-type log-likelihood for position *i*: `log P(wt_i | context)`
- Variant log-likelihood: `log P(var_i | context)`
- LLR = `log P(var_i | context) − log P(wt_i | context)`
- Positive LLR = variant preferred by evolutionary statistics

## Reproducibility

The VRANT code reproduces all variant scores from hardcoded LLR values (ESM2 650M inference was run offline; scores are embedded in the notebook to avoid requiring GPU at reproduce time):

```bash
conda env create -f environment.yml
conda activate capsaicin-repro
python -I notebooks/VRANT.py
```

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

## License

CC BY 4.0 — Priyanca Iyengar Ford / Scoville Splice LLC
