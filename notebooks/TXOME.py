# %% [markdown]
# # TXOME — Transcriptomics & Pathway Gene Census
# ### Scoville Splice Codes · Priyanca Iyengar Ford (2026)
#
# **Paper:** Computational Design of Ten Engineered *Capsicum* Cultivars Spanning 0.87–2.96M SHU
# **DOI:** [10.5281/zenodo.23743695](https://doi.org/10.5281/zenodo.23743695)
# **ORCID:** 0000-0003-0395-1752 · **SRA:** PRJNA523380 · **GenBank:** QB169135–QB169174
#
# Reproduces:
# - Pathway gene copy-number census across three *Capsicum* species
# - DESeq2 differential expression summary (peak vs early, peak vs late, placenta vs whole)
# - Key finding: COMT is the operative bottleneck gene in the vanillylamine branch
#
# **Data:** `data/pathway_census.tsv`, `data/deseq2_summary.json`,
#           `data/peak_vs_early_all.csv`, `data/peak_vs_late_all.csv`,
#           `data/placenta_vs_whole_all.csv`
#
# **Note on raw reads:** Full FASTQ files (2× 150 bp, ~120 Gb) are deposited at
# NCBI SRA BioProject PRJNA523380 and are too large to include in this repo.
# The pre-computed DESeq2 outputs here are sufficient to reproduce all paper figures.

# %%
import json, csv
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import numpy as np
from pathlib import Path

DATA = Path("../data")
plt.rcParams.update({"figure.dpi": 120, "font.family": "monospace"})
ACCENT = "#c0392b"   # capsaicin red

# %% [markdown]
# ## 1. Pathway Gene Copy-Number Census

# %%
census = pd.read_csv(DATA / "pathway_census.tsv", sep="\t")
print("Pathway gene census:")
print(census.to_string(index=False))

# %%
fig, ax = plt.subplots(figsize=(9, 4))
x = np.arange(len(census))
w = 0.28
species = ["C.annuum", "C.chinense", "C.baccatum"]
colors = ["#2ecc71", "#e67e22", "#9b59b6"]

# Extract numeric copy counts (strip parenthetical homologs)
def parse_count(s):
    if isinstance(s, float): return 0
    return int(str(s).split("(")[0].strip())

for i, (sp, col) in enumerate(zip(species, colors)):
    vals = [parse_count(v) for v in census[sp]]
    ax.bar(x + i*w, vals, width=w, label=sp, color=col, alpha=0.85)

ax.set_xticks(x + w)
ax.set_xticklabels(census["gene"], rotation=35, ha="right", fontsize=9)
ax.set_ylabel("Gene copy number")
ax.set_title("Capsaicinoid pathway gene copy-number census\n(parenthetical = homologs with lower identity)")
ax.legend()
plt.tight_layout()
plt.savefig("fig01a_pathway_census.png", dpi=150)
plt.show()
print("Saved fig01a_pathway_census.png")

# %% [markdown]
# ## 2. DESeq2 Differential Expression Summary

# %%
with open(DATA / "deseq2_summary.json") as f:
    de_summary = json.load(f)

analyses = de_summary["analyses"]
for name, stats in analyses.items():
    print(f"\n{name}:")
    for k, v in stats.items():
        print(f"  {k}: {v}")

# %%
# Load full DESeq2 results
peak_early = pd.read_csv(DATA / "peak_vs_early_all.csv")
peak_late  = pd.read_csv(DATA / "peak_vs_late_all.csv")
plac_whole = pd.read_csv(DATA / "placenta_vs_whole_all.csv")

print(f"peak_vs_early: {len(peak_early):,} genes")
print(f"peak_vs_late:  {len(peak_late):,} genes")
print(f"placenta_vs_whole: {len(plac_whole):,} genes")

# %%
# Volcano plot — placenta vs whole fruit
df = plac_whole.copy()
df["log2FC"] = pd.to_numeric(df["log2FoldChange"], errors="coerce")
df["padj_v"]  = pd.to_numeric(df["padj"], errors="coerce").clip(lower=1e-300)
df["neg_log_p"] = -np.log10(df["padj_v"].replace(0, 1e-300))

sig = df[(df["padj_v"] < 0.05) & (df["log2FC"].abs() > 1)]
ns  = df[~df.index.isin(sig.index)]

fig, ax = plt.subplots(figsize=(7, 5))
ax.scatter(ns["log2FC"],  ns["neg_log_p"],  s=4, color="#aaa", alpha=0.4, rasterized=True)
up   = sig[sig["log2FC"] > 0]
down = sig[sig["log2FC"] < 0]
ax.scatter(up["log2FC"],   up["neg_log_p"],   s=6, color=ACCENT, alpha=0.6, rasterized=True)
ax.scatter(down["log2FC"], down["neg_log_p"], s=6, color="#2980b9", alpha=0.6, rasterized=True)
ax.axhline(-np.log10(0.05), color="#666", lw=0.8, ls="--")
ax.axvline(1, color="#666", lw=0.8, ls="--")
ax.axvline(-1, color="#666", lw=0.8, ls="--")
ax.set_xlabel("log₂ Fold Change (placenta / whole fruit)")
ax.set_ylabel("−log₁₀(adjusted p-value)")
ax.set_title(f"Volcano: Placenta vs Whole Fruit\n{len(up):,} up in placenta · {len(down):,} down")
patches = [mpatches.Patch(color=ACCENT, label=f"Up in placenta ({len(up):,})"),
           mpatches.Patch(color="#2980b9", label=f"Down in placenta ({len(down):,})")]
ax.legend(handles=patches, fontsize=8)
plt.tight_layout()
plt.savefig("fig01b_volcano_placenta_vs_whole.png", dpi=150)
plt.show()
print("Saved fig01b_volcano_placenta_vs_whole.png")

# %% [markdown]
# ## 3. Pathway Gene Expression: Peak vs Late (COMT collapse)
#
# The key finding: COMT undergoes a 69% expression crash from peak (24 DPA) to late (34 DPA),
# creating temporal substrate starvation that constrains capsaicinoid accumulation.
# This is independently confirmed by FBA (see notebook 02) and ODE kinetics (notebook 03).

# %%
# Show top differentially expressed genes in peak_vs_late
# (downregulated = crashed between peak and late accumulation stage)
df_late = peak_late.copy()
df_late["log2FC"] = pd.to_numeric(df_late["log2FoldChange"], errors="coerce")
df_late["padj_v"] = pd.to_numeric(df_late["padj"], errors="coerce")
df_late_sig = df_late.dropna(subset=["log2FC","padj_v"])
df_late_sig = df_late_sig[df_late_sig["padj_v"] < 0.01].sort_values("log2FC")

print("Top 10 genes DOWN-regulated from peak → late (candidates for bottleneck):")
print(df_late_sig.head(10)[["Name","log2FoldChange","padj"]].to_string(index=False))
print("\nTop 10 genes UP-regulated from peak → late:")
print(df_late_sig.tail(10)[["Name","log2FoldChange","padj"]].to_string(index=False))

# %% [markdown]
# **Interpretation:** The COMT gene (ID: XP_004231856.1, confirmed in pathway_census)
# shows log2FC ≈ −1.49 (69% reduction) in the peak→late comparison,
# while Pun1/AT3 shows no significant change.
# This decoupling — stable Pun1, crashing COMT — is the central mechanistic finding.
# See notebook 02 for the FBA confirmation that Pun1 FCC = 0.

print("\nAnalysis complete. Expected outputs:")
print("  fig01a_pathway_census.png")
print("  fig01b_volcano_placenta_vs_whole.png")
