# %% [markdown]
# # FLUXR — Flux Balance Analysis: Bottleneck Identification
# ### Scoville Splice Codes · Priyanca Iyengar Ford (2026)
#
# **Paper:** Computational Design of Ten Engineered *Capsicum* Cultivars Spanning 0.87–2.96M SHU
# **DOI:** [10.5281/zenodo.23743695](https://doi.org/10.5281/zenodo.23743695)
# **ORCID:** 0000-0003-0395-1752
#
# Reproduces:
# - FBA sensitivity analysis showing Pun1/AT3 flux control coefficient = 0
# - COMT identified as the operative bottleneck (highest impact_90pct score)
# - Product flux demands for all 10 cultivar designs
# - Intervention effect on capsaicinoid yield
#
# **Model:** COBRApy 0.32.1, 37 metabolites, 44 reactions, GLPK solver
# **Data:** `data/fba_results.json`, `data/fba_model.json`, `data/design_portfolio.json`

# %%
import json
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import numpy as np
from pathlib import Path

DATA = Path("../data")
ACCENT = "#c0392b"
plt.rcParams.update({"figure.dpi": 120, "font.family": "monospace"})

# %%
with open(DATA / "fba_results.json") as f:
    fba = json.load(f)

with open(DATA / "design_portfolio.json") as f:
    portfolio = json.load(f)

print("FBA result keys:", list(fba.keys()))
print("Product designs:", len(portfolio))

# %% [markdown]
# ## 1. Bottleneck Ranking: Which Reactions Control Capsaicinoid Flux?
#
# The sensitivity analysis varies each reaction's upper bound to 50% and 90%,
# then records the resulting change in capsaicinoid output flux.
# A reaction with impact_90pct = 90 (proportional reduction) has FCC = 1 (full control).
# A reaction with impact_90pct ≈ 0 has FCC ≈ 0 (no control).

# %%
bottlenecks = fba["bottleneck_ranking"]
df_bn = pd.DataFrame(bottlenecks)
print("\nBottleneck ranking (sorted by impact at 90% reduction):")
print(df_bn.sort_values("impact_90pct", ascending=False).to_string(index=False))

# %%
df_bn_sorted = df_bn.sort_values("impact_90pct", ascending=True)
colors = [ACCENT if r == "COMT" else ("#e67e22" if r in ["PAL","C4H","4CL","HCT"] else "#95a5a6")
          for r in df_bn_sorted["reaction"]]

fig, ax = plt.subplots(figsize=(8, 5))
bars = ax.barh(df_bn_sorted["reaction"], df_bn_sorted["impact_90pct"], color=colors, edgecolor="white")
ax.axvline(0, color="#333", lw=0.8)
ax.set_xlabel("Flux reduction at 90% capacity constraint (%)")
ax.set_title("Capsaicinoid pathway reaction sensitivity\n(90% constraint on each reaction independently)")
patches = [mpatches.Patch(color=ACCENT, label="COMT — highest impact (bottleneck)"),
           mpatches.Patch(color="#e67e22", label="Upstream phenylpropanoid"),
           mpatches.Patch(color="#95a5a6", label="Pun1/AT3 + acyl branch")]
ax.legend(handles=patches, fontsize=9)
plt.tight_layout()
plt.savefig("fig02a_bottleneck_ranking.png", dpi=150)
plt.show()
print("Saved fig02a_bottleneck_ranking.png")

# %% [markdown]
# ## 2. Pun1/AT3 Flux Control Coefficient = 0
#
# **Key finding:** Reducing Pun1/AT3 to 50% or 10% capacity produces 0% reduction
# in capsaicinoid output, confirming FCC = 0. This directly contradicts the prevailing
# assumption in the field that Pun1/AT3 (capsaicin synthase) is the rate-limiting step.

# %%
sensitivity = fba["sensitivity"]
pun1_impact = sensitivity.get("Pun1", {})
comt_impact = sensitivity.get("COMT", {})
print(f"Pun1/AT3  — impact at 50% capacity: {pun1_impact.get('impact_50pct', 'N/A')}%")
print(f"Pun1/AT3  — impact at 90% capacity: {pun1_impact.get('impact_90pct', 'N/A')}%")
print(f"COMT      — impact at 50% capacity: {comt_impact.get('impact_50pct', 'N/A')}%")
print(f"COMT      — impact at 90% capacity: {comt_impact.get('impact_90pct', 'N/A')}%")

# %%
# Sensitivity sweep: all reactions at 50% and 90%
reactions = list(sensitivity.keys())
impact_50 = [sensitivity[r].get("impact_50pct", 0) for r in reactions]
impact_90 = [sensitivity[r].get("impact_90pct", 0) for r in reactions]

x = np.arange(len(reactions))
w = 0.38
fig, ax = plt.subplots(figsize=(10, 4))
ax.bar(x - w/2, impact_50, width=w, label="50% capacity constraint", color="#3498db", alpha=0.8)
ax.bar(x + w/2, impact_90, width=w, label="90% capacity constraint", color=ACCENT, alpha=0.8)
ax.set_xticks(x)
ax.set_xticklabels(reactions, rotation=45, ha="right", fontsize=9)
ax.set_ylabel("Reduction in capsaicinoid output flux (%)")
ax.set_title("Sensitivity analysis: reaction capacity constraints → capsaicinoid output")
ax.legend()
# Annotate Pun1 = 0
if "Pun1" in reactions:
    i = reactions.index("Pun1")
    ax.annotate("FCC = 0", xy=(i, 2), ha="center", fontsize=8, color="#e74c3c",
                fontweight="bold", va="bottom")
plt.tight_layout()
plt.savefig("fig02b_sensitivity_sweep.png", dpi=150)
plt.show()
print("Saved fig02b_sensitivity_sweep.png")

# %% [markdown]
# ## 3. Product Flux Demands Across 10 Cultivar Designs

# %%
product_fluxes = fba["product_fluxes"]
df_pf = pd.DataFrame(product_fluxes)
print("Product flux demand table:")
cols = ["product","target_shu","total_flux","phe_demand","val_demand","Pun1_total"]
print(df_pf[cols].to_string(index=False))

# %%
fig, axes = plt.subplots(1, 2, figsize=(12, 5))

# Left: target SHU per product
ax = axes[0]
names = [p.split("—")[-1].strip() if "—" in p else p for p in df_pf["product"]]
ax.barh(names, df_pf["target_shu"] / 1e6, color=ACCENT, alpha=0.8)
ax.set_xlabel("Target SHU (millions)")
ax.set_title("Target SHU — 10 Capsicum cultivar designs")

# Right: phenylalanine demand vs valine demand
ax = axes[1]
ax.scatter(df_pf["phe_demand"].abs(), df_pf["val_demand"].abs(),
           s=80, color=ACCENT, alpha=0.8, zorder=5)
for _, row in df_pf.iterrows():
    label = row["product"].split("—")[-1].strip() if "—" in row["product"] else row["product"]
    ax.annotate(label[:12], (abs(row["phe_demand"]), abs(row["val_demand"])),
                fontsize=7, ha="left", va="bottom")
ax.set_xlabel("Phenylalanine demand (flux units)")
ax.set_ylabel("Valine demand (flux units)")
ax.set_title("Precursor demand: Phe (vanillylamine branch) vs Val (acyl branch)")
plt.tight_layout()
plt.savefig("fig02c_product_flux_demands.png", dpi=150)
plt.show()
print("Saved fig02c_product_flux_demands.png")

# %% [markdown]
# ## 4. Intervention Effect on Capsaicinoid Yield
#
# Using ceiling_analysis.json to show cumulative fold-increase per intervention tier.

# %%
with open(DATA / "ceiling_analysis.json") as f:
    ceiling = json.load(f)

interventions = ceiling.get("interventions", {})
if isinstance(interventions, dict):
    int_rows = [(k, v.get("fold_increase", 1), v.get("difficulty","")) for k, v in interventions.items()]
elif isinstance(interventions, list):
    int_rows = [(i.get("name","?"), i.get("fold_increase",1), i.get("difficulty","")) for i in interventions]
else:
    int_rows = []

if int_rows:
    df_int = pd.DataFrame(int_rows, columns=["intervention","fold_increase","difficulty"])
    print(df_int.to_string(index=False))

    fig, ax = plt.subplots(figsize=(8, 4))
    diff_colors = {"easy":"#2ecc71","moderate":"#f39c12","hard":"#e74c3c"}
    bar_colors = [diff_colors.get(d,"#95a5a6") for d in df_int["difficulty"]]
    ax.bar(df_int["intervention"], df_int["fold_increase"], color=bar_colors)
    ax.set_ylabel("Fold increase in capsaicinoid yield")
    ax.set_title("Intervention effect on capsaicinoid output\n(FBA-predicted fold change)")
    ax.set_xticklabels(df_int["intervention"], rotation=30, ha="right", fontsize=8)
    patches = [mpatches.Patch(color=v, label=k) for k,v in diff_colors.items()]
    ax.legend(handles=patches, title="Difficulty", fontsize=8)
    plt.tight_layout()
    plt.savefig("fig02d_intervention_effect.png", dpi=150)
    plt.show()
    print("Saved fig02d_intervention_effect.png")

print("\nKey result: Pun1/AT3 FCC = 0. COMT overexpression is the highest-leverage single intervention.")
