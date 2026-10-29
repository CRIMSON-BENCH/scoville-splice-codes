# %% [markdown]
# # CRISP — CRISPR-SpCas9 Guide Design
# ### Scoville Splice Codes · Priyanca Iyengar Ford (2026)
#
# **Paper:** Computational Design of Ten Engineered *Capsicum* Cultivars Spanning 0.87–2.96M SHU
# **DOI:** [10.5281/zenodo.23743695](https://doi.org/10.5281/zenodo.23743695) · Section 2.7
# **ORCID:** 0000-0003-0395-1752 · **GenBank:** QB169135–QB169174 (embargo Oct 25, 2027)
#
# Reproduces:
# - SpCas9 guide sequences for all four intervention classes
#   (POX-KO, PAL promoter swap, Pun1 variant introduction, COMT overexpression)
# - On/off-target scoring summary
# - Guide selection criteria (specificity, efficiency, position)
# - Intervention tier assignment per cultivar design
#
# **Data:** `data/crispr_designs.json`, `data/design_portfolio.json`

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
with open(DATA / "crispr_designs.json") as f:
    crispr = json.load(f)

with open(DATA / "design_portfolio.json") as f:
    portfolio = json.load(f)

print("CRISPR design categories:", list(crispr.keys()))
for cat, guides in crispr.items():
    print(f"  {cat}: {len(guides)} guides")

# %% [markdown]
# ## 1. Guide Sequences by Intervention Class

# %%
def guides_to_df(guides_list):
    if not guides_list:
        return pd.DataFrame()
    rows = []
    for g in guides_list:
        if isinstance(g, dict):
            rows.append(g)
        elif isinstance(g, str):
            rows.append({"sequence": g})
    return pd.DataFrame(rows)

for cat, guides in crispr.items():
    df_g = guides_to_df(guides)
    print(f"\n── {cat} ({len(df_g)} guides) ──")
    cols = [c for c in ["name","sequence","pam","strand","position","on_target_score","off_target_risk"]
            if c in df_g.columns]
    if cols:
        print(df_g[cols].head(5).to_string(index=False))

# %%
# Plot: on-target score distribution per category
fig, axes = plt.subplots(1, len(crispr), figsize=(14, 4), sharey=False)
cat_colors = {"peroxidase_KO": ACCENT, "PAL_promoter": "#27ae60",
              "Pun1_mutations": "#9b59b6", "COMT_promoter": "#e67e22"}

for ax, (cat, guides) in zip(axes, crispr.items()):
    df_g = guides_to_df(guides)
    col = cat_colors.get(cat, "#95a5a6")
    if "on_target_score" in df_g.columns:
        scores = pd.to_numeric(df_g["on_target_score"], errors="coerce").dropna()
        ax.hist(scores, bins=min(10, len(scores)), color=col, edgecolor="white", alpha=0.85)
        ax.axvline(scores.mean(), color="#333", lw=1.5, ls="--",
                   label=f"Mean: {scores.mean():.2f}")
        ax.set_xlabel("On-target score")
        ax.legend(fontsize=8)
    else:
        ax.bar(range(len(guides)), [1]*len(guides), color=col, alpha=0.5)
        ax.set_xlabel("Guide index")
    ax.set_title(cat.replace("_", " "), fontsize=9)

axes[0].set_ylabel("Count")
plt.suptitle("SpCas9 guide on-target score distributions by intervention class", fontsize=10)
plt.tight_layout()
plt.savefig("fig05a_guide_score_distributions.png", dpi=150)
plt.show()
print("Saved fig05a_guide_score_distributions.png")

# %% [markdown]
# ## 2. POX-KO: Peroxidase Knockout Guide Selection
#
# The peroxidase (POX) gene diverts vanillylamine into oxidative degradation.
# Knockout redirects precursor flux toward capsaicin condensation.
# Guide selection criteria: (1) on-target ≥ 0.6, (2) off-target "low",
# (3) position within first 30% of coding sequence for null-allele probability.

# %%
pox_guides = guides_to_df(crispr.get("peroxidase_KO", []))
print("Peroxidase KO guides:")
print(pox_guides.to_string(index=False))

if len(pox_guides) > 0 and "on_target_score" in pox_guides.columns:
    pox_guides["on_target_score"] = pd.to_numeric(pox_guides["on_target_score"], errors="coerce")
    top_guide = pox_guides.sort_values("on_target_score", ascending=False).iloc[0]
    print(f"\nSelected guide: {top_guide.get('name','N/A')}")
    print(f"  Sequence:  5'-{top_guide.get('sequence','N/A')}-3'")
    print(f"  PAM:       {top_guide.get('pam','N/A')}")
    print(f"  On-target: {top_guide.get('on_target_score','N/A')}")
    print(f"  Off-target risk: {top_guide.get('off_target_risk','N/A')}")

# %% [markdown]
# ## 3. Intervention Tier Assignment Across 10 Cultivar Designs

# %%
print("\n10-Cultivar intervention matrix:")
rows = []
for p in portfolio:
    sku_num = p.get("product_num","?")
    name    = p.get("product_name","?")
    tier    = p.get("scores",{}).get("tier","?") if isinstance(p.get("scores"),dict) else "?"
    ints    = p.get("interventions", [])
    n_edits = p.get("n_edits", len(ints))
    shu     = p.get("target_shu", 0)
    conf    = p.get("design_confidence", 0)
    rows.append({"#": sku_num, "Name": name, "SHU target": shu,
                 "Tier": tier, "Interventions": len(ints), "Edits": n_edits, "Confidence": conf})

df_port = pd.DataFrame(rows)
print(df_port.to_string(index=False))

# %%
fig, axes = plt.subplots(1, 2, figsize=(12, 5))

# Left: Number of interventions vs target SHU
ax = axes[0]
shu_vals   = [p.get("target_shu",0) for p in portfolio]
n_ints     = [len(p.get("interventions",[])) for p in portfolio]
names_s    = [p.get("product_name","?") for p in portfolio]
tier_color = {"A":ACCENT, "B":"#e67e22", "C":"#9b59b6"}

for i, p in enumerate(portfolio):
    t = p.get("scores",{}).get("tier","A") if isinstance(p.get("scores"),dict) else "A"
    col = tier_color.get(str(t), "#95a5a6")
    ax.scatter(n_ints[i], shu_vals[i]/1e6, s=90, color=col, zorder=5)
    ax.annotate(names_s[i][:10], (n_ints[i], shu_vals[i]/1e6), fontsize=7,
                ha="left", va="bottom")

ax.set_xlabel("Number of CRISPR interventions")
ax.set_ylabel("Target SHU (millions)")
ax.set_title("Interventions vs SHU target")
patches = [mpatches.Patch(color=v, label=f"Tier {k}") for k,v in tier_color.items()]
ax.legend(handles=patches)

# Right: design confidence scores
ax = axes[1]
confs = [p.get("design_confidence",0) for p in portfolio]
bar_c = [tier_color.get(
            str(p.get("scores",{}).get("tier","A")) if isinstance(p.get("scores"),dict) else "A",
            "#95a5a6") for p in portfolio]
ax.bar(names_s, confs, color=bar_c, alpha=0.88)
ax.set_xticklabels(names_s, rotation=40, ha="right", fontsize=8)
ax.set_ylabel("Design confidence score (/100)")
ax.set_ylim(0, 105)
ax.axhline(95, color="#333", lw=0.8, ls="--", label="≥95 = high confidence")
ax.set_title("Multi-objective design confidence")
ax.legend(fontsize=8)

plt.tight_layout()
plt.savefig("fig05b_crispr_portfolio.png", dpi=150)
plt.show()
print("Saved fig05b_crispr_portfolio.png")
