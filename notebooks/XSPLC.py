# %% [markdown]
# # XSPLC — Cross-Species Capsaicinoid Engineering
# ### Scoville Splice Codes · Priyanca Iyengar Ford (2026)
#
# **Paper:** Capsaicin Without Capsicum: Cross-Species Capsaicinoid Pathway Engineering
# **DOI:** [10.5281/zenodo.23749878](https://doi.org/10.5281/zenodo.23749878)
# **ORCID:** 0000-0003-0395-1752 · **GenBank:** QB169135–QB169174 (embargo Oct 25, 2027)
#
# Reproduces:
# - Engineering tier classification for 17 non-Capsicum species
# - FBA predictions for Tier 1 (tomato, eggplant) and Tier 3 (strawberry)
# - Tomato ortholog analysis (upstream genes endogenous, only pAMT + Pun1 needed)
# - Gene count vs SHU ceiling bubble chart
# - Platform module portability matrix
#
# **Data:** `data/beyond_peppers/` directory

# %%
import json, csv
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from pathlib import Path

DATA = Path("../data/beyond_peppers")
ACCENT = "#c0392b"
plt.rcParams.update({"figure.dpi": 120, "font.family": "monospace"})

TIER_COLORS = {1: "#1a8c45", 2: "#d4880a", 3: "#7b44b8", 4: "#2a3a5c"}

# %% [markdown]
# ## 1. Tomato Ortholog Analysis
#
# DIAMOND blastp of capsaicinoid pathway gene queries against the
# *S. lycopersicum* SL4.0 proteome.
# Key result: 8/10 pathway genes are ENDOGENOUS in tomato at 66–98% identity.
# Only pAMT and Pun1/AT3 must be introduced heterologously.

# %%
ortho_file = DATA / "tomato_ortholog_summary.tsv"
ortho = pd.read_csv(ortho_file, sep="\t")
print("Tomato ortholog summary:")
print(ortho.to_string(index=False))

# %%
if "status" in ortho.columns or "identity_pct" in ortho.columns:
    status_col  = "status"   if "status"      in ortho.columns else ortho.columns[1]
    id_col      = "identity_pct" if "identity_pct" in ortho.columns else (
                  ortho.columns[2] if len(ortho.columns) > 2 else None)

    fig, ax = plt.subplots(figsize=(9, 4))
    status_colors = {"ENDOGENOUS":"#27ae60","PARTIAL":"#e67e22","HETEROLOGOUS":"#e74c3c"}

    for i, row in ortho.iterrows():
        status  = str(row.get(status_col, "?"))
        col     = status_colors.get(status.upper(), "#95a5a6")
        gene    = row.iloc[0]
        id_val  = float(str(row[id_col]).replace("%","")) if id_col and str(row[id_col]) not in ["—","-","0","nan"] else 0

        ax.bar(i, id_val, color=col, alpha=0.85, edgecolor="white")
        ax.text(i, id_val + 0.5, gene, ha="center", va="bottom", fontsize=8, rotation=45)

    ax.axhline(60, color="#999", lw=0.8, ls="--", label="60% identity threshold")
    ax.set_ylabel("Protein identity to Capsicum ortholog (%)")
    ax.set_title("Tomato pathway gene ortholog status\n(DIAMOND blastp vs SL4.0 proteome)")
    ax.set_xticks([])
    patches = [mpatches.Patch(color=v, label=k) for k,v in status_colors.items()]
    patches += [mpatches.Patch(color="#95a5a6", label="NOT PRESENT")]
    ax.legend(handles=patches, fontsize=8)
    plt.tight_layout()
    plt.savefig("fig06a_tomato_orthologs.png", dpi=150)
    plt.show()
    print("Saved fig06a_tomato_orthologs.png")

# %% [markdown]
# ## 2. FBA Predictions: Tomato, Eggplant, Strawberry

# %%
def load_fba(fname):
    path = DATA / fname
    if not path.exists():
        return None
    with open(path) as f:
        d = json.load(f)
    if isinstance(d, list):
        return pd.DataFrame(d)
    if isinstance(d, dict):
        rows = []
        for k, v in d.items():
            if isinstance(v, dict): rows.append({"product_id": k, **v})
        return pd.DataFrame(rows) if rows else pd.DataFrame([d])
    return None

tom = load_fba("tomato_fba_predictions.json")
egg = load_fba("eggplant_fba_predictions.json")
str_ = load_fba("str_fba.json")

for name, df in [("Tomato", tom), ("Eggplant", egg), ("Strawberry", str_)]:
    if df is not None:
        print(f"\n{name} FBA ({len(df)} products):")
        cols = [c for c in ["product_id","product_name","target_shu","predicted_shu","feasibility_pct"]
                if c in df.columns]
        print(df[cols].to_string(index=False) if cols else df.head().to_string(index=False))

# %%
fig, axes = plt.subplots(1, 3, figsize=(14, 5), sharey=False)

for ax, (label, df, color) in zip(axes, [
        ("Tomato (T1)", tom, TIER_COLORS[1]),
        ("Eggplant (T1)", egg, TIER_COLORS[1]),
        ("Strawberry (T3)", str_, TIER_COLORS[3])]):
    if df is None:
        ax.set_title(f"{label}\n(data not found)")
        continue

    shu_col  = next((c for c in ["predicted_shu","predicted_SHU","shu"] if c in df.columns), None)
    name_col = next((c for c in ["product_name","name","product_id"] if c in df.columns), None)
    feas_col = next((c for c in ["feasibility_pct","feasibility"] if c in df.columns), None)

    if shu_col and name_col:
        names = df[name_col].astype(str)
        shus  = pd.to_numeric(df[shu_col], errors="coerce").fillna(0)
        ax.bar(names, shus / 1000, color=color, alpha=0.85, edgecolor="white")
        ax.set_xticklabels(names, rotation=35, ha="right", fontsize=8)
        ax.set_ylabel("Predicted SHU (thousands)")
        ax.set_title(f"{label}\n{len(df)} products")

        if feas_col:
            ax2 = ax.twinx()
            feas = pd.to_numeric(df[feas_col], errors="coerce").fillna(0)
            ax2.plot(range(len(names)), feas, "o--", color="#333", lw=1.5, ms=5)
            ax2.set_ylabel("Feasibility (%)", fontsize=8)
            ax2.set_ylim(0, 110)

plt.suptitle("Cross-species FBA predictions: Tier 1 and Tier 3 targets", fontweight="bold")
plt.tight_layout()
plt.savefig("fig06b_cross_species_fba.png", dpi=150)
plt.show()
print("Saved fig06b_cross_species_fba.png")

# %% [markdown]
# ## 3. 17-Species Gene Count vs SHU Ceiling Bubble Chart

# %%
# Load all per-species FBA JSON to extract max predicted SHU
ORGANISMS = [
    # code, name, latin, tier, genes_min, genes_max, market_bn
    ("tomato","Tomato","S. lycopersicum",1,4,5,183.0),
    ("eggplant","Eggplant","S. melongena",1,4,5,57.0),
    ("tob","Tobacco","N. benthamiana",1,4,4,0.0),
    ("pot","Potato","S. tuberosum",2,5,6,376.0),
    ("gch","Ground Cherry","P. peruviana",2,4,5,2.1),
    ("til","Tomatillo","P. philadelphica",2,4,5,1.2),
    ("pet","Petunia","Petunia × hybrida",2,5,6,0.0),
    ("str","Strawberry","F. × ananassa",3,7,8,18.5),
    ("cuc","Cucumber","C. sativus",3,8,9,11.4),
    ("mel","Melon","C. melo",3,8,9,4.2),
    ("apl","Apple","M. domestica",3,7,8,79.0),
    ("let","Lettuce","L. sativa",3,9,10,8.8),
    ("car","Carrot","D. carota",4,10,11,8.3),
    ("bra","Brassica","B. oleracea",4,10,11,40.0),
    ("brc","Broccoli","B. oleracea var.",4,10,11,29.0),
    ("crn","Corn","Z. mays",4,11,12,120.0),
    ("rce","Rice","O. sativa",4,11,12,180.0),
]

rows = []
for code, name, latin, tier, gmin, gmax, mkt in ORGANISMS:
    fba_path = DATA / f"{code}_fba.json"
    max_shu = None
    if fba_path.exists():
        with open(fba_path) as f:
            d = json.load(f)
        if isinstance(d, list):
            shus = [float(item.get("predicted_shu", item.get("shu", 0))) for item in d if isinstance(item, dict)]
        elif isinstance(d, dict):
            shus = [float(v.get("predicted_shu", 0)) for v in d.values() if isinstance(v, dict)]
        else:
            shus = []
        max_shu = max(shus) if shus else 0
    rows.append({"code":code,"name":name,"tier":tier,"genes_mid":(gmin+gmax)//2,
                 "max_shu":max_shu or 0,"market_bn":mkt})

df_org = pd.DataFrame(rows)
df_org["max_shu_display"] = df_org["max_shu"].apply(
    lambda x: x if x > 0 else {"T1":1_000_000,"T2":500_000,"T3":100_000,"T4":10_000}.get(
        "T"+str(df_org.loc[df_org.max_shu==x,"tier"].values[0] if x==0 else 1), 10000))

print(df_org[["name","tier","genes_mid","max_shu","market_bn"]].to_string(index=False))

# %%
fig, ax = plt.subplots(figsize=(10, 7))
for _, row in df_org.iterrows():
    col    = TIER_COLORS[row["tier"]]
    radius = max(5, np.sqrt(row["market_bn"]) * 3.5)
    shu_v  = max(row["max_shu"], 100)   # avoid log(0)
    ax.scatter(row["genes_mid"], shu_v, s=radius**2, color=col, alpha=0.7, zorder=5,
               edgecolors="white", linewidths=0.8)
    ax.annotate(row["name"], (row["genes_mid"], shu_v), fontsize=7,
                ha="left", va="center", xytext=(4, 0), textcoords="offset points")

ax.set_yscale("log")
ax.set_xlabel("Heterologous genes required (midpoint of range)")
ax.set_ylabel("Maximum achievable SHU (log scale)")
ax.set_title("17-species cross-species map\n(bubble size = addressable market $B)")
patches = [mpatches.Patch(color=v, label=f"Tier {k}") for k,v in TIER_COLORS.items()]
ax.legend(handles=patches, title="Engineering tier")
plt.tight_layout()
plt.savefig("fig06c_species_bubble_chart.png", dpi=150)
plt.show()
print("Saved fig06c_species_bubble_chart.png")

# %% [markdown]
# ## 4. Key Finding: Minimum Gene Set for Tier 1

# %%
print("\nKey result from ortholog analysis:")
print("  Tier 1 minimum heterologous gene set: 2 genes")
print("  Required: pAMT (no ortholog in tomato), Pun1/AT3 (BAHD family present, no CS activity)")
print("  Endogenous (tomato): PAL, C4H, 4CL, HCT, COMT, KAS, BCAT, FAR")
print("\nThis makes Tier 1 Solanaceae the simplest known cross-family")
print("secondary metabolic pathway installation in food plants.")
print("(Compare: Golden Rice = 7 heterologous genes)")
