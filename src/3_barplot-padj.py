import os
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import mygene

# Keep text editable in Illustrator
plt.rcParams["svg.fonttype"] = "none"

# Optional: cleaner fonts
plt.rcParams.update({
    "font.size": 13,
    "axes.labelsize": 15,
    "axes.titlesize": 17,
    "xtick.labelsize": 12,
    "ytick.labelsize": 12
})

# ---------------------------
# Inputs
# ---------------------------
deg_path = "CBvsCT_deg.xls"
TOP_N = 25

results_dir = "CBvsCT_deg_results"
os.makedirs(results_dir, exist_ok=True)

# ---------------------------
# Load DEG table
# ---------------------------
df = pd.read_csv(deg_path, sep="\t")

df["log2FoldChange"] = pd.to_numeric(df["log2FoldChange"], errors="coerce")
df["padj"] = pd.to_numeric(df["padj"], errors="coerce")

df = df.dropna(subset=["gene_name", "log2FoldChange", "padj"]).copy()
df["gene_name"] = df["gene_name"].astype(str).str.strip()

# ---------------------------
# Flip sign → now CT / CB
# positive = CT-up
# negative = CB-up
# ---------------------------
df["log2FoldChange"] = -df["log2FoldChange"]

# ---------------------------
# STEP 1: padj filter (primary)
# ---------------------------
df_sig = df[df["padj"] < 0.05].copy()

# ---------------------------
# STEP 2: effect size filter
# ---------------------------
df_sig = df_sig[df_sig["log2FoldChange"].abs() > 1].copy()

print(f"Total genes: {len(df)}")
print(f"After padj < 0.05: {(df['padj'] < 0.05).sum()}")
print(f"After both filters: {len(df_sig)}")

# ---------------------------
# STEP 3: ranking
# rank by log2FC first, padj as tie-breaker
# ---------------------------
top_ct_up = (
    df_sig[df_sig["log2FoldChange"] > 0]
    .sort_values(["log2FoldChange", "padj"], ascending=[False, True])
    .head(TOP_N)
    .copy()
)

top_cb_up = (
    df_sig[df_sig["log2FoldChange"] < 0]
    .sort_values(["log2FoldChange", "padj"], ascending=[True, True])
    .head(TOP_N)
    .copy()
)

# ---------------------------
# Get gene descriptions
# ---------------------------
all_genes = pd.concat([
    top_ct_up["gene_name"],
    top_cb_up["gene_name"]
]).dropna().astype(str).unique().tolist()

mg = mygene.MyGeneInfo()
gene_info = mg.querymany(
    all_genes,
    scopes="symbol",
    fields="name",
    species="human"
)

descriptions = {x["query"]: x.get("name", "unknown") for x in gene_info}

# ---------------------------
# Add labels
# ---------------------------
top_ct_up["label"] = top_ct_up["gene_name"].map(
    lambda g: f"{g} ({descriptions.get(g, 'unknown')})"
)
top_cb_up["label"] = top_cb_up["gene_name"].map(
    lambda g: f"{g} ({descriptions.get(g, 'unknown')})"
)

# ---------------------------
# Save tables
# ---------------------------
top_ct_up.to_csv(
    os.path.join(results_dir, "CT_top25_genes_log2FC_ranked.csv"),
    index=False
)
top_cb_up.to_csv(
    os.path.join(results_dir, "CB_top25_genes_log2FC_ranked.csv"),
    index=False
)

# ---------------------------
# Sort for plotting
# ---------------------------
ct_plot = top_ct_up.sort_values("log2FoldChange", ascending=True).copy()
cb_plot = top_cb_up.sort_values("log2FoldChange", ascending=True).copy()

# ---------------------------
# Fixed x-axis (IMPORTANT for consistency)
# ---------------------------
xmin, xmax = -4, 4

# ---------------------------
# Make clean 2-panel figure
# ---------------------------
fig, axes = plt.subplots(
    nrows=1,
    ncols=2,
    figsize=(18, 10),
    sharex=True
)

# ---- CT panel ----
ax = axes[1]
ax.barh(
    ct_plot["label"],
    ct_plot["log2FoldChange"],
    color="#C53030"
)
ax.axvline(0, color="black", linewidth=1)
ax.set_xlim(xmin, xmax)
ax.set_xlabel("log2(Fold Change) (CT / CB)")
ax.set_title("Top 25 Genes Upregulated in CT")
ax.invert_yaxis()

# ---- CB panel ----
ax = axes[0]
ax.barh(
    cb_plot["label"],
    cb_plot["log2FoldChange"],
    color="#2B6CB0"
)
ax.axvline(0, color="black", linewidth=1)
ax.set_xlim(xmin, xmax)
ax.set_xlabel("log2(Fold Change) (CT / CB)")
ax.set_title("Top 25 Genes Upregulated in CB")
ax.invert_yaxis()

# ---------------------------
# Overall title
# ---------------------------
fig.suptitle(
    "Differential Expression (padj < 0.05, |log2FC| > 1)\nRanked by log2 Fold Change",
    fontsize=18,
    y=0.98
)

plt.tight_layout(rect=[0, 0, 1, 0.95])

# ---------------------------
# Save
# ---------------------------
combined_png = os.path.join(
    results_dir,
    "CTvsCB_top25_barplot_filtered_ranked.png"
)
combined_svg = os.path.join(
    results_dir,
    "CTvsCB_top25_barplot_filtered_ranked.svg"
)

plt.savefig(combined_png, dpi=350)
plt.savefig(combined_svg)
plt.show()

print("\nSaved:")
print(f" - {combined_png}")
print(f" - {combined_svg}")