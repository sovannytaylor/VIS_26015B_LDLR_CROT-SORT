import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import mygene

# Keep text editable in Illustrator
plt.rcParams["svg.fonttype"] = "none"

# ---------------------------
# Inputs
# ---------------------------
deg_path = "KOvsWT_deg_all.xls"
TOP_N = 25

# ---------------------------
# Load DEG table
# ---------------------------
df = pd.read_csv(deg_path, sep="\t")

df["log2FoldChange"] = pd.to_numeric(df["log2FoldChange"], errors="coerce")
df["padj"] = pd.to_numeric(df["padj"], errors="coerce")

df = df.dropna(subset=["gene_name", "log2FoldChange", "padj"])

# ---------------------------
# Select top upregulated genes
# ---------------------------
top_up = df.sort_values("log2FoldChange", ascending=False).head(TOP_N).copy()

genes = list(top_up["gene_name"])

# ---------------------------
# Get gene descriptions
# ---------------------------
mg = mygene.MyGeneInfo()

gene_info = mg.querymany(
    genes,
    scopes="symbol",
    fields="name",
    species="human"
)

descriptions = {x["query"]: x.get("name", "unknown") for x in gene_info}

# ---------------------------
# Add label with description
# ---------------------------
top_up["label"] = top_up["gene_name"].map(
    lambda g: f"{g} ({descriptions.get(g,'unknown')})"
)

# ---------------------------
# Sort for plotting
# ---------------------------
top_up = top_up.sort_values("log2FoldChange")

# ---------------------------
# Colors
# ---------------------------
colors = np.where(top_up["log2FoldChange"] > 0, "#C53030", "#2B6CB0")

# ---------------------------
# Plot
# ---------------------------
fig, ax = plt.subplots(figsize=(10,8))

ax.barh(
    top_up["label"],
    top_up["log2FoldChange"],
    color=colors
)

ax.axvline(0, color="black", linewidth=1)

ax.set_xlabel("log2(Fold Change) (KO / WT)")
ax.set_title("Top 25 Upregulated Genes in LDLR KO (HepG2)")

plt.tight_layout()

# ---------------------------
# Save
# ---------------------------
plt.savefig("ldlrko_top25_upregulated.png", dpi=350)
plt.savefig("ldlrko_top25_upregulated.svg")

plt.show()