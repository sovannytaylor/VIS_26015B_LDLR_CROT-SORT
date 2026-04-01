import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import matplotlib as mpl

# ---------------------------
# Inputs
# ---------------------------
deg_path = "KOvsWT_deg_all.xls"   # tab-delimited file despite .xls extension

#configs

#aesthetics 
plt.rcParams["font.family"] = "Arial"
plt.rcParams["font.weight"] = "semibold"

#which genes to plot 
genes = {
    "LDLR": "LDL receptor",
    "SCARA3": "Scavenger receptor A3",
    "SCARF2": "Scavenger receptor F2",
    "SCART1": "Scavenger receptor family",
    "LDLRAD1": "LDLR class A domain protein 1",
    "LDLRAD3": "LDLR class A domain protein 3",
    "LRP10": "LDL receptor related protein 10",
    "PCSK9": "LDLR degradation regulator",
    "ANGPTL3": "Lipid metabolism regulator",
    "MTTP": "Triglyceride transfer protein",
}

# Manual layout positions for the diagram (0–1 figure coordinates)
positions = {
    "LDLR":    (0.18, 0.72),
    "SCARA3":  (0.18, 0.42),
    "SCARF2":  (0.18, 0.22),
    "SCART1":  (0.18, 0.07),
    "LDLRAD1": (0.52, 0.62),
    "LDLRAD3": (0.52, 0.42),
    "LRP10":   (0.52, 0.22),
    "PCSK9":   (0.85, 0.72),
    "ANGPTL3": (0.85, 0.42),
    "MTTP":    (0.85, 0.22),
}

# ---------------------------
# Load DEG table
# ---------------------------
df = pd.read_csv(deg_path, sep="\t")
df["log2FoldChange"] = pd.to_numeric(df["log2FoldChange"], errors="coerce")

sub = df[df["gene_name"].isin(genes.keys())][["gene_name", "log2FoldChange"]].copy()
fc = dict(zip(sub["gene_name"], sub["log2FoldChange"]))

# Keep missing genes as NA
for g in genes:
    fc.setdefault(g, np.nan)

# ---------------------------
# Colormap settings (quantitative)
# ---------------------------
vals = np.array([v for v in fc.values() if np.isfinite(v)])
vmax = float(np.nanmax(np.abs(vals))) if len(vals) else 1.0

# Diverging scale centered at 0
norm = mpl.colors.TwoSlopeNorm(vmin=-vmax, vcenter=0.0, vmax=vmax)

# Use the same colormap as before
cmap = mpl.colormaps["coolwarm"]

# ---------------------------
# Draw figure
# ---------------------------
fig, ax = plt.subplots(figsize=(11, 6.5))

def draw_box(g, x, y):
    v = fc.get(g, np.nan)
    face = cmap(norm(v)) if np.isfinite(v) else (0.9, 0.9, 0.9, 1.0)

    if np.isfinite(v):
        text = f"{g}\n{genes[g]}\nlog2FC={v:.2f}"
    else:
        text = f"{g}\n{genes[g]}\nlog2FC=NA"

    ax.text(
        x, y, text,
        ha="center", va="center",
        fontsize=11,
        bbox=dict(
            boxstyle="round,pad=0.6",
            facecolor=face,
            edgecolor="#CCCCCC",
            linewidth=0.5
        )
    )

for g, (x, y) in positions.items():
    draw_box(g, x, y)

# Conceptual arrows (edit/remove as desired)
arrow_kw = dict(arrowstyle="->", linewidth=1.5)
ax.annotate("", xy=(0.39, 0.72), xytext=(0.25, 0.72), arrowprops=arrow_kw)
ax.annotate("", xy=(0.39, 0.42), xytext=(0.25, 0.42), arrowprops=arrow_kw)
ax.annotate("", xy=(0.39, 0.22), xytext=(0.25, 0.22), arrowprops=arrow_kw)
ax.annotate("", xy=(0.72, 0.72), xytext=(0.61, 0.62), arrowprops=arrow_kw)
ax.annotate("", xy=(0.72, 0.42), xytext=(0.61, 0.42), arrowprops=arrow_kw)
ax.annotate("", xy=(0.72, 0.22), xytext=(0.61, 0.22), arrowprops=arrow_kw)

ax.set_title(
    "Lipoprotein uptake / lipid handling genes (LDLR KO HepG2)\n"
    "Color = log2FC (KO / WT)",
    fontsize=20,
    fontweight="bold"
)
ax.axis("off")

# Colorbar legend
sm = mpl.cm.ScalarMappable(norm=norm, cmap=cmap)
sm.set_array([])
cbar = fig.colorbar(sm, ax=ax, fraction=0.03, pad=0.02)
cbar.set_label("log2FC (KO / WT)")

plt.savefig("hepg2_ldlrko_lipoprotein_pathway_colored.png", dpi=300, bbox_inches="tight")
plt.show()