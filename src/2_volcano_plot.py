import pandas as pd
import numpy as np
import matplotlib.pyplot as plt

# Optional: keeps text editable in Illustrator SVG
plt.rcParams["svg.fonttype"] = "none"

# ---------------------------
# Inputs
# ---------------------------
deg_path = "KOvsWT_deg_all.xls"  # tab-delimited file despite .xls extension

genes_of_interest = [
    "LDLR", "SCARA3", "SCARF2", "SCART1", "LDLRAD1", "LDLRAD3",
    "LRP10", "PCSK9", "ANGPTL3", "MTTP"
]

# ---------------------------
# Load data
# ---------------------------
df = pd.read_csv(deg_path, sep="\t")
df["log2FoldChange"] = pd.to_numeric(df["log2FoldChange"], errors="coerce")
df["padj"] = pd.to_numeric(df["padj"], errors="coerce")
df = df.dropna(subset=["log2FoldChange", "padj"])

df["neglog10_padj"] = -np.log10(df["padj"].clip(lower=1e-300))

neg_bg = df[df["log2FoldChange"] < 0]
pos_bg = df[df["log2FoldChange"] > 0]
highlight = df[df["gene_name"].isin(genes_of_interest)].copy()

# Try label repulsion (recommended). If not installed, we fall back to simple offsets.
try:
    from adjustText import adjust_text
    HAS_ADJUSTTEXT = True
except Exception:
    HAS_ADJUSTTEXT = False


def base_volcano(ax):
    """Draw the background volcano + highlighted genes. Returns ax."""
    # Background points (bigger with gray outline)
    ax.scatter(
        neg_bg["log2FoldChange"], neg_bg["neglog10_padj"],
        s=35, alpha=0.35, color="#2B6CB0",
        edgecolors="gray", linewidths=0.4
    )
    ax.scatter(
        pos_bg["log2FoldChange"], pos_bg["neglog10_padj"],
        s=35, alpha=0.35, color="#C53030",
        edgecolors="gray", linewidths=0.4
    )

    # Highlight pathway genes (bigger)
    ax.scatter(
        highlight["log2FoldChange"], highlight["neglog10_padj"],
        s=120, color="black",
        edgecolors="gray", linewidths=0.8,
        zorder=3
    )

    # Threshold lines
    ax.axvline(1, linestyle="--", linewidth=1, color="0.35")
    ax.axvline(-1, linestyle="--", linewidth=1, color="0.35")
    ax.axhline(-np.log10(0.05), linestyle="--", linewidth=1, color="0.35")

    # Axes limits you wanted
    ax.set_xlim(-10, 10)
    ax.set_ylim(0, 80)

    ax.set_xlabel("log2(Fold Change) (KO / WT)")
    ax.set_ylabel("-log10(adjusted p-value)")
    ax.set_title("Volcano plot (LDLR KO HepG2)\nHighlighted = lipoprotein pathway genes")

    return ax


# ---------------------------
# 1) Volcano WITHOUT labels
# ---------------------------
fig, ax = plt.subplots(figsize=(10, 8))
base_volcano(ax)
fig.tight_layout()
fig.savefig("ldlr_ko_volcano_bigger_gray_outline.png", dpi=350)
fig.savefig("ldlr_ko_volcano_bigger_gray_outline.svg")
plt.close(fig)


# ---------------------------
# 2) Volcano WITH labels + leader lines
# ---------------------------
fig, ax = plt.subplots(figsize=(10, 8))
base_volcano(ax)

# Add text labels (one per gene)
texts = []
for _, r in highlight.iterrows():
    texts.append(
        ax.text(
            float(r["log2FoldChange"]),
            float(r["neglog10_padj"]),
            str(r["gene_name"]),
            fontsize=11,
            zorder=4
        )
    )

if HAS_ADJUSTTEXT and len(texts) > 0:
    # Repel labels so they don't overlap; draw leader lines
    adjust_text(
        texts,
        ax=ax,
        x=highlight["log2FoldChange"].values,
        y=highlight["neglog10_padj"].values,
        autoalign="xy",
        expand_points=(1.6, 1.6),
        expand_text=(1.2, 1.2),
        force_points=0.4,
        force_text=0.7,
        lim=500,
        arrowprops=dict(arrowstyle="-", linewidth=1, color="0.35")
    )
else:
    # Fallback: simple, readable offsets + leader lines (no fancy repulsion)
    # (This won't guarantee zero overlap, but it will be decent.)
    for t, (_, r) in zip(texts, highlight.iterrows()):
        x0 = float(r["log2FoldChange"])
        y0 = float(r["neglog10_padj"])
        dx = 0.8 if x0 >= 0 else -0.8
        dy = 4.0
        ax.annotate(
            t.get_text(),
            xy=(x0, y0),
            xytext=(x0 + dx, y0 + dy),
            textcoords="data",
            fontsize=11,
            arrowprops=dict(arrowstyle="-", linewidth=1, color="0.35"),
            zorder=4
        )
    # Remove the original overlapping texts (since we replaced with annotate)
    for t in texts:
        t.set_visible(False)

fig.tight_layout()
fig.savefig("ldlr_ko_volcano_annotated.png", dpi=350)
fig.savefig("ldlr_ko_volcano_annotated.svg")
plt.close(fig)

print("Saved:")
print(" - ldlr_ko_volcano_bigger_gray_outline.(png/svg)  [no labels]")
print(" - ldlr_ko_volcano_annotated.(png/svg)           [with labels]")
if not HAS_ADJUSTTEXT:
    print("\nNote: install adjustText for best non-overlapping labels:")
    print("pip install adjustText")