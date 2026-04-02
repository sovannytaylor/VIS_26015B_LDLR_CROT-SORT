import os
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt

# Optional: keeps text editable in Illustrator SVG
plt.rcParams["svg.fonttype"] = "none"

# Optional: make fonts a bit bigger / cleaner
plt.rcParams.update({
    "font.size": 14,
    "axes.labelsize": 16,
    "axes.titlesize": 18,
    "xtick.labelsize": 13,
    "ytick.labelsize": 13
})

# ---------------------------
# Inputs
# ---------------------------
deg_path = "CBvsCT_deg.xls"
n_labels_per_side = 5

results_dir = "CBvsCT_deg_results"
os.makedirs(results_dir, exist_ok=True)

# ---------------------------
# Load data
# ---------------------------
df = pd.read_csv(deg_path, sep="\t")
df["log2FoldChange"] = pd.to_numeric(df["log2FoldChange"], errors="coerce")
df["padj"] = pd.to_numeric(df["padj"], errors="coerce")
df = df.dropna(subset=["log2FoldChange", "padj"]).copy()

# avoid inf from padj = 0
df["neglog10_padj"] = -np.log10(df["padj"].clip(lower=1e-300))

# ---------------------------
# Flip sign so positive = CT / CB
# ---------------------------
df["log2FoldChange"] = -df["log2FoldChange"]

# ---------------------------
# Define significance groups
# DESeq2 padj (BH-adjusted), padj < 0.05, |log2FC| > 1
# ---------------------------
sig_mask = (df["padj"] < 0.05) & (df["log2FoldChange"].abs() > 1)

df_gray = df[~sig_mask].copy()
df_blue = df[sig_mask & (df["log2FoldChange"] < -1)].copy()   # CB up
df_red  = df[sig_mask & (df["log2FoldChange"] > 1)].copy()    # CT up

# ---------------------------
# Pick top labeled genes only from significant sets
# top 5 most significant on each side
# ---------------------------
top_neg = df_blue.nlargest(n_labels_per_side, "neglog10_padj").copy()
top_pos = df_red.nlargest(n_labels_per_side, "neglog10_padj").copy()
highlight = pd.concat([top_neg, top_pos], axis=0).copy()

def base_volcano(ax):
    """Draw volcano with gray nonsig, blue left sig, red right sig."""

    # nonsignificant / filtered out
    ax.scatter(
        df_gray["log2FoldChange"], df_gray["neglog10_padj"],
        s=30, alpha=0.5, color="lightgray",
        edgecolors="none", zorder=1
    )

    # significant left side = CB up
    ax.scatter(
        df_blue["log2FoldChange"], df_blue["neglog10_padj"],
        s=50, alpha=0.5, color="#2B6CB0",
        edgecolors="gray", linewidths=0.3, zorder=2
    )

    # significant right side = CT up
    ax.scatter(
        df_red["log2FoldChange"], df_red["neglog10_padj"],
        s=50, alpha=0.5, color="#C53030",
        edgecolors="gray", linewidths=0.3, zorder=2
    )

    # highlighted labeled genes
    if len(highlight) > 0:
        ax.scatter(
            highlight["log2FoldChange"], highlight["neglog10_padj"],
            s=70, color="black",
            edgecolors="gray", linewidths=0.8,
            zorder=3
        )

    # threshold lines
    ax.axvline(1, linestyle="--", linewidth=1, color="0.35")
    ax.axvline(-1, linestyle="--", linewidth=1, color="0.35")
    ax.axhline(-np.log10(0.05), linestyle="--", linewidth=1, color="0.35")

    # axes labels + title
    ax.set_xlabel("log2(Fold Change) (CT / CB)")
    ax.set_ylabel("-log10(adjusted p-value)")
    ax.set_title(
        "Volcano plot\nGray = filtered out | Red = CT up | Blue = CB up"
    )

    # optional side labels
    # ax.text(2.7, 43, "CT up", fontsize=12, ha="right")
    # ax.text(-2.7, 43, "CB up", fontsize=12, ha="left")

    return ax


# ---------------------------
# Fixed axis limits
# ---------------------------
xmin, xmax = -3, 3
ymin, ymax = 0, 45

# ---------------------------
# 1) Volcano WITHOUT labels
# ---------------------------
fig, ax = plt.subplots(figsize=(10, 8))
base_volcano(ax)
ax.set_xlim(xmin, xmax)
ax.set_ylim(ymin, ymax)
fig.tight_layout()
fig.savefig(os.path.join(results_dir, "volcano_sig_colored_nonsig_gray_no_labels_CT_over_CB.png"), dpi=350)
fig.savefig(os.path.join(results_dir, "volcano_sig_colored_nonsig_gray_no_labels_CT_over_CB.svg"))
plt.close(fig)

# ---------------------------
# 2) Volcano WITH labels + short leader lines
# ---------------------------
fig, ax = plt.subplots(figsize=(10, 8))
base_volcano(ax)
ax.set_xlim(xmin, xmax)
ax.set_ylim(ymin, ymax)

# split highlights by side
left_highlight = highlight[highlight["log2FoldChange"] < 0].copy()
right_highlight = highlight[highlight["log2FoldChange"] > 0].copy()

# sort top-to-bottom so stagger looks clean
left_highlight = left_highlight.sort_values("neglog10_padj", ascending=False).reset_index(drop=True)
right_highlight = right_highlight.sort_values("neglog10_padj", ascending=False).reset_index(drop=True)

# small manual vertical staggering
left_y_offsets = [2.2, -1.0, 1.2, -1.6, 0.6, -2.2, 1.8, -0.6]
right_y_offsets = [2.0, -0.8, 1.4, -1.4, 0.8, -2.0, 1.8, -0.6]

# label left side (CB up)
for i, (_, r) in enumerate(left_highlight.iterrows()):
    x0 = float(r["log2FoldChange"])
    y0 = float(r["neglog10_padj"])
    gene_label = r["gene_name"] if "gene_name" in r and pd.notna(r["gene_name"]) else str(r.name)

    dy = left_y_offsets[i % len(left_y_offsets)]
    dx = -0.45

    ax.annotate(
        gene_label,
        xy=(x0, y0),
        xytext=(x0 + dx, y0 + dy),
        textcoords="data",
        ha="right",
        va="center",
        fontsize=11,
        arrowprops=dict(arrowstyle="-", lw=0.8, color="0.35"),
        zorder=4
    )

# label right side (CT up)
for i, (_, r) in enumerate(right_highlight.iterrows()):
    x0 = float(r["log2FoldChange"])
    y0 = float(r["neglog10_padj"])
    gene_label = r["gene_name"] if "gene_name" in r and pd.notna(r["gene_name"]) else str(r.name)

    dy = right_y_offsets[i % len(right_y_offsets)]
    dx = 0.45

    ax.annotate(
        gene_label,
        xy=(x0, y0),
        xytext=(x0 + dx, y0 + dy),
        textcoords="data",
        ha="left",
        va="center",
        fontsize=11,
        arrowprops=dict(arrowstyle="-", lw=0.8, color="0.35"),
        zorder=4
    )

fig.tight_layout()
fig.savefig(os.path.join(results_dir, "volcano_sig_colored_nonsig_gray_annotated_CT_over_CB.png"), dpi=350)
fig.savefig(os.path.join(results_dir, "volcano_sig_colored_nonsig_gray_annotated_CT_over_CB.svg"))
plt.close(fig)

print("Saved:")
print(f"Total genes: {len(df)}")
print(f"Filtered out (gray): {len(df_gray)}")
print(f"Significant left / blue (CB up): {len(df_blue)}")
print(f"Significant right / red (CT up): {len(df_red)}")
print(f" - {os.path.join(results_dir, 'volcano_sig_colored_nonsig_gray_no_labels_CT_over_CB.png')}")
print(f" - {os.path.join(results_dir, 'volcano_sig_colored_nonsig_gray_no_labels_CT_over_CB.svg')}")
print(f" - {os.path.join(results_dir, 'volcano_sig_colored_nonsig_gray_annotated_CT_over_CB.png')}")
print(f" - {os.path.join(results_dir, 'volcano_sig_colored_nonsig_gray_annotated_CT_over_CB.svg')}")