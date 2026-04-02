import os
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt

# Keep text editable in Illustrator
plt.rcParams["svg.fonttype"] = "none"

# Optional: make fonts a bit cleaner
plt.rcParams.update({
    "font.size": 13,
    "axes.labelsize": 15,
    "axes.titlesize": 16,
    "xtick.labelsize": 12,
    "ytick.labelsize": 12
})

# ---------------------------
# Inputs
# ---------------------------
deg_path = "CBvsCT_deg.xls"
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
# Flip sign so result is CT / CB
# positive = up in CT
# negative = up in CB
# ---------------------------
df["log2FoldChange"] = -df["log2FoldChange"]

# ---------------------------
# Canonical cell cycle gene sets
# ---------------------------
cell_cycle_sets = {
    "G1/S": [
        "MCM2", "MCM3", "MCM4", "MCM5", "MCM6", "MCM7",
        "PCNA", "TYMS", "FEN1", "RFC2", "RRM1", "UNG",
        "GINS2", "CDCA7", "DTL", "PRIM1", "UHRF1",
        "HELLS", "CDC6", "EXO1", "TIPIN", "DSCC1", "BLM"
    ],
    "G2/M": [
        "HMGB2", "CDK1", "NUSAP1", "UBE2C", "BIRC5",
        "TOP2A", "NDC80", "CKS2", "NUF2", "AURKB",
        "MKI67", "CENPF", "TPX2", "CCNB1", "CCNB2",
        "CDC20", "MELK", "KIF11", "KIF20B", "AURKA",
        "PLK1", "CENPE", "TTK", "ASPM"
    ]
}

# ---------------------------
# Canonical quick-check markers
# NOTE: intentionally no filtering here
# ---------------------------
marker_genes = [
    "MKI67", "TOP2A", "PCNA", "CDK1", "CCNB1", "CCNB2",
    "MCM2", "MCM3", "MCM4", "MCM5", "MCM6", "MCM7",
    "TYMS", "UBE2C", "BIRC5", "AURKB", "PLK1", "CDC20"
]

marker_df = (
    df[df["gene_name"].isin(marker_genes)]
    .loc[:, ["gene_name", "log2FoldChange", "padj"]]
    .copy()
)

marker_df["neglog10_padj"] = -np.log10(marker_df["padj"].clip(lower=1e-300))

if not marker_df.empty:
    marker_df["neglog10_padj"] = -np.log10(marker_df["padj"].clip(lower=1e-300))
    marker_df["is_padj_lt_0_05"] = marker_df["padj"] < 0.05
    marker_df["is_abs_log2FC_gt_1"] = marker_df["log2FoldChange"].abs() > 1
    marker_df["is_sig_and_abs_log2FC_gt_1"] = (
        marker_df["is_padj_lt_0_05"] & marker_df["is_abs_log2FC_gt_1"]
    )
    marker_df = marker_df.sort_values("log2FoldChange", ascending=False)

print("\n==============================")
print("Canonical cell cycle markers")
print("==============================")
if marker_df.empty:
    print("None of the requested marker genes were found in the dataset.")
else:
    print(
        marker_df.loc[:, [
            "gene_name", "log2FoldChange", "padj",
            "is_padj_lt_0_05", "is_abs_log2FC_gt_1", "is_sig_and_abs_log2FC_gt_1"
        ]].to_string(index=False)
    )

# ---------------------------
# Gene-set scoring function
# NOTE: intentionally uses full dataframe, no filtering
# ---------------------------
def summarize_gene_set(df_in, gene_list, set_name):
    subset = df_in[df_in["gene_name"].isin(gene_list)].copy()

    n_found = subset["gene_name"].nunique()
    n_total = len(set(gene_list))

    if subset.empty:
        return {
            "set": set_name,
            "n_found": 0,
            "n_total": n_total,
            "mean_log2FC": np.nan,
            "median_log2FC": np.nan,
            "mean_neglog10_padj": np.nan,
            "percent_significant_padj_lt_0_05": np.nan,
            "percent_abs_log2FC_gt_1": np.nan,
            "percent_sig_and_abs_log2FC_gt_1": np.nan,
            "fraction_positive_CT_up": np.nan
        }, subset

    subset["neglog10_padj"] = -np.log10(subset["padj"].clip(lower=1e-300))
    subset["is_padj_lt_0_05"] = subset["padj"] < 0.05
    subset["is_abs_log2FC_gt_1"] = subset["log2FoldChange"].abs() > 1
    subset["is_sig_and_abs_log2FC_gt_1"] = (
        subset["is_padj_lt_0_05"] & subset["is_abs_log2FC_gt_1"]
    )

    summary = {
        "set": set_name,
        "n_found": n_found,
        "n_total": n_total,
        "mean_log2FC": subset["log2FoldChange"].mean(),
        "median_log2FC": subset["log2FoldChange"].median(),
        "mean_neglog10_padj": subset["neglog10_padj"].mean(),
        "percent_significant_padj_lt_0_05": 100 * subset["is_padj_lt_0_05"].mean(),
        "percent_abs_log2FC_gt_1": 100 * subset["is_abs_log2FC_gt_1"].mean(),
        "percent_sig_and_abs_log2FC_gt_1": 100 * subset["is_sig_and_abs_log2FC_gt_1"].mean(),
        "fraction_positive_CT_up": subset["log2FoldChange"].gt(0).mean()
    }

    subset = subset.sort_values("log2FoldChange", ascending=False)
    return summary, subset

# ---------------------------
# Summarize G1/S and G2/M
# ---------------------------
summaries = []
subsets = {}

for set_name, genes in cell_cycle_sets.items():
    summary, subset = summarize_gene_set(df, genes, set_name)
    summaries.append(summary)
    subsets[set_name] = subset

summary_df = pd.DataFrame(summaries)

print("\n==============================")
print("Cell cycle gene-set summary")
print("==============================")
print(summary_df.to_string(index=False))

# ---------------------------
# Save summary tables
# ---------------------------
summary_df.to_csv(
    os.path.join(results_dir, "CTvsCB_cell_cycle_program_summary_unfiltered.csv"),
    index=False
)
marker_df.to_csv(
    os.path.join(results_dir, "CTvsCB_cell_cycle_marker_table_unfiltered.csv"),
    index=False
)

for set_name, subset in subsets.items():
    safe_name = set_name.replace("/", "_")
    subset.to_csv(
        os.path.join(results_dir, f"CTvsCB_{safe_name}_genes_found_unfiltered.csv"),
        index=False
    )

# ---------------------------
# Print genes found in each set
# ---------------------------
for set_name, subset in subsets.items():
    print(f"\n==============================")
    print(f"{set_name} genes found")
    print("==============================")
    if subset.empty:
        print("No genes from this set were found.")
    else:
        print(
            subset.loc[:, [
                "gene_name", "log2FoldChange", "padj",
                "is_padj_lt_0_05", "is_abs_log2FC_gt_1", "is_sig_and_abs_log2FC_gt_1"
            ]].to_string(index=False)
        )

# ---------------------------
# Plot average log2FC per gene set
# positive = enriched in CT
# negative = enriched in CB
# ---------------------------
plot_df = summary_df.dropna(subset=["mean_log2FC"]).copy()

fig, ax = plt.subplots(figsize=(6.5, 4.8))

colors = [
    "#C53030" if x > 0 else "#2B6CB0"
    for x in plot_df["mean_log2FC"]
]

ax.bar(
    plot_df["set"],
    plot_df["mean_log2FC"],
    color=colors
)

ax.axhline(0, color="black", linewidth=1)
ax.set_ylabel("Mean log2(Fold Change) (CT / CB)")
ax.set_title("Cell cycle program bias (unfiltered marker-set view)")

plt.tight_layout()
plt.savefig(os.path.join(results_dir, "CTvsCB_cell_cycle_program_scores_unfiltered.png"), dpi=350)
plt.savefig(os.path.join(results_dir, "CTvsCB_cell_cycle_program_scores_unfiltered.svg"))
plt.show()

# ---------------------------
# Optional: plot canonical marker genes found
# NOTE: still unfiltered, all requested markers shown
# ---------------------------
if not marker_df.empty:
    marker_plot = marker_df.copy()
    marker_plot = marker_plot.sort_values("log2FoldChange")

    fig, ax = plt.subplots(figsize=(8, 6.5))

    marker_colors = [
        "#C53030" if x > 0 else "#2B6CB0"
        for x in marker_plot["log2FoldChange"]
    ]

    ax.barh(
        marker_plot["gene_name"],
        marker_plot["log2FoldChange"],
        color=marker_colors
    )

    ax.axvline(0, color="black", linewidth=1)
    ax.set_xlabel("log2(Fold Change) (CT / CB)")
    ax.set_title("Canonical cell cycle markers in CT vs CB (unfiltered)")

    plt.tight_layout()
    plt.savefig(os.path.join(results_dir, "CTvsCB_cell_cycle_markers_unfiltered.png"), dpi=350)
    plt.savefig(os.path.join(results_dir, "CTvsCB_cell_cycle_markers_unfiltered.svg"))
    plt.show()

print("\nSaved:")
print(f" - {os.path.join(results_dir, 'CTvsCB_cell_cycle_program_summary_unfiltered.csv')}")
print(f" - {os.path.join(results_dir, 'CTvsCB_cell_cycle_marker_table_unfiltered.csv')}")
print(f" - {os.path.join(results_dir, 'CTvsCB_cell_cycle_program_scores_unfiltered.png')}")
print(f" - {os.path.join(results_dir, 'CTvsCB_cell_cycle_program_scores_unfiltered.svg')}")
if not marker_df.empty:
    print(f" - {os.path.join(results_dir, 'CTvsCB_cell_cycle_markers_unfiltered.png')}")
    print(f" - {os.path.join(results_dir, 'CTvsCB_cell_cycle_markers_unfiltered.svg')}")