import pandas as pd
import numpy as np
import matplotlib.pyplot as plt

# Keep text editable in Illustrator SVG
plt.rcParams["svg.fonttype"] = "none"

# ---------------------------
# Inputs
# ---------------------------
deg_path = "KOvsWT_deg_all.xls"   # tab-delimited file despite .xls extension


# Curated “compensation” panel:
# alternative LDL/lipoprotein uptake routes + key regulators
panel = [
    # Core LDLR axis
    ("LDLR",   "LDL receptor"),
    ("PCSK9",  "LDLR degradation"),
    ("MYLIP",  "IDOL (LDLR E3 ligase)"),

    # LRP family / LDLR-related
    ("LRP1",    "LDL/ApoE receptor"),
    ("LRP2",    "Megalin"),
    ("LRP5",    "LDL/ApoE-related"),
    ("LRP6",    "LDL/ApoE-related"),
    ("LRP10",   "LDLR-related"),
    ("LDLRAP1", "LDLR adaptor"),
    ("LDLRAD1", "LDLR-related"),
    ("LDLRAD3", "LDLR-related"),

    # Scavenger receptors / modified LDL
    ("SCARB1", "SR-B1 (HDL uptake)"),
    ("SCARA3", "Scavenger receptor"),
    ("SCARF2", "Scavenger receptor"),
    ("OLR1",   "LOX-1 (oxLDL)"),
    ("CD36",   "Scavenger receptor"),
    ("MSR1",   "SR-A (macrophage)"),

    # Heparan sulfate proteoglycan route (LDL/VLDL remnants)
    ("HSPG2", "HSPG binding"),
    ("SDC1",  "Syndecan-1"),

    # Lipoprotein metabolism / secretion
    ("APOB",    "ApoB (VLDL/LDL)"),
    ("APOE",    "ApoE"),
    ("MTTP",    "VLDL assembly"),
    ("ANGPTL3", "Lipase regulator"),
]

# ---------------------------
# Load DEG table
# ---------------------------
df = pd.read_csv(deg_path, sep="\t")

# Make sure key columns are numeric
for c in ["log2FoldChange", "padj"]:
    df[c] = pd.to_numeric(df[c], errors="coerce")

df = df.dropna(subset=["gene_name", "log2FoldChange", "padj"]).copy()
df["neglog10_padj"] = -np.log10(df["padj"].clip(lower=1e-300))

# Handle duplicates safely by taking the row with the smallest padj per gene
gene_to_rows = df.groupby("gene_name", sort=False)

records = []
missing = []

for gene, desc in panel:
    if gene in gene_to_rows.groups:
        sub = gene_to_rows.get_group(gene).sort_values("padj").iloc[0]
        records.append({
            "gene": gene,
            "desc": desc,
            "label": f"{gene} ({desc})",
            "log2FC": float(sub["log2FoldChange"]),
            "padj": float(sub["padj"]),
            "neglog10": float(sub["neglog10_padj"]),
        })
    else:
        missing.append(gene)

panel_df = pd.DataFrame(records)

# ---------------------------
# Plot (lollipop + dot size by significance)
# ---------------------------
if panel_df.empty:
    raise ValueError("None of the curated panel genes were found in the DEG table.")

# Order by effect size (abs log2FC), then significance
panel_df["abs"] = panel_df["log2FC"].abs()
panel_df = panel_df.sort_values(["abs", "neglog10"], ascending=[False, False]).reset_index(drop=True)

# Dot size from significance, capped (so one gene doesn't dominate)
size = np.clip(panel_df["neglog10"], 0, 50)
dot_sizes = 30 + (size / 50.0) * 220

# Color by direction
colors = np.where(panel_df["log2FC"] >= 0, "#C53030", "#2B6CB0")

y = np.arange(len(panel_df))

fig, ax = plt.subplots(figsize=(11, max(5, 0.42 * len(panel_df) + 1.5)))

# Lollipop stems
ax.hlines(y=y, xmin=0, xmax=panel_df["log2FC"], color="0.7", linewidth=1.2, zorder=1)

# Dots
ax.scatter(
    panel_df["log2FC"], y,
    s=dot_sizes,
    color=colors,
    edgecolors="0.35",
    linewidths=0.8,
    zorder=2
)

ax.axvline(0, color="0.25", linewidth=1.2)
ax.set_yticks(y)
ax.set_yticklabels(panel_df["label"], fontsize=10)
ax.invert_yaxis()

# Symmetric x-limits around 0 for interpretability
lim = max(1.0, float(panel_df["abs"].max()) * 1.15)
ax.set_xlim(-lim, lim)

ax.set_xlabel("log2(Fold Change) (KO / WT)")
ax.set_title(
    "LDLR KO (HepG2): candidate compensatory lipoprotein uptake pathways\n"
    "Dot size = -log10(FDR), color = direction"
)

# Show which panel genes were absent from your DEG table (optional note)
if missing:
    note = "Not found: " + ", ".join(missing[:10]) + (" …" if len(missing) > 10 else "")
    ax.text(0.99, 0.02, note, transform=ax.transAxes,
            ha="right", va="bottom", fontsize=9, color="0.35")

fig.tight_layout()

# Save outputs
fig.savefig("ldlrko_compensation_panel.png", dpi=350)
fig.savefig("ldlrko_compensation_panel.svg")

plt.show()