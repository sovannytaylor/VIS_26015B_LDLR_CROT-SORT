import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import requests
import os

# Keep text editable in Illustrator
plt.rcParams["svg.fonttype"] = "none"

# Optional: cleaner fonts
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
PADJ_CUTOFF = 0.05
LOG2FC_CUTOFF = 1.0
TOP_N_TERMS = 20

LIBRARIES = [
    "GO_Biological_Process_2021",
    "MSigDB_Hallmark_2020",
    "Reactome_2022"
]

RESULTS_DIR = "CBvsCT_deg_results"
os.makedirs(RESULTS_DIR, exist_ok=True)

# Enrichr endpoints
ENRICHR_ADDLIST_URL = "https://maayanlab.cloud/Enrichr/addList"
ENRICHR_ENRICH_URL = "https://maayanlab.cloud/Enrichr/enrich"

# ---------------------------
# Load DEG table
# ---------------------------
df = pd.read_csv(deg_path, sep="\t")

df["log2FoldChange"] = pd.to_numeric(df["log2FoldChange"], errors="coerce")
df["padj"] = pd.to_numeric(df["padj"], errors="coerce")

df = df.dropna(subset=["gene_name", "log2FoldChange", "padj"]).copy()
df["gene_name"] = df["gene_name"].astype(str).str.strip()

# ---------------------------
# Flip sign so it is CT / CB
# positive = CT-up
# negative = CB-up
# ---------------------------
df["log2FoldChange"] = -df["log2FoldChange"]

# ---------------------------
# Filter DEGs consistently
# ---------------------------
df_sig = df[df["padj"] < PADJ_CUTOFF].copy()
df_sig = df_sig[df_sig["log2FoldChange"].abs() > LOG2FC_CUTOFF].copy()

ct_up = df_sig[df_sig["log2FoldChange"] > 0].copy()
cb_up = df_sig[df_sig["log2FoldChange"] < 0].copy()

ct_genes = ct_up["gene_name"].dropna().drop_duplicates().tolist()
cb_genes = cb_up["gene_name"].dropna().drop_duplicates().tolist()

print(f"Total genes: {len(df)}")
print(f"Genes after padj < {PADJ_CUTOFF}: {(df['padj'] < PADJ_CUTOFF).sum()}")
print(f"Genes after both filters: {len(df_sig)}")
print(f"CT-up genes: {len(ct_genes)}")
print(f"CB-up genes: {len(cb_genes)}")

# ---------------------------
# Helpers
# ---------------------------
def shorten_term(term, max_len=70):
    return term if len(term) <= max_len else term[:max_len - 3] + "..."

def safe_name(text):
    return (
        text.replace(" ", "_")
            .replace("/", "_")
            .replace("(", "")
            .replace(")", "")
            .replace("-", "_")
    )

# ---------------------------
# Enrichr function
# ---------------------------
def run_enrichr_library(gene_list, description, library_name):
    if len(gene_list) == 0:
        return pd.DataFrame(columns=[
            "Rank", "Term", "P_value", "Z_score", "Combined_score",
            "Overlapping_genes", "Adjusted_p_value",
            "Old_p_value", "Old_adjusted_p_value", "minus_log10_adj_p", "Plot_term"
        ])

    payload = {
        "list": "\n".join(gene_list),
        "description": description
    }

    add_resp = requests.post(ENRICHR_ADDLIST_URL, files=payload, timeout=60)
    add_resp.raise_for_status()
    user_list_id = add_resp.json()["userListId"]

    params = {
        "userListId": user_list_id,
        "backgroundType": library_name
    }

    enrich_resp = requests.get(ENRICHR_ENRICH_URL, params=params, timeout=60)
    enrich_resp.raise_for_status()

    if library_name not in enrich_resp.json():
        return pd.DataFrame(columns=[
            "Rank", "Term", "P_value", "Z_score", "Combined_score",
            "Overlapping_genes", "Adjusted_p_value",
            "Old_p_value", "Old_adjusted_p_value", "minus_log10_adj_p", "Plot_term"
        ])

    results = enrich_resp.json()[library_name]

    go_df = pd.DataFrame(
        results,
        columns=[
            "Rank", "Term", "P_value", "Z_score", "Combined_score",
            "Overlapping_genes", "Adjusted_p_value",
            "Old_p_value", "Old_adjusted_p_value"
        ]
    )

    go_df["Adjusted_p_value"] = pd.to_numeric(go_df["Adjusted_p_value"], errors="coerce")
    go_df = go_df.dropna(subset=["Adjusted_p_value"]).copy()
    go_df["minus_log10_adj_p"] = -np.log10(go_df["Adjusted_p_value"].clip(lower=1e-300))
    go_df = go_df.sort_values("Adjusted_p_value")
    go_df["Plot_term"] = go_df["Term"].apply(shorten_term)

    return go_df

# ---------------------------
# Run enrichment for all libraries
# ---------------------------
all_results = {}

for lib in LIBRARIES:
    print(f"\nRunning Enrichr for library: {lib}")

    ct_res = run_enrichr_library(ct_genes, f"CT-up genes | {lib}", lib)
    cb_res = run_enrichr_library(cb_genes, f"CB-up genes | {lib}", lib)

    all_results[("CT", lib)] = ct_res
    all_results[("CB", lib)] = cb_res

# ---------------------------
# Save results
# ---------------------------
summary_rows = []

for (group, lib), res_df in all_results.items():
    lib_safe = safe_name(lib)

    full_out = os.path.join(RESULTS_DIR, f"{group}_up_{lib_safe}_full.csv")
    top_out = os.path.join(RESULTS_DIR, f"{group}_up_{lib_safe}_top{TOP_N_TERMS}.csv")

    res_df.to_csv(full_out, index=False)

    top_df = res_df.head(TOP_N_TERMS).copy()
    top_df.to_csv(top_out, index=False)

    if res_df.empty:
        n_sig = 0
        top_term = np.nan
        top_adj_p = np.nan
    else:
        n_sig = (res_df["Adjusted_p_value"] < 0.05).sum()
        top_term = res_df.iloc[0]["Term"]
        top_adj_p = res_df.iloc[0]["Adjusted_p_value"]

    summary_rows.append({
        "group": group,
        "library": lib,
        "n_input_genes": len(ct_genes) if group == "CT" else len(cb_genes),
        "n_terms_returned": len(res_df),
        "n_terms_adj_p_lt_0_05": n_sig,
        "top_term": top_term,
        "top_term_adjusted_p_value": top_adj_p
    })

summary_df = pd.DataFrame(summary_rows)
summary_df.to_csv(os.path.join(RESULTS_DIR, "Enrichr_multilibrary_summary.csv"), index=False)

# ---------------------------
# Plot results for each library and direction
# ---------------------------
for (group, lib), res_df in all_results.items():
    if res_df.empty:
        print(f"No enrichment results for {group} - {lib}")
        continue

    top_df = res_df.head(TOP_N_TERMS).sort_values("minus_log10_adj_p").copy()
    if top_df.empty:
        print(f"No top terms to plot for {group} - {lib}")
        continue

    color = "#C53030" if group == "CT" else "#2B6CB0"

    fig, ax = plt.subplots(figsize=(10, 8))
    ax.barh(top_df["Plot_term"], top_df["minus_log10_adj_p"], color=color)
    ax.set_xlabel("-log10(adjusted p-value)")
    ax.set_title(f"{lib} - {group} up")

    plt.tight_layout()

    lib_safe = safe_name(lib)
    png_out = os.path.join(RESULTS_DIR, f"{group}_up_{lib_safe}.png")
    svg_out = os.path.join(RESULTS_DIR, f"{group}_up_{lib_safe}.svg")

    plt.savefig(png_out, dpi=350)
    plt.savefig(svg_out)
    plt.show()

# ---------------------------
# Optional: combined figure per library
# ---------------------------
for lib in LIBRARIES:
    ct_res = all_results[("CT", lib)]
    cb_res = all_results[("CB", lib)]

    if ct_res.empty and cb_res.empty:
        continue

    fig, axes = plt.subplots(
        nrows=1,
        ncols=2,
        figsize=(18, 8),
        sharex=False
    )

    # CB on left
    ax = axes[0]
    if not cb_res.empty:
        cb_top = cb_res.head(TOP_N_TERMS).sort_values("minus_log10_adj_p").copy()
        ax.barh(cb_top["Plot_term"], cb_top["minus_log10_adj_p"], color="#2B6CB0")
    ax.set_title(f"{lib} - CB up")
    ax.set_xlabel("-log10(adjusted p-value)")

    # CT on right
    ax = axes[1]
    if not ct_res.empty:
        ct_top = ct_res.head(TOP_N_TERMS).sort_values("minus_log10_adj_p").copy()
        ax.barh(ct_top["Plot_term"], ct_top["minus_log10_adj_p"], color="#C53030")
    ax.set_title(f"{lib} - CT up")
    ax.set_xlabel("-log10(adjusted p-value)")

    fig.suptitle(f"Enrichr results: {lib}", fontsize=18, y=0.98)
    plt.tight_layout(rect=[0, 0, 1, 0.95])

    lib_safe = safe_name(lib)
    combo_png = os.path.join(RESULTS_DIR, f"combined_{lib_safe}.png")
    combo_svg = os.path.join(RESULTS_DIR, f"combined_{lib_safe}.svg")

    plt.savefig(combo_png, dpi=350)
    plt.savefig(combo_svg)
    plt.show()

print(f"\nAll results saved in: {RESULTS_DIR}/")
print("Saved summary:")
print(f" - {os.path.join(RESULTS_DIR, 'Enrichr_multilibrary_summary.csv')}")
for lib in LIBRARIES:
    lib_safe = safe_name(lib)
    print(f" - {os.path.join(RESULTS_DIR, f'combined_{lib_safe}.png')}")
    print(f" - {os.path.join(RESULTS_DIR, f'combined_{lib_safe}.svg')}")