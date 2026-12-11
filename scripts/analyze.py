import scanpy as sc
import pandas as pd
import matplotlib.pyplot as plt
from pathlib import Path

Path("results").mkdir(exist_ok=True)
Path("figures").mkdir(exist_ok=True)

print("Loading breast cancer dataset...")
adata = sc.read_h5ad("data/raw/myeloid.h5ad")

print(f"Loaded {adata.n_obs:,} cells and {adata.n_vars:,} genes.")

obs = adata.obs.copy()

# Save available metadata and category summaries
pd.DataFrame({
    "metadata_column": obs.columns
}).to_csv("results/metadata_columns.csv", index=False)

for col in [
    "celltype_major", "celltype_minor", "celltype_subset",
    "cell_type", "cancer_type", "ER", "HER2_IHC",
    "HER2_ISH", "donor_id"
]:
    if col in obs.columns:
        counts = obs[col].astype(str).value_counts(dropna=False)
        counts.to_csv(f"results/{col}_counts.csv", header=["cell_count"])

# Plot the most common cell types
cell_col = next(
    (c for c in ["celltype_major", "celltype_minor",
                 "celltype_subset", "cell_type"] if c in obs.columns),
    None
)

if cell_col:
    counts = obs[cell_col].astype(str).value_counts().head(15)
    counts.sort_values().plot(kind="barh", figsize=(9, 6))
    plt.xlabel("Number of cells")
    plt.ylabel("Cell type")
    plt.title("Most common immune-cell populations")
    plt.tight_layout()
    plt.savefig("figures/cell_populations.png", dpi=300)
    plt.close()

# Summarize cancer subtype metadata
subtype_cols = [
    c for c in ["cancer_type", "ER", "HER2_IHC", "HER2_ISH"]
    if c in obs.columns
]

if subtype_cols:
    obs[subtype_cols].astype(str).value_counts().to_csv(
        "results/cancer_subtype_metadata.csv",
        header=["cell_count"]
    )

# Checkpoint gene expression summaries
checkpoint_genes = ["CD274", "PDCD1LG2", "PDCD1", "CTLA4"]
available = [g for g in checkpoint_genes if g in adata.var_names]

if available:
    expression = adata[:, available].to_df()
    expression.to_csv("results/checkpoint_expression_by_cell.csv")
    print("Checkpoint genes found:", ", ".join(available))
else:
    print("Checkpoint genes not found under their standard gene symbols.")

print("\nAnalysis complete.")
print("Tables saved in results/")
print("Figures saved in figures/")
