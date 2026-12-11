import scanpy as sc
import pandas as pd
import matplotlib.pyplot as plt
from pathlib import Path

Path("results").mkdir(exist_ok=True)
Path("figures").mkdir(exist_ok=True)

print("Reading metadata only...")
adata = sc.read_h5ad("data/raw/myeloid.h5ad", backed="r")
obs = adata.obs.copy()

cell_col = "celltype_subset"
if cell_col not in obs.columns:
    cell_col = "celltype_major"

# Count cells for each population in each donor
counts = pd.crosstab(obs["donor_id"], obs[cell_col])

# Calculate proportions within each donor
proportions = counts.div(counts.sum(axis=1), axis=0)

# Get clinical metadata for each donor
clinical_cols = ["ER", "PR", "HER2_IHC", "cancer_type"]
clinical_cols = [c for c in clinical_cols if c in obs.columns]

clinical = obs.groupby("donor_id")[clinical_cols].agg(
    lambda x: x.mode().iloc[0] if not x.mode().empty else None
)

combined = proportions.join(clinical)
combined.to_csv("results/extension_donor_proportions.csv")

# Compare average donor-level proportions across clinical groups
for group in clinical_cols:
    summary = combined.groupby(group)[counts.columns].mean()
    summary.to_csv(f"results/extension_by_{group}.csv")

    if len(summary) > 1:
        summary.T.plot(kind="bar", figsize=(11, 6))
        plt.ylabel("Mean proportion per donor")
        plt.title(f"Myeloid populations by {group}")
        plt.tight_layout()
        plt.savefig(f"figures/extension_by_{group}.png", dpi=300)
        plt.close()

print("EXTENSION COMPLETE")
print("Results: results/extension_donor_proportions.csv")
print("Figures: figures/extension_by_*.png")
adata.file.close()
