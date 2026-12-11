import scanpy as sc
import pandas as pd
import numpy as np
from pathlib import Path
import matplotlib.pyplot as plt

Path("results").mkdir(exist_ok=True)
Path("figures").mkdir(exist_ok=True)

print("Loading dataset...")
adata = sc.read_h5ad("data/raw/myeloid.h5ad")
obs = adata.obs.copy()

# Identify cell type and subtype columns
cell_col = next(c for c in [
    "celltype_major", "celltype_minor",
    "celltype_subset", "cell_type"
] if c in obs.columns)

print("Using cell annotation:", cell_col)

# Cell type counts by donor
if "donor_id" in obs:
    donor_counts = pd.crosstab(obs["donor_id"], obs[cell_col])
    donor_counts.to_csv("results/celltypes_by_donor.csv")

    donor_props = donor_counts.div(
        donor_counts.sum(axis=1), axis=0
    )
    donor_props.to_csv("results/celltype_proportions_by_donor.csv")

# Cell types by cancer subtype
for subtype in ["cancer_type", "ER", "HER2_IHC"]:
    if subtype in obs.columns:
        table = pd.crosstab(obs[subtype], obs[cell_col])
        table.to_csv(f"results/celltypes_by_{subtype}.csv")

        proportions = table.div(table.sum(axis=1), axis=0)
        proportions.to_csv(
            f"results/celltype_proportions_by_{subtype}.csv"
        )

        proportions.plot(
            kind="bar", stacked=True, figsize=(11, 6)
        )
        plt.ylabel("Proportion of cells")
        plt.title(f"Cell-type proportions by {subtype}")
        plt.legend(bbox_to_anchor=(1.02, 1), loc="upper left")
        plt.tight_layout()
        plt.savefig(
            f"figures/celltypes_by_{subtype}.png",
            dpi=300
        )
        plt.close()

# Identify marker genes for annotated cell populations
print("Calculating marker genes...")
adata.obs[cell_col] = adata.obs[cell_col].astype("category")

sc.tl.rank_genes_groups(
    adata,
    groupby=cell_col,
    method="wilcoxon",
    use_raw=True if adata.raw is not None else False
)

markers = sc.get.rank_genes_groups_df(
    adata, group=None
)
markers.to_csv("results/celltype_marker_genes.csv", index=False)

print("Done. New tables saved in results/.")
print("New figures saved in figures/.")
