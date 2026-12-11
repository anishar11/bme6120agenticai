import pandas as pd
import matplotlib.pyplot as plt
from pathlib import Path

Path("figures").mkdir(exist_ok=True)

files = {
    "celltype_major": "Major cell populations",
    "celltype_minor": "Detailed cell populations",
    "celltype_subset": "Cell population subsets",
    "donor_id": "Cells per tumor donor",
    "cancer_type": "Cells by cancer type"
}

for filename, title in files.items():
    path = Path(f"results/{filename}_counts.csv")
    if not path.exists():
        continue

    df = pd.read_csv(path, index_col=0)
    counts = df.iloc[:, 0].sort_values()

    plt.figure(figsize=(9, 6))
    counts.plot(kind="barh")
    plt.title(title)
    plt.xlabel("Number of cells")
    plt.tight_layout()
    plt.savefig(f"figures/{filename}.png", dpi=300)
    plt.close()
    print("Created:", f"figures/{filename}.png")

print("All available figures created.")
