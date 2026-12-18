import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

genes = [
    "NRP1", "LRP1", "TFRC", "ITGA5",
    "ITGB1", "ITGAV", "ITGB3", "ITGB5",
    "FABP3", "SSTR2", "CD24", "BOC"
]

meta = pd.read_csv(
    "GSE155446_human_cell_metadata.csv",
    dtype={"UPN": str}
)

meta = meta[
    (meta["subgroup"] == "SHH") &
    (meta["coarse_cell_type"] == "malignant")
].drop_duplicates("cell").copy().reset_index(drop=True)

assert len(meta) == 6044
assert meta["UPN"].nunique() == 9

with open("GSE155446_human_raw_counts") as f:
    header = [
        x.strip().strip('"')
        for x in f.readline().rstrip("\r\n").split(",")
    ]

    lookup = {c: i for i, c in enumerate(header[1:])}
    indices = np.array([lookup[c] for c in meta["cell"]])

    found = set()

    for line in f:
        gene, _, values = line.partition(",")
        gene = gene.strip().strip('"')

        if gene in genes:
            assert gene not in found, f"Duplicate gene: {gene}"
            counts = np.fromstring(values, sep=",")
            assert len(counts) == len(header) - 1

            meta[gene] = (counts[indices] > 0).astype(int)
            found.add(gene)

assert found == set(genes), f"Missing: {set(genes) - found}"

patient_order = [
    "801", "831", "877", "898", "1224",
    "1235", "1325", "1397", "1416"
]

heatmap = (
    meta.groupby("UPN")[genes]
    .mean()
    .mul(100)
    .reindex(patient_order)
)

assert not heatmap.isna().any().any()

cell_counts = meta.groupby("UPN").size()
ylabels = [
    f"{p} (n={cell_counts[p]})"
    for p in patient_order
]

fig, ax = plt.subplots(figsize=(14, 6.5))

im = ax.imshow(
    heatmap.values,
    cmap="viridis",
    vmin=0,
    vmax=100,
    aspect="auto"
)

ax.set_xticks(np.arange(len(genes)))
ax.set_xticklabels(
    genes,
    rotation=0,
    fontsize=10
)

ax.set_yticks(np.arange(len(patient_order)))
ax.set_yticklabels(ylabels, fontsize=10)

ax.set_xlabel("Candidate and exploratory genes")
ax.set_ylabel("SHH medulloblastoma patients")

ax.set_title(
    "Patient-level detection of targeting-associated genes",
    fontsize=13,
    fontweight="bold",
    pad=12
)

for i in range(len(patient_order)):
    for j in range(len(genes)):
        value = heatmap.iloc[i, j]

        color = "black" if value >= 60 else "white"

        ax.text(
            j, i,
            f"{value:.1f}",
            ha="center",
            va="center",
            color=color,
            fontsize=8
        )

cbar = fig.colorbar(
    im,
    ax=ax,
    fraction=0.035,
    pad=0.02
)

cbar.set_label(
    "Cells with detectable RNA (%)"
)

fig.tight_layout()

fig.savefig(
    "Figure2_12genes_patient_heatmap.png",
    dpi=400,
    bbox_inches="tight"
)

fig.savefig(
    "Figure2_12genes_patient_heatmap.pdf",
    bbox_inches="tight"
)

heatmap.to_csv(
    "Figure2_12genes_patient_heatmap_data.csv"
)

plt.close(fig)

print("Figure 2 generated successfully.")
print("Patients:", len(heatmap))
print("Genes:", len(heatmap.columns))
print("Figure2_12genes_patient_heatmap.png")
print("Figure2_12genes_patient_heatmap.pdf")
