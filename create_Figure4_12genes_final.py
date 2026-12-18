import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

genes = [
    "NRP1", "LRP1", "TFRC", "ITGA5",
    "ITGB1", "ITGAV", "ITGB3", "ITGB5",
    "FABP3", "SSTR2", "CD24", "BOC"
]

types = [
    "malignant",
    "macrophage_monocytes",
    "lymphocytes",
    "oligodendrocytes_astrocytes_other"
]

labels = [
    "Malignant",
    "Macrophages / monocytes",
    "Lymphocytes",
    "Other non-malignant"
]

# Load metadata
meta = pd.read_csv(
    "GSE155446_human_cell_metadata.csv",
    dtype={"UPN": str}
)

df = meta[
    (meta["subgroup"] == "SHH") &
    (meta["coarse_cell_type"].isin(types))
].drop_duplicates("cell").copy().reset_index(drop=True)

assert len(df) == 8127
assert df["UPN"].nunique() == 9

# Read raw counts
with open("GSE155446_human_raw_counts") as f:
    header = [
        x.strip().strip('"')
        for x in f.readline().rstrip("\r\n").split(",")
    ]

    lookup = {
        cell: i for i, cell in enumerate(header[1:])
    }

    indices = np.array([
        lookup[cell] for cell in df["cell"]
    ])

    found = set()

    for line in f:
        gene, _, values = line.partition(",")
        gene = gene.strip().strip('"')

        if gene in genes:
            assert gene not in found, gene

            counts = np.fromstring(values, sep=",")
            assert len(counts) == len(header) - 1

            df[gene] = (
                counts[indices] > 0
            ).astype(int)

            found.add(gene)

assert found == set(genes)

# Panel A: detection by cell type
heat = (
    df.groupby("coarse_cell_type")[genes]
    .mean()
    .mul(100)
    .reindex(types)
)

# Load patient-level data and FDR
patient = pd.read_csv(
    "SHH_12genes_malignant_myeloid_patient.csv",
    dtype={"UPN": str}
)

stats = pd.read_csv(
    "SHH_12genes_malignant_myeloid_Wilcoxon.csv"
).set_index("Gene").reindex(genes)

assert stats["FDR"].notna().all()

def stars(fdr):
    if fdr < 0.0001:
        return "****"
    elif fdr < 0.001:
        return "***"
    elif fdr < 0.01:
        return "**"
    elif fdr < 0.05:
        return "*"
    return ""

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 10,
    "pdf.fonttype": 42,
    "ps.fonttype": 42
})

fig, (ax1, ax2) = plt.subplots(
    1, 2,
    figsize=(19, 6.8),
    gridspec_kw={
        "width_ratios": [1.05, 1.35]
    }
)

# ---------------------------
# PANEL A
# ---------------------------

im = ax1.imshow(
    heat.values,
    cmap="viridis",
    vmin=0,
    vmax=100,
    aspect="auto"
)

ax1.set_xticks(range(len(genes)))
ax1.set_xticklabels(
    genes,
    rotation=45,
    ha="right"
)

ax1.set_yticks(range(len(types)))
ax1.set_yticklabels([
    f"{label} (n={sum(df['coarse_cell_type'] == t):,})"
    for label, t in zip(labels, types)
])

ax1.set_title(
    "A. Transcript detection by cell type",
    fontsize=12,
    fontweight="bold"
)

for i in range(len(types)):
    for j in range(len(genes)):
        value = heat.iloc[i, j]

        ax1.text(
            j, i,
            f"{value:.1f}",
            ha="center",
            va="center",
            fontsize=7,
            color="black" if value >= 60 else "white"
        )

cbar = fig.colorbar(
    im,
    ax=ax1,
    fraction=0.035,
    pad=0.02
)

cbar.set_label(
    "Cells with detectable RNA (%)"
)

# ---------------------------
# PANEL B
# ---------------------------

colors = plt.get_cmap("tab20").colors

for j, gene in enumerate(genes):

    subset = patient[
        patient["Gene"] == gene
    ]

    wide = subset.pivot(
        index="UPN",
        columns="CellType",
        values="DetectionPct"
    ).dropna()

    diff = (
        wide["malignant"] -
        wide["macrophage_monocytes"]
    )

    assert len(diff) == 9

    offsets = np.linspace(
        -0.17, 0.17, len(diff)
    )

    ax2.scatter(
        np.full(len(diff), j) + offsets,
        diff.values,
        s=28,
        color=colors[j],
        alpha=0.85,
        edgecolors="none"
    )

    median = np.median(diff)

    ax2.plot(
        [j - 0.25, j + 0.25],
        [median, median],
        color="black",
        linewidth=2
    )

    marker = stars(
        float(stats.loc[gene, "FDR"])
    )

    if marker:
        ax2.text(
            j,
            94,
            marker,
            ha="center",
            va="center",
            fontsize=11,
            fontweight="bold"
        )

ax2.axhline(
    0,
    linestyle="--",
    color="gray",
    linewidth=0.8
)

ax2.set_xticks(range(len(genes)))
ax2.set_xticklabels(
    genes,
    rotation=45,
    ha="right"
)

ax2.set_xlim(-0.6, len(genes) - 0.4)
ax2.set_ylim(-85, 103)

ax2.set_ylabel(
    "Malignant minus myeloid detection\n"
    "(percentage points)"
)

ax2.set_title(
    "B. Patient-level paired differences (n = 9)",
    fontsize=12,
    fontweight="bold"
)

ax2.spines["top"].set_visible(False)
ax2.spines["right"].set_visible(False)

# Final layout
fig.subplots_adjust(
    left=0.13,
    right=0.98,
    top=0.90,
    bottom=0.19,
    wspace=0.42
)

fig.savefig(
    "Figure4_12genes_final.png",
    dpi=400,
    bbox_inches="tight"
)

fig.savefig(
    "Figure4_12genes_final.pdf",
    bbox_inches="tight"
)

plt.close(fig)

print("Final Figure 4 generated successfully.")
print("Figure4_12genes_final.png")
print("Figure4_12genes_final.pdf")
