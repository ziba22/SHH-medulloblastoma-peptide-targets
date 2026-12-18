import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import gzip
import re

genes = [
    "NRP1", "LRP1", "TFRC", "ITGA5",
    "ITGB1", "ITGAV", "ITGB5", "FABP3"
]

groups = ["SHH", "WNT", "GROUP3", "GROUP4"]
labels = ["SHH", "WNT", "Group 3", "Group 4"]

matrix = pd.read_csv(
    "GSE85217_M_exp_763_MB_SubtypeStudy_TaylorLab.txt",
    sep="\t",
    low_memory=False
)

stats = pd.read_csv(
    "SHH_8genes_24_pairwise_comparisons.csv"
)

# Read sample metadata
titles = None
subgroups = None

with gzip.open("GSE85217_series_matrix.txt.gz", "rt") as f:
    for line in f:
        if line.startswith("!Sample_title"):
            titles = [
                x.strip('"')
                for x in line.rstrip("\n").split("\t")[1:]
            ]

        if line.startswith("!Sample_characteristics_ch1"):
            values = [
                x.strip('"')
                for x in line.rstrip("\n").split("\t")[1:]
            ]

            matches = [
                re.search(
                    r"\b(SHH|WNT|Group\s*3|Group\s*4)\b",
                    x, re.I
                )
                for x in values
            ]

            if sum(
                m is not None and m.group(1).upper() == "SHH"
                for m in matches
            ) == 223:
                subgroups = [
                    m.group(1).upper().replace(" ", "")
                    if m else "UNKNOWN"
                    for m in matches
                ]

assert titles is not None and subgroups is not None
assert len(titles) == len(subgroups) == 763

assert pd.Series(subgroups).value_counts().to_dict() == {
    "SHH": 223,
    "WNT": 70,
    "GROUP3": 144,
    "GROUP4": 326
}

assert len(stats) == 24
assert not stats.duplicated(
    ["Gene", "Comparison"]
).any()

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
    "font.size": 9,
    "pdf.fonttype": 42,
    "ps.fonttype": 42
})

fig, axes = plt.subplots(
    2, 4, figsize=(16, 7.2)
)

for i, gene in enumerate(genes):

    ax = axes.flat[i]

    subset = matrix[
        matrix["HGNC_symbol_from_ensemblv77"] == gene
    ]

    assert len(subset) == 1, gene

    values = pd.to_numeric(
        subset[titles].iloc[0],
        errors="coerce"
    ).to_numpy()

    assert np.isfinite(values).all()

    data = [
        values[np.array(subgroups) == g]
        for g in groups
    ]

    bp = ax.boxplot(
        data,
        positions=[1, 2, 3, 4],
        widths=0.55,
        patch_artist=True,
        showfliers=True,
        flierprops={
            "marker": ".",
            "markersize": 1.7,
            "markerfacecolor": "0.65",
            "markeredgecolor": "none",
            "alpha": 0.45
        },
        medianprops={
            "color": "#D46A35",
            "linewidth": 1.7
        },
        boxprops={
            "edgecolor": "0.4",
            "linewidth": 0.85
        },
        whiskerprops={
            "color": "0.5",
            "linewidth": 0.85
        },
        capprops={
            "color": "0.5",
            "linewidth": 0.85
        }
    )

    for j, patch in enumerate(bp["boxes"]):
        patch.set_facecolor(
            "#DCE8EF" if j == 0 else "#E5E5E5"
        )

    low = min(np.min(x) for x in data)
    high = max(np.max(x) for x in data)
    span = max(high - low, 0.5)

    ax.set_ylim(
        low - 0.08 * span,
        high + 0.23 * span
    )

    for j, group in enumerate(groups[1:], start=2):
        comparison = "SHH vs " + group

        record = stats[
            (stats["Gene"] == gene) &
            (stats["Comparison"] == comparison)
        ]

        assert len(record) == 1

        marker = stars(float(record["FDR"].iloc[0]))

        if marker:
            ax.text(
                j,
                high + 0.10 * span,
                marker,
                ha="center",
                va="bottom",
                fontsize=10,
                fontweight="bold"
            )

    ax.set_xticks([1, 2, 3, 4])
    ax.set_xticklabels([
        f"{name}\n(n={len(x)})"
        for name, x in zip(labels, data)
    ], fontsize=7.5)

    ax.set_title(
        f"{chr(65+i)}. {gene}",
        fontweight="bold",
        fontsize=11,
        loc="left"
    )

    # Revised Y-axis label
    if i % 4 == 0:
        ax.set_ylabel(
            "Normalized microarray expression",
            fontsize=9
        )

    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.tick_params(axis="both", length=3)

# Revised layout: statistical footnote removed
fig.subplots_adjust(
    left=0.075,
    right=0.985,
    top=0.94,
    bottom=0.10,
    wspace=0.35,
    hspace=0.42
)

fig.savefig(
    "Figure1_8genes_revised.png",
    dpi=400,
    bbox_inches="tight"
)

fig.savefig(
    "Figure1_8genes_revised.pdf",
    bbox_inches="tight"
)

plt.close(fig)

print("Revised Figure 1 generated successfully.")
print("Figure1_8genes_revised.png")
print("Figure1_8genes_revised.pdf")
