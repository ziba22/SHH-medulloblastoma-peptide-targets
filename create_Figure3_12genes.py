import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.colors import Normalize

df = pd.read_csv("Figure3_SHH_12genes_data.csv")

genes = [
    "NRP1", "LRP1", "TFRC", "ITGA5",
    "ITGB1", "ITGAV", "ITGB3", "ITGB5",
    "FABP3", "SSTR2", "CD24", "BOC"
]

states = [
    "SHH-A1", "SHH-A2", "SHH-B1",
    "SHH-B2", "SHH-C1", "SHH-C2"
]

assert len(df) == 72
assert set(df["Gene"]) == set(genes)
assert set(df["Subpopulation"]) == set(states)
assert not df.duplicated(
    ["Gene", "Subpopulation"]
).any()
assert df[
    ["PercentDetected", "MeanPositiveExpr"]
].notna().all().all()

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 10,
    "pdf.fonttype": 42,
    "ps.fonttype": 42
})

fig, ax = plt.subplots(figsize=(15, 6.5))

norm = Normalize(
    vmin=0,
    vmax=max(2.0, df["MeanPositiveExpr"].max())
)

cmap = plt.get_cmap("viridis")
size_scale = 6.0

for _, r in df.iterrows():
    x = genes.index(r["Gene"])
    y = states.index(r["Subpopulation"])

    ax.scatter(
        x,
        y,
        s=r["PercentDetected"] * size_scale,
        color=cmap(norm(r["MeanPositiveExpr"])),
        edgecolors="none",
        alpha=0.95
    )

ax.set_xticks(range(len(genes)))
ax.set_xticklabels(genes, fontsize=10)

ax.set_yticks(range(len(states)))
ax.set_yticklabels(states, fontsize=10)

ax.set_xlim(-0.6, len(genes)-0.4)
ax.set_ylim(-0.5, len(states)-0.5)
ax.invert_yaxis()

ax.set_xlabel("Candidate and exploratory genes")
ax.set_ylabel("SHH malignant-cell subpopulations")

ax.grid(
    color="#E6EBF0",
    linewidth=0.8
)
ax.set_axisbelow(True)

ax.spines["top"].set_visible(False)
ax.spines["right"].set_visible(False)

# Dot-size legend
sizes = [5, 20, 40, 60, 80, 100]

handles = [
    ax.scatter(
        [], [],
        s=s * size_scale,
        color="#8191A5",
        edgecolors="none"
    )
    for s in sizes
]

ax.legend(
    handles,
    [f"{s}%" for s in sizes],
    title="Detected cells",
    loc="upper left",
    bbox_to_anchor=(1.01, 1.0),
    frameon=False,
    labelspacing=1.1
)

# Expression colorbar
sm = plt.cm.ScalarMappable(
    cmap=cmap,
    norm=norm
)
sm.set_array([])

cbar = fig.colorbar(
    sm,
    ax=ax,
    fraction=0.025,
    pad=0.19,
    shrink=0.65
)

cbar.set_label(
    "Mean log-normalized expression\nin detected cells"
)

fig.subplots_adjust(
    left=0.10,
    right=0.83,
    top=0.95,
    bottom=0.14
)

fig.savefig(
    "Figure3_SHH_12genes_revised.png",
    dpi=400,
    bbox_inches="tight"
)

fig.savefig(
    "Figure3_SHH_12genes_revised.pdf",
    bbox_inches="tight"
)

plt.close(fig)

print("Figure 3 generated successfully.")
print("Figure3_SHH_12genes_revised.png")
print("Figure3_SHH_12genes_revised.pdf")
