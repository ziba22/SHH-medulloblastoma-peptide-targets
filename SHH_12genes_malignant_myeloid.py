import numpy as np
import pandas as pd
from scipy.stats import wilcoxon
from statsmodels.stats.multitest import multipletests

genes = [
    "LRP1", "TFRC", "ITGA5", "ITGB1",
    "ITGAV", "ITGB3", "ITGB5", "NRP1",
    "FABP3", "SSTR2", "CD24", "BOC"
]

meta = pd.read_csv(
    "GSE155446_human_cell_metadata.csv",
    dtype={"UPN": str}
)

df = meta[
    (meta["subgroup"] == "SHH") &
    (meta["coarse_cell_type"].isin([
        "malignant", "macrophage_monocytes"
    ]))
].drop_duplicates("cell").copy().reset_index(drop=True)

with open("GSE155446_human_raw_counts") as f:
    header = [
        x.strip().strip('"')
        for x in f.readline().rstrip("\r\n").split(",")
    ]

    lookup = {c: i for i, c in enumerate(header[1:])}
    indices = np.array([lookup[c] for c in df["cell"]])

    found = set()

    for line in f:
        gene, _, values = line.partition(",")
        gene = gene.strip().strip('"')

        if gene in genes:
            assert gene not in found
            counts = np.fromstring(values, sep=",")
            df[gene] = (counts[indices] > 0).astype(int)
            found.add(gene)

assert found == set(genes), f"Missing: {set(genes) - found}"

# Patient-level detection
rows = []

for (patient, celltype), group in df.groupby(
    ["UPN", "coarse_cell_type"]
):
    for gene in genes:
        rows.append({
            "UPN": patient,
            "CellType": celltype,
            "Gene": gene,
            "Cells": len(group),
            "DetectionPct": 100 * group[gene].mean()
        })

patient_df = pd.DataFrame(rows)

patient_df.to_csv(
    "SHH_12genes_malignant_myeloid_patient.csv",
    index=False
)

# Paired Wilcoxon
def compare(data):
    results = []

    for gene in genes:
        subset = data[data["Gene"] == gene]

        wide = subset.pivot(
            index="UPN",
            columns="CellType",
            values="DetectionPct"
        ).dropna()

        diff = (
            wide["malignant"] -
            wide["macrophage_monocytes"]
        )

        if len(diff) < 2 or np.all(diff == 0):
            p = 1.0
        else:
            p = wilcoxon(
                diff,
                alternative="two-sided",
                zero_method="wilcox",
                method="auto"
            ).pvalue

        results.append({
            "Gene": gene,
            "Patients": len(wide),
            "MalignantMedianPct": wide["malignant"].median(),
            "MyeloidMedianPct": wide["macrophage_monocytes"].median(),
            "MedianPairedDifference": diff.median(),
            "P_value": p
        })

    out = pd.DataFrame(results)

    out["FDR"] = multipletests(
        out["P_value"],
        method="fdr_bh"
    )[1]

    return out

main = compare(patient_df)

main.to_csv(
    "SHH_12genes_malignant_myeloid_Wilcoxon.csv",
    index=False
)

print("\nMAIN ANALYSIS")
print(main.round(4).to_string(index=False))

# Sensitivity: >=20 cells per type per patient
counts = patient_df[
    patient_df["Gene"] == genes[0]
].pivot(
    index="UPN",
    columns="CellType",
    values="Cells"
).dropna()

eligible = counts[
    (counts["malignant"] >= 20) &
    (counts["macrophage_monocytes"] >= 20)
].index

sensitivity = compare(
    patient_df[patient_df["UPN"].isin(eligible)]
)

sensitivity.to_csv(
    "SHH_12genes_malignant_myeloid_sensitivity.csv",
    index=False
)

print("\nSENSITIVITY ANALYSIS")
print("Eligible patients:", len(eligible))
print(sensitivity.round(4).to_string(index=False))
