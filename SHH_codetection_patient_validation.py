import numpy as np
import pandas as pd

pairs = [
    ("ITGAV", "NRP1"),
    ("ITGAV", "ITGB5"),
    ("ITGA5", "ITGB1"),
    ("ITGAV", "ITGB3")
]

genes = sorted({g for pair in pairs for g in pair})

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

assert len(df) == 7476
assert df["UPN"].nunique() == 9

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
            assert len(counts) == len(header) - 1
            df[gene] = counts[indices] > 0
            found.add(gene)

assert found == set(genes)

rows = []

for g1, g2 in pairs:
    pair = f"{g1}+{g2}"

    df["Both"] = df[g1] & df[g2]

    for (upn, celltype), group in df.groupby(
        ["UPN", "coarse_cell_type"]
    ):
        rows.append({
            "GenePair": pair,
            "UPN": upn,
            "CellType": celltype,
            "Cells": len(group),
            "Positive": int(group["Both"].sum()),
            "CoDetectionPct": 100 * group["Both"].mean()
        })

out = pd.DataFrame(rows)

out.to_csv(
    "SHH_4pairs_patient_codetection.csv",
    index=False
)

print("\nPATIENT-LEVEL DIRECTION CHECK")

for g1, g2 in pairs:
    pair = f"{g1}+{g2}"

    wide = out[out["GenePair"] == pair].pivot(
        index="UPN",
        columns="CellType",
        values="CoDetectionPct"
    ).dropna()

    assert len(wide) == 9

    diff = (
        wide["macrophage_monocytes"] -
        wide["malignant"]
    )

    print("\n", pair)
    print("Myeloid higher:", int((diff > 0).sum()), "/ 9")
    print("Malignant higher:", int((diff < 0).sum()), "/ 9")
    print("Equal:", int((diff == 0).sum()), "/ 9")
    print("Median paired difference:", round(diff.median(), 3))

print("\nSaved: SHH_4pairs_patient_codetection.csv")
