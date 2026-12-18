import numpy as np
import pandas as pd
import cellxgene_census as cc
from scipy import sparse

genes = [
    "NRP1", "LRP1", "TFRC", "ITGA5",
    "ITGB1", "ITGAV", "ITGB3", "ITGB5",
    "FABP3", "SSTR2", "CD24", "BOC"
]

dataset_id = "bab7432a-5cfe-45ea-928c-422d03c45cdd"

donors = [
    "1791",
    "200978",
    "2012220",
    "49819 Maryl_121",
    "49844 Maryl_774"
]

obs_filter = (
    f"dataset_id == '{dataset_id}' "
    f"and donor_id in {repr(donors)} "
    "and disease == 'normal'"
)

with cc.open_soma(census_version="2025-01-30") as census:

    adata = cc.get_anndata(
        census,
        "Homo sapiens",
        obs_value_filter=obs_filter,
        var_value_filter=f"feature_name in {repr(genes)}",
        obs_column_names=[
            "donor_id",
            "cell_type",
            "development_stage"
        ],
        var_column_names=["feature_name"]
    )

print("Healthy cells:", adata.n_obs)
print("Genes retrieved:", adata.var["feature_name"].tolist())

assert adata.n_obs == 26828, "Unexpected cell count"

retrieved = adata.var["feature_name"].tolist()

assert len(retrieved) == len(set(retrieved)), \
    "Duplicate gene features detected"

missing = set(genes) - set(retrieved)

print("Missing genes:", missing)

assert not missing, "Some target genes are unavailable"

# Detection only: nonzero expression
X = adata.X.toarray() if sparse.issparse(adata.X) \
    else np.asarray(adata.X)

donor_values = adata.obs["donor_id"].astype(str).to_numpy()

summary_rows = []
donor_rows = []

for gene in genes:

    j = retrieved.index(gene)
    positive = X[:, j] > 0

    total_positive = int(positive.sum())

    summary_rows.append({
        "Gene": gene,
        "HealthyCells": adata.n_obs,
        "PositiveCells": total_positive,
        "DetectionPct": 100 * total_positive / adata.n_obs
    })

    for donor in donors:

        mask = donor_values == donor
        n = int(mask.sum())
        detected = int(positive[mask].sum())

        donor_rows.append({
            "Gene": gene,
            "Donor": donor,
            "Cells": n,
            "PositiveCells": detected,
            "DetectionPct": 100 * detected / n
        })

summary = pd.DataFrame(summary_rows)
donor_results = pd.DataFrame(donor_rows)

assert len(summary) == 12
assert len(donor_results) == 60

assert donor_results.groupby("Gene")["Cells"].sum().eq(
    26828
).all()

summary.to_csv(
    "SHH_healthy_12genes_summary.csv",
    index=False
)

donor_results.to_csv(
    "SHH_healthy_12genes_donors.csv",
    index=False
)

print("\nHEALTHY CEREBELLUM — 12 GENES")
print(summary.round(3).to_string(index=False))

print("\nSaved:")
print("SHH_healthy_12genes_summary.csv")
print("SHH_healthy_12genes_donors.csv")
