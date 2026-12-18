import numpy as np
import pandas as pd
import cellxgene_census as cc
from scipy import sparse

genes = ["GPM6A", "GRIA2", "NTRK3", "NCAM1", "SEMA6A", "CD24"]
malignant = {"GPM6A": 80.6, "GRIA2": 77.5, "NTRK3": 76.2,
             "NCAM1": 73.0, "SEMA6A": 72.0, "CD24": 75.7}

dataset_id = "bab7432a-5cfe-45ea-928c-422d03c45cdd"
donors = ["1791", "200978", "2012220",
          "49819 Maryl_121", "49844 Maryl_774"]

obs_filter = (
    f"dataset_id == '{dataset_id}' "
    f"and donor_id in {repr(donors)} "
    "and disease == 'normal'"
)

with cc.open_soma(census_version="2025-01-30") as census:
    adata = cc.get_anndata(
        census, "Homo sapiens",
        obs_value_filter=obs_filter,
        var_value_filter=f"feature_name in {repr(genes)}",
        obs_column_names=["donor_id", "cell_type"],
        var_column_names=["feature_name"],
    )

print("Healthy cells:", adata.n_obs)
retrieved = adata.var["feature_name"].tolist()
print("Missing:", set(genes) - set(retrieved))

X = adata.X.toarray() if sparse.issparse(adata.X) else np.asarray(adata.X)

rows = []
for gene in genes:
    if gene not in retrieved:
        continue
    pos = X[:, retrieved.index(gene)] > 0
    healthy = 100 * pos.sum() / adata.n_obs
    rows.append({
        "Gene": gene,
        "Malignant_pct": malignant[gene],
        "Healthy_pct": round(healthy, 2),
        "Availability_f": round(healthy / malignant[gene], 3),
    })

out = pd.DataFrame(rows).sort_values("Availability_f")
out.to_csv("healthy_new6.csv", index=False)
print()
print(out.to_string(index=False))
print()
print("f lower is better. CD24 is the current choice.")
