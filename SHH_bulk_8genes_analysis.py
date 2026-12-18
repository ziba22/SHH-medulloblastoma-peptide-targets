import pandas as pd
import numpy as np
import gzip
import re
from scipy.stats import mannwhitneyu
from statsmodels.stats.multitest import multipletests

genes = [
    "LRP1", "TFRC", "ITGA5", "ITGB1",
    "ITGAV", "ITGB5", "NRP1", "FABP3"
]

expression_file = "GSE85217_M_exp_763_MB_SubtypeStudy_TaylorLab.txt"
metadata_file = "GSE85217_series_matrix.txt.gz"

# Read subgroup labels and sample titles
titles = None
subgroups = None

with gzip.open(metadata_file, "rt") as f:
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

            if any(
                re.search(
                    r"\b(SHH|WNT|Group\s*3|Group\s*4)\b",
                    x, re.I
                )
                for x in values
            ):
                if sum("SHH" in x.upper() for x in values) == 223:
                    subgroups = [
                        re.search(r"\b(SHH|WNT|Group\s*3|Group\s*4)\b", x, re.I)
                        for x in values
                    ]
                    subgroups = [
                        m.group(1).upper().replace(" ", "")
                        if m else "UNKNOWN"
                        for m in subgroups
                    ]

assert titles is not None, "Sample titles not found"
assert subgroups is not None, "Subgroup labels not found"

meta = pd.DataFrame({
    "Sample": titles,
    "Subgroup": subgroups
})

assert (meta["Subgroup"] == "SHH").sum() == 223
assert len(meta) == 763

# Read gene expression
df = pd.read_csv(expression_file, sep="\t", low_memory=False)

gene_col = "HGNC_symbol_from_ensemblv77"

results = []

for gene in genes:
    subset = df[df[gene_col] == gene]

    assert len(subset) == 1, (
        f"{gene}: expected one probe, found {len(subset)}"
    )

    values = pd.to_numeric(
        subset[meta["Sample"].tolist()].iloc[0],
        errors="coerce"
    ).to_numpy()

    shh = values[meta["Subgroup"].to_numpy() == "SHH"]
    other = values[meta["Subgroup"].to_numpy() != "SHH"]

    assert len(shh) == 223
    assert len(other) == 540
    assert np.isfinite(values).all()

    p = mannwhitneyu(
        shh, other, alternative="two-sided"
    ).pvalue

    results.append({
        "Gene": gene,
        "SHH_Median": np.median(shh),
        "Other_Median": np.median(other),
        "Difference": np.median(shh) - np.median(other),
        "P_value": p
    })

out = pd.DataFrame(results)

out["FDR"] = multipletests(
    out["P_value"], method="fdr_bh"
)[1]

print("\nBULK ANALYSIS: EIGHT GENES")
print(out.to_string(index=False))

out.to_csv(
    "SHH_vs_Other_8genes_final.csv",
    index=False
)

print("\nSaved: SHH_vs_Other_8genes_final.csv")
