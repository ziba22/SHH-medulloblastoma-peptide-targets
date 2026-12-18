import pandas as pd
import numpy as np
import gzip
import re
from scipy.stats import mannwhitneyu
from statsmodels.stats.multitest import multipletests

genes = [
    "NRP1", "LRP1", "TFRC", "ITGA5",
    "ITGB1", "ITGAV", "ITGB5", "FABP3"
]

matrix = pd.read_csv(
    "GSE85217_M_exp_763_MB_SubtypeStudy_TaylorLab.txt",
    sep="\t",
    low_memory=False
)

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

assert titles is not None
assert subgroups is not None
assert len(titles) == len(subgroups) == 763

meta = pd.DataFrame({
    "Sample": titles,
    "Subgroup": subgroups
})

expected = {
    "SHH": 223,
    "WNT": 70,
    "GROUP3": 144,
    "GROUP4": 326
}

assert meta["Subgroup"].value_counts().to_dict() == expected
assert all(c in matrix.columns for c in titles)

rows = []

for gene in genes:
    subset = matrix[
        matrix["HGNC_symbol_from_ensemblv77"] == gene
    ]

    assert len(subset) == 1, f"{gene}: unexpected probe count"

    expression = pd.to_numeric(
        subset[titles].iloc[0],
        errors="coerce"
    ).to_numpy()

    assert np.isfinite(expression).all()

    shh = expression[
        meta["Subgroup"].to_numpy() == "SHH"
    ]

    for group in ["WNT", "GROUP3", "GROUP4"]:
        other = expression[
            meta["Subgroup"].to_numpy() == group
        ]

        p = mannwhitneyu(
            shh,
            other,
            alternative="two-sided"
        ).pvalue

        rows.append({
            "Gene": gene,
            "Comparison": "SHH vs " + group,
            "SHH_Median": np.median(shh),
            "Other_Median": np.median(other),
            "Difference": np.median(shh) - np.median(other),
            "P_value": p
        })

result = pd.DataFrame(rows)
assert len(result) == 24

result["FDR"] = multipletests(
    result["P_value"],
    method="fdr_bh"
)[1]

result.to_csv(
    "SHH_8genes_24_pairwise_comparisons.csv",
    index=False
)

print("\nPAIRWISE COMPARISONS (24 TESTS)")
print(result.round(6).to_string(index=False))

print("\nSIGNIFICANT COMPARISONS PER GENE")
print(
    result.assign(Significant=result["FDR"] < 0.05)
    .groupby("Gene")["Significant"]
    .sum()
    .to_string()
)

print("\nSaved: SHH_8genes_24_pairwise_comparisons.csv")
