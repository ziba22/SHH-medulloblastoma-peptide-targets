import pandas as pd
import gzip
import csv
from scipy.stats import mannwhitneyu
from statsmodels.stats.multitest import multipletests

df = pd.read_csv(
    "GSE85217_M_exp_763_MB_SubtypeStudy_TaylorLab.txt",
    sep="\t"
)

samples = [
    c for c in df.columns
    if c.startswith("MB_SubtypeStudy_")
]

with gzip.open("GSE85217_series_matrix.txt.gz", "rt") as f:
    rows = [
        next(csv.reader([line.rstrip("\n")], delimiter="\t"))
        for line in f
        if line.startswith("!Sample_title")
        or line.startswith("!Sample_characteristics_ch1")
    ]

titles = next(
    r[1:] for r in rows
    if r[0] == "!Sample_title"
)

groups = next(
    r[1:] for r in rows
    if r[0] == "!Sample_characteristics_ch1"
    and r[1].startswith("subgroup:")
)

metadata = dict(zip(
    titles,
    [x.replace("subgroup:", "").strip() for x in groups]
))

assert len(titles) == len(groups) == 763
assert set(samples) == set(metadata)

boc = df.loc[
    df["HGNC_symbol_from_ensemblv77"] == "BOC",
    samples
].iloc[0].astype(float)

shh = boc[
    [s for s in samples if metadata[s] == "SHH"]
]

results = []

for group in ["WNT", "Group3", "Group4"]:
    other = boc[
        [s for s in samples if metadata[s] == group]
    ]

    p = mannwhitneyu(
        shh, other, alternative="two-sided"
    ).pvalue

    results.append({
        "Comparison": f"SHH vs {group}",
        "SHH_median": shh.median(),
        "Other_median": other.median(),
        "Median_difference": shh.median() - other.median(),
        "P": p
    })

out = pd.DataFrame(results)

out["FDR"] = multipletests(
    out["P"], method="fdr_bh"
)[1]

print(out.to_string(index=False))

out.to_csv("BOC_pairwise_results.csv", index=False)
