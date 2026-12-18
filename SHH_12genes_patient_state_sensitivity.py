import numpy as np
import pandas as pd

genes = [
    "NRP1", "LRP1", "TFRC", "ITGA5",
    "ITGB1", "ITGAV", "ITGB3", "ITGB5",
    "FABP3", "SSTR2", "CD24", "BOC"
]

states = [
    "SHH-A1", "SHH-A2", "SHH-B1",
    "SHH-B2", "SHH-C1", "SHH-C2"
]

meta = pd.read_csv(
    "GSE155446_human_cell_metadata.csv",
    dtype={"UPN": str}
)

df = meta[
    (meta["subgroup"] == "SHH") &
    (meta["coarse_cell_type"] == "malignant") &
    (meta["tumor_subpopulation"].isin(states))
].drop_duplicates("cell").copy().reset_index(drop=True)

assert len(df) == 6028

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
            assert gene not in found, gene
            counts = np.fromstring(values, sep=",")
            df[gene] = (counts[indices] > 0).astype(int)
            found.add(gene)

assert found == set(genes)

# Compare pooled detection with original Figure 3
original = pd.read_csv(
    "Figure3_SHH_12genes_data.csv"
)

rows = []

for state in states:
    state_df = df[df["tumor_subpopulation"] == state]

    patient_groups = list(state_df.groupby("UPN"))

    for gene in genes:
        pooled = 100 * state_df[gene].mean()

        patient_values = [
            100 * group[gene].mean()
            for _, group in patient_groups
            if len(group) >= 10
        ]

        rows.append({
            "Subpopulation": state,
            "Gene": gene,
            "TotalCells": len(state_df),
            "EligiblePatients": len(patient_values),
            "PooledDetection": pooled,
            "PatientMedian": np.median(patient_values),
            "Difference": pooled - np.median(patient_values)
        })

out = pd.DataFrame(rows)

check = out.merge(
    original,
    on=["Subpopulation", "Gene"],
    validate="one_to_one"
)

max_error = np.max(
    np.abs(
        check["PooledDetection"] -
        check["PercentDetected"]
    )
)

assert max_error < 1e-6, (
    f"Figure 3 mismatch: {max_error}"
)

out.to_csv(
    "SHH_12genes_patient_state_sensitivity.csv",
    index=False
)

print("\nPATIENT REPRESENTATION")
print(
    out.groupby("Subpopulation")["EligiblePatients"]
    .first()
    .to_string()
)

print("\nLARGEST POOLED VS PATIENT-MEDIAN DIFFERENCES")
print(
    out.assign(AbsoluteDifference=out["Difference"].abs())
    .sort_values("AbsoluteDifference", ascending=False)
    .head(15)
    .round(2)
    .to_string(index=False)
)

print("\nMAXIMUM ABSOLUTE DIFFERENCE")
print(round(out["Difference"].abs().max(), 2))

print("\nSaved: SHH_12genes_patient_state_sensitivity.csv")
