from pathlib import Path
import numpy as np
import pandas as pd

base = Path.home() / "Downloads"

# 1. Surfaceome reference
surface = pd.read_excel(
    base / "SURFY_surfaceome.xlsx",
    sheet_name="in silico surfaceome only",
    skiprows=1
)
surface.columns = surface.columns.str.strip()

surface_genes = set(
    surface["UniProt gene"]
    .dropna().astype(str).str.strip().str.upper()
)

# 2. SHH cell metadata
meta = pd.read_csv(
    base / "GSE155446_human_cell_metadata.csv",
    dtype={"UPN": str}
)
shh = meta[meta["subgroup"] == "SHH"].copy()
shh = shh.drop_duplicates("cell")

celltypes = shh["coarse_cell_type"].to_numpy()
patients = shh["UPN"].to_numpy()

malignant = celltypes == "malignant"
myeloid = celltypes == "macrophage_monocytes"
nonmalignant = ~malignant

patient_ids = sorted(set(patients))
mal_indices = [
    np.flatnonzero(malignant & (patients == p))
    for p in patient_ids
]
my_indices = [
    np.flatnonzero(myeloid & (patients == p))
    for p in patient_ids
]

# 3. Stream raw counts (no full matrix in memory)
raw = base / "GSE155446_human_raw_counts"
results = []

with open(raw, "r") as f:
    header = f.readline().rstrip("\r\n").split(",")
    column_names = [x.strip().strip('"') for x in header[1:]]
    lookup = {name: i for i, name in enumerate(column_names)}

    cells = shh["cell"].astype(str).tolist()
    missing = [c for c in cells if c not in lookup]
    if missing:
        raise ValueError(f"Missing cells: {missing[:5]}")

    positions = np.array([lookup[c] for c in cells])

    for line in f:
        gene, sep, values = line.partition(",")
        if not sep:
            continue

        gene = gene.strip().strip('"').upper()
        if gene not in surface_genes:
            continue

        counts = np.fromstring(values, sep=",")
        if len(counts) != len(column_names):
            raise ValueError(f"Invalid count row: {gene}")

        detected = counts[positions] > 0

        m_pct = 100 * detected[malignant].mean()
        my_pct = 100 * detected[myeloid].mean()
        nm_pct = 100 * detected[nonmalignant].mean()

        patient_m = np.array([
            100 * detected[ix].mean() if len(ix) else np.nan
            for ix in mal_indices
        ])
        patient_my = np.array([
            100 * detected[ix].mean() if len(ix) else np.nan
            for ix in my_indices
        ])
        differences = patient_m - patient_my

        results.append({
            "gene": gene,
            "malignant_pct": m_pct,
            "myeloid_pct": my_pct,
            "nonmalignant_pct": nm_pct,
            "malignant_minus_nonmalignant_pp": m_pct-nm_pct,
            "median_patient_malignant_pct": np.nanmedian(patient_m),
            "median_patient_malignant_minus_myeloid_pp":
                np.nanmedian(differences),
            "patients_with_malignant_detection":
                int(np.sum(patient_m > 0)),
            "patients_malignant_higher_than_myeloid":
                int(np.sum(differences > 0))
        })

df = pd.DataFrame(results)

if df.empty:
    raise ValueError("No surfaceome genes matched the raw matrix")

if df["gene"].duplicated().any():
    raise ValueError(
        "Duplicate gene rows detected; aggregation is required"
    )

# 4. Exploratory candidate selection
candidates = df[
    (df["malignant_pct"] >= 10) &
    (df["patients_with_malignant_detection"] >= 7) &
    (df["median_patient_malignant_minus_myeloid_pp"] >= 5)
].sort_values(
    ["median_patient_malignant_minus_myeloid_pp",
     "malignant_pct"],
    ascending=False
)

# 5. Save results
df.to_csv(
    base / "SHH_surfaceome_all_genes.csv", index=False
)
candidates.to_csv(
    base / "SHH_surfaceome_candidates.csv", index=False
)

print("\nSHH CELLS:", len(shh))
print("PATIENTS:", len(patient_ids))
print("SURFY GENES:", len(surface_genes))
print("MATCHED GENES:", len(df))
print("EXPLORATORY CANDIDATES:", len(candidates))

columns = [
    "gene", "malignant_pct", "myeloid_pct",
    "nonmalignant_pct",
    "median_patient_malignant_minus_myeloid_pp",
    "patients_with_malignant_detection"
]

print("\nTOP 20 CANDIDATES")
print(
    candidates[columns].head(20)
    .round(2).to_string(index=False)
)

print("\nKNOWN TARGET GENES")
known = ["TFRC", "LRP1", "NRP1", "FABP3",
         "ITGA5", "ITGB1", "ITGAV", "ITGB3", "ITGB5"]
print(
    df[df["gene"].isin(known)][columns]
    .round(2).to_string(index=False)
)

print("\nSaved two CSV files in Downloads.")
