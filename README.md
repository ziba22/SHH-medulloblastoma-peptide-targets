# SHH-medulloblastoma-peptide-targets
Analysis code for peptide-associated receptor screening in SHH medulloblastoma
# Integrative single-cell and surfaceome analysis of peptide-targeting receptors in SHH medulloblastoma

Analysis code for the manuscript *"Integrative single-cell and surfaceome
analysis identifies candidate receptors for peptide-guided targeting of SHH
medulloblastoma"*.

All data used here are publicly available; no raw data are redistributed in
this repository.

## Data sources

| Dataset | Accession / identifier | Used for |
|---|---|---|
| Bulk medulloblastoma expression (763 samples) | GEO GSE85217 | Subgroup comparisons |
| Single-cell RNA-seq, medulloblastoma | GEO GSE155446 (GSE156053 SuperSeries) | Malignant and non-malignant cell analyses |
| Healthy cerebellum, single-cell | CELLxGENE Census 2025-01-30, dataset bab7432a-5cfe-45ea-928c-422d03c45cdd | Normal-tissue reference |
| In silico surfaceome | SURFY (Bausch-Fluck et al., PNAS 2018) | Unbiased surface-gene screen |

Download the GEO files and place them in a `data/` directory before running the
scripts. The CELLxGENE data are retrieved programmatically by the scripts.

## Scripts

| Script | Output in the manuscript |
|---|---|
| `SHH_bulk_8genes_analysis.py` | Section 3.2, Table 1 |
| `SHH_8genes_pairwise.py` | Section 3.3, Supplementary Table S2 |
| `boc_pairwise.py` | BOC subgroup comparisons |
| `create_Figure1_8genes_revised.py` | Figure 1 |
| `create_Figure2_12genes.py` | Figure 2 |
| `create_Figure3_12genes.py` | Figure 3 |
| `create_Figure4_12genes_final.py` | Figure 4 |
| `SHH_12genes_patient_state_sensitivity.py` | Section 3.5, patient-level sensitivity analysis |
| `SHH_12genes_malignant_myeloid.py` | Section 3.6 |
| `SHH_codetection_patient_validation.py` | Section 3.7, Supplementary Table S3 |
| `SHH_healthy_12genes.py` | Section 3.8, Table 3 |
| `SHH_surfaceome_screen.py` | Section 3.10, Supplementary Table S4 |
| `healthy_new6.py` | Supplementary Table S5 |

## Requirements

Python 3.13 with:

```
pandas
numpy
scipy
statsmodels
matplotlib
openpyxl
cellxgene-census
```

Install with:

```
pip install pandas numpy scipy statsmodels matplotlib openpyxl cellxgene-census
```

## Definitions used throughout

- Transcript detection is defined as a raw count greater than zero.
- Patient-level analyses treat each patient, not each cell, as the unit of
  analysis.
- Multiple-testing correction uses the Benjamini-Hochberg procedure; the
  correction family is stated in each script.

## Citation

If you use this code, please cite the manuscript above.

## License

MIT
