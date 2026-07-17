# Patient-level single-cell network inference (ccRCC, GSE159115)

Units: 7 malignant patients (SS_2005, SS_2006, SS_2007, SS_2017, SS_2022, SS_2023, SS_2026); 3 normal-PT donors (SS_2014, SS_2017, SS_2022).
Within-donor paired (both malignant + normal): SS_2017, SS_2022.
Cells are NOT treated as independent units; every test below uses the patient/donor as the experimental unit.

## A. Module coordination (mean within-module |corr|) -- patient level

| module | genes | normal donors (mean) | malignant patients (mean) | k/N malig > max(normal) | MWU p (exact, 1-sided) | effect P(M>N) |
|---|--:|---|---|--:|--:|--:|
| PT_identity | 16 | 0.153 (0.102, 0.111, 0.244) | 0.196 (0.202, 0.223, 0.145, 0.258, 0.244, 0.162, 0.137) | 1/7 | 0.1917 | 0.71 |
| hypoxia_HIF | 10 | 0.057 (0.047, 0.057, 0.067) | 0.084 (0.117, 0.092, 0.059, 0.050, 0.139, 0.068, 0.065) | 4/7 | 0.0917 | 0.81 |
| glycolysis | 10 | 0.082 (0.064, 0.066, 0.116) | 0.236 (0.305, 0.208, 0.180, 0.117, 0.422, 0.223, 0.196) | 7/7 | 0.0083 | 1.00 |
| OXPHOS_mito | 15 | 0.076 (0.054, 0.057, 0.116) | 0.087 (0.074, 0.117, 0.061, 0.058, 0.132, 0.108, 0.058) | 2/7 | 0.1333 | 0.76 |

### Within-donor paired coordination delta (malignant - normal, same donor)
- **PT_identity**: SS_2017: +0.147; SS_2022: -0.000
- **hypoxia_HIF**: SS_2017: -0.007; SS_2022: +0.072
- **glycolysis**: SS_2017: +0.052; SS_2022: +0.305
- **OXPHOS_mito**: SS_2017: +0.001; SS_2022: +0.016

## B. Per-gene rewiring -- patient level vs donor-variability null

- cell-level permutation (pooled, ~4941 cells as units): **798/800** genes 'rewired' (inflated null).
- patient-level (7 malignant vs 3 normal donors per gene, exact MWU, BH<=0.10): **491/800** genes rewired.
- the patient-level fraction is the calibrated estimate; the cell-level fraction is overpowered by pseudo-replication (concern 6).

### Patient-level rewired genes by curated program
- **PT_identity** (12): ACSM2B, ASS1, CDHR5, CUBN, DCXR, FBP1, GATM, GLYAT, LRP2, MIOX, PCK1, SLC17A3
- **hypoxia_HIF** (10): BNIP3, BNIP3L, CITED2, DDIT4, FAM162A, HIGD2A, LDHA, MIF, NDRG1, PGK1
- **glycolysis** (9): ALDOA, ENO1, GAPDH, LDHA, PGAM1, PGK1, PKM, SLC3A2, TPI1
- **OXPHOS_mito** (8): CHCHD2, CYCS, NDUFC1, NDUFC2, TOMM20, TOMM7, VDAC1, VDAC2
- **dedifferentiation_EMT** (1): VIM
