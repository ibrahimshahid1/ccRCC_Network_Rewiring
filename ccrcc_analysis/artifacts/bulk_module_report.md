# Single-cell modules tested in TCGA KIRC bulk (step 3)

tumours scored: 533   hypoxia-glycolysis genes used: 23/23   PT-identity genes used: 11/11

## Association with grade and stage
hypoxia_glycolysis:
  grade G1/G2 vs G3/G4: mean -0.035 (high) vs +0.095 (low)  p=2.34e-02  | purity-adjusted p=2.69e-03
  stage I/II vs III/IV: mean -0.047 (high) vs +0.045 (low)  p=1.26e-01  | purity-adjusted p=6.92e-03
pt_identity:
  grade G1/G2 vs G3/G4: mean -0.113 (high) vs +0.165 (low)  p=2.07e-05  | purity-adjusted p=1.45e-05
  stage I/II vs III/IV: mean -0.165 (high) vs +0.108 (low)  p=6.08e-05  | purity-adjusted p=2.00e-05

## Association with driver mutations (mutant vs wild-type)
  VHL (172 mut / 200 wt)  hypoxia_glycolysis: +0.139 vs -0.024  p=1.78e-02
  VHL (172 mut / 200 wt)  pt_identity: +0.164 vs -0.055  p=3.94e-03
  PBRM1 (153 mut / 219 wt)  hypoxia_glycolysis: +0.145 vs -0.014  p=1.91e-02
  PBRM1 (153 mut / 219 wt)  pt_identity: +0.124 vs -0.008  p=7.63e-02
  BAP1 (40 mut / 332 wt)  hypoxia_glycolysis: +0.141 vs +0.041  p=2.79e-01
  BAP1 (40 mut / 332 wt)  pt_identity: +0.049 vs +0.046  p=9.82e-01
  SETD2 (46 mut / 326 wt)  hypoxia_glycolysis: -0.085 vs +0.071  p=1.29e-01
  SETD2 (46 mut / 326 wt)  pt_identity: -0.117 vs +0.069  p=5.22e-02

## Overall survival (Cox, TCGA KIRC)
patients with survival data: 529, events: 173

hypoxia_glycolysis:
  univariate:        HR=0.811 [0.706,0.931]  p=2.99e-03  C=0.553
  + age/sex/grade/stage: HR=0.801 [0.686,0.936]  p=5.21e-03  C=0.745
  + clinical + purity:  HR=0.799 [0.679,0.940]  p=6.68e-03  C=0.745

pt_identity:
  univariate:        HR=0.656 [0.576,0.748]  p=2.57e-10  C=0.650
  + age/sex/grade/stage: HR=0.643 [0.553,0.747]  p=7.51e-09  C=0.758
  + clinical + purity:  HR=0.644 [0.554,0.749]  p=1.02e-08  C=0.759
