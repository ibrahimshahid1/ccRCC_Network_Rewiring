# PT two-axis therapeutic-state classifier (TCGA KIRC)

n=529, events=173. PT = PT_identity_no_FBP1.

## Amplitude control (does the discriminating structure survive?)
- PT vs global tumor-metabolic amplitude: r=+0.51 (differentiated tumors express more metabolic genes — the confound).
- A single amplitude factor can only induce SAME-sign couplings; PT's OPPOSITE-signed myeloid/EMT arm is therefore amplitude-robust by construction.

| axis | r (adj) | r (adj + amplitude) | sign |
|---|--:|--:|---|
| fatty_acid_oxidation | +0.717 | +0.628 | PT-high |
| hif_target | +0.485 | +0.192 | PT-high |
| vegf_ligand_hypoxia | +0.490 | +0.234 | PT-high |
| glycolysis | +0.411 | -0.043 | PT-high |
| myeloid_inflammation | -0.203 | -0.316 | PT-low |
| emt | -0.217 | -0.376 | PT-low |

## 1. Four-state classifier (counts)
- PThi_VEGFhi: 169
- PTlo_MYELOIDhi: 161
- PTlo_MYELOIDlo: 104
- PThi_VEGFlo: 95

## 2. Survival by state (Cox, ref = PThi_VEGFlo, + age/sex/grade/stage/purity)
- PThi_VEGFhi: HR 0.42 [0.24,0.73] p=0.002
- PTlo_MYELOIDlo: HR 1.05 [0.64,1.73] p=0.84
- PTlo_MYELOIDhi: HR 1.76 [1.16,2.65] p=0.0075

## 3. Mediation: does PT survival attenuate when adding myeloid/EMT?
| model | PT HR [95% CI] | PT p |
|---|---|--:|
| clinical+purity+PT | 0.645 [0.556,0.748] | 6.3e-09 |
|   +myeloid | 0.669 [0.573,0.781] | 3.3e-07 |
|   +EMT | 0.665 [0.571,0.774] | 1.4e-07 |
|   +myeloid+EMT+HIF-ligand | 0.798 [0.651,0.978] | 0.03 |
