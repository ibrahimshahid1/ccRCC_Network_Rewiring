# Malignant-transformation network architecture (ccRCC, GSE159115)

Co-expression neighbourhood rewiring between normal proximal-tubule cells and malignant ccRCC cells. Technically adjusted (depth / mito / gene-count / translation-program). Neighbourhood = top-25 absolute-correlation partners.

## PT-identity genes
- **LRP2**  (2 kept, 23 lost, 23 gained edges)
  - lost (normal-PT partners dropped): OXPHOS_mito [MT-CO1,MT-ND5]
  - gained (new malignant partners): PT_identity [ACSM2B]; hypoxia_HIF [DDIT4]
- **CDHR5**  (5 kept, 20 lost, 20 gained edges)
  - lost (normal-PT partners dropped): OXPHOS_mito [MT-CO1]
  - gained (new malignant partners): PT_identity [ACSM2A,ACSM2B,CUBN]
- **SLC22A5**  (5 kept, 20 lost, 20 gained edges)
  - lost (normal-PT partners dropped): PT_identity [GLYAT]; hypoxia_HIF [CITED2]
  - gained (new malignant partners): PT_identity [SLC17A3]; OXPHOS_mito [TOMM7]

## HIF/hypoxia genes
- **BNIP3**  (3 kept, 22 lost, 22 gained edges)
  - lost (normal-PT partners dropped): ER_proteostasis [DNAJB4,HSPA5]
  - gained (new malignant partners): hypoxia_HIF [BNIP3L,FAM162A,LDHA,PGK1]; glycolysis [ENO1,LDHA,PGAM1,PGK1]; OXPHOS_mito [VDAC1]; autophagy_survival [BNIP3L]
- **BNIP3L**  (3 kept, 22 lost, 22 gained edges)
  - lost (normal-PT partners dropped): OXPHOS_mito [COX7C,TOMM20]
  - gained (new malignant partners): no curated-program enrichment
- **FAM162A**  (2 kept, 23 lost, 23 gained edges)
  - lost (normal-PT partners dropped): PT_identity [FBP1,GATM,GLYAT]; dedifferentiation_EMT [VIM]
  - gained (new malignant partners): hypoxia_HIF [BNIP3,MIF]; glycolysis [GAPDH,LDHB]; autophagy_survival [BNIP3]
- **CITED2**  (5 kept, 20 lost, 20 gained edges)
  - lost (normal-PT partners dropped): ER_proteostasis [DNAJB1]; dedifferentiation_EMT [VIM]
  - gained (new malignant partners): OXPHOS_mito [MT-CO1,TOMM7]

## glycolysis genes
- **TPI1**  (1 kept, 24 lost, 24 gained edges)
  - lost (normal-PT partners dropped): PT_identity [FBP1,GATM,GLYAT]; glycolysis [LDHB]
  - gained (new malignant partners): hypoxia_HIF [LDHA,PGK1]; glycolysis [ALDOA,ENO1,LDHA,PGAM1,PGK1,PKM]; OXPHOS_mito [CHCHD2]
- **GAPDH**  (0 kept, 25 lost, 25 gained edges)
  - lost (normal-PT partners dropped): PT_identity [MIOX]; glycolysis [LDHB]
  - gained (new malignant partners): hypoxia_HIF [MIF]; glycolysis [ALDOA,ENO1,PGAM1,PKM,TPI1]
- **PGAM1**  (2 kept, 23 lost, 23 gained edges)
  - lost (normal-PT partners dropped): PT_identity [GLYAT,MIOX]; dedifferentiation_EMT [VIM]
  - gained (new malignant partners): hypoxia_HIF [BNIP3,LDHA,PGK1]; glycolysis [ALDOA,ENO1,GAPDH,LDHA,PGK1,TPI1]; autophagy_survival [BNIP3]
- **SLC3A2**  (1 kept, 24 lost, 24 gained edges)
  - lost (normal-PT partners dropped): PT_identity [FBP1]; autophagy_survival [GABARAPL1]; ER_proteostasis [CALR]
  - gained (new malignant partners): ER_proteostasis [DDIT3,HSPA5,XBP1]

## Glycolysis module coordination
glycolysis genes in panel: 10
mean within-module |corr|: normal-PT 0.071  ->  malignant 0.236  (delta +0.164)

## Patient recurrence (7 patients)
### glycolysis module coordination per patient
normal-PT baseline 0.071; malignant per patient: SS_2005=0.305, SS_2006=0.208, SS_2007=0.180, SS_2017=0.117, SS_2022=0.422, SS_2023=0.223, SS_2026=0.196
-> module more coordinated than normal-PT in 7/7 patients

### key focus-gene edges -- recurrence across patients
- LRP2 -- MT-CO3  (lost): recurs in 7/7 patients
- LRP2 -- MT-ND2  (lost): recurs in 7/7 patients
- CDHR5 -- RPS6  (lost): recurs in 7/7 patients
- CDHR5 -- MT-CO3  (lost): recurs in 7/7 patients
- CDHR5 -- MT-CO1  (lost): recurs in 7/7 patients
- SLC22A5 -- CITED2  (lost): recurs in 7/7 patients
- BNIP3 -- CYB5A  (lost): recurs in 7/7 patients
- BNIP3 -- HSPA1A  (lost): recurs in 7/7 patients
- BNIP3L -- MYL12A  (lost): recurs in 7/7 patients
- BNIP3L -- HSPA1A  (lost): recurs in 7/7 patients
- FAM162A -- MALAT1  (lost): recurs in 7/7 patients
- FAM162A -- MT1G  (lost): recurs in 7/7 patients
- FAM162A -- VIM  (lost): recurs in 7/7 patients
- CITED2 -- GPX3  (lost): recurs in 7/7 patients
- TPI1 -- ACAA1  (lost): recurs in 7/7 patients
- TPI1 -- CCL2  (lost): recurs in 7/7 patients
- TPI1 -- MT-ND1  (lost): recurs in 7/7 patients
- GAPDH -- MALAT1  (lost): recurs in 7/7 patients
- GAPDH -- ECHS1  (lost): recurs in 7/7 patients
- PGAM1 -- TNIP1  (lost): recurs in 7/7 patients
- PGAM1 -- VIM  (lost): recurs in 7/7 patients
- SLC3A2 -- GPX3  (lost): recurs in 7/7 patients
- LRP2 -- MT-CO1  (lost): recurs in 6/7 patients
- SLC22A5 -- CCL2  (lost): recurs in 6/7 patients
- SLC22A5 -- GPX3  (lost): recurs in 6/7 patients
- BNIP3L -- MALAT1  (lost): recurs in 6/7 patients
- CITED2 -- MALAT1  (lost): recurs in 6/7 patients
- CITED2 -- GPX4  (lost): recurs in 6/7 patients
- GAPDH -- HSPA1A  (lost): recurs in 6/7 patients
- PGAM1 -- MT1G  (lost): recurs in 6/7 patients
- SLC3A2 -- RPL12  (lost): recurs in 6/7 patients
- SLC3A2 -- APOE  (lost): recurs in 6/7 patients
- BNIP3 -- HINT1  (lost): recurs in 5/7 patients
- LRP2 -- AQP1  (gained): recurs in 4/7 patients
- CDHR5 -- SLC6A13  (gained): recurs in 4/7 patients
- PGAM1 -- CD63  (gained): recurs in 4/7 patients
- SLC3A2 -- HSPD1  (gained): recurs in 4/7 patients
- SLC3A2 -- HSPA8  (gained): recurs in 3/7 patients
- LRP2 -- SLC6A13  (gained): recurs in 2/7 patients
- TPI1 -- CD63  (gained): recurs in 2/7 patients
- TPI1 -- TMSB10  (gained): recurs in 2/7 patients
- GAPDH -- CYB5A  (gained): recurs in 2/7 patients
- GAPDH -- CD63  (gained): recurs in 2/7 patients
- PGAM1 -- LAPTM4A  (gained): recurs in 2/7 patients
- CDHR5 -- ACAA2  (gained): recurs in 1/7 patients
- CDHR5 -- PEBP1  (gained): recurs in 1/7 patients
- SLC22A5 -- NAMPT  (gained): recurs in 1/7 patients
- BNIP3 -- TCEA3  (gained): recurs in 1/7 patients
- BNIP3L -- RPL9  (gained): recurs in 1/7 patients
- FAM162A -- CYB5A  (gained): recurs in 1/7 patients
- FAM162A -- IFI27  (gained): recurs in 1/7 patients
- FAM162A -- RPS10  (gained): recurs in 1/7 patients
- CITED2 -- MT-CO1  (gained): recurs in 1/7 patients
- PGAM1 -- RPL31  (gained): recurs in 1/7 patients
- LRP2 -- IFI27  (gained): recurs in 0/7 patients
- SLC22A5 -- MT-ND2  (gained): recurs in 0/7 patients
- SLC22A5 -- TOMM7  (gained): recurs in 0/7 patients
- BNIP3 -- RPL9  (gained): recurs in 0/7 patients
- BNIP3 -- SNX3  (gained): recurs in 0/7 patients
- BNIP3L -- RPL39  (gained): recurs in 0/7 patients
- BNIP3L -- SEPP1  (gained): recurs in 0/7 patients
- CITED2 -- MT-CO3  (gained): recurs in 0/7 patients
- CITED2 -- NAMPT  (gained): recurs in 0/7 patients
- TPI1 -- CHCHD2  (gained): recurs in 0/7 patients
- GAPDH -- S100A11  (gained): recurs in 0/7 patients
- SLC3A2 -- MT-CYB  (gained): recurs in 0/7 patients

## Gene classification (silent-shifter label NOT forced)
rewired genes: 798 of 800
  - rewired+DE: 656
  - ribosomal/technical-residual: 109
  - rewired+expression-equivalent: 33

## Synthesis -- malignant-transformation network architecture
Read the parts above as one transition: the proximal-tubule identity hub genes shed their normal differentiated-transport neighbourhoods (lost edges) and the malignant cells assemble coordinated hypoxia / glycolysis / stress neighbourhoods (gained edges). The glycolysis-module coordination change and the per-patient recurrence above quantify how consistent that architectural shift is across patients.
