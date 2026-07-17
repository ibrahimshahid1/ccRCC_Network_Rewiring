# PT-identity module -- protein/phospho support (CPTAC ccRCC)

CPTAC grade groups: low(G1/G2)=60  high(G3/G4)=50

## Proteome
PT-identity proteins measured: 11/11  (LRP2, CDHR5, SLC22A5, FBP1, GATM, GLYAT, MIOX, CUBN, SLC34A1, ALDOB, PCK1)
module coherence (mean pairwise protein correlation): +0.395
protein PT-identity score: high-grade -0.075 vs low-grade +0.051   p=3.37e-01
  (RNA direction was lower-in-high-grade; protein MATCHES)

per-gene protein abundance, high vs low grade:
  LRP2      down in high grade  p=9.05e-01
  CDHR5     down in high grade  p=7.07e-01
  SLC22A5   up in high grade  p=3.15e-01
  FBP1      down in high grade  p=2.95e-02
  GATM      down in high grade  p=1.74e-01
  GLYAT     down in high grade  p=4.51e-01
  MIOX      down in high grade  p=3.52e-01
  CUBN      down in high grade  p=7.28e-01
  SLC34A1   down in high grade  p=5.35e-01
  ALDOB     down in high grade  p=7.34e-01
  PCK1      down in high grade  p=2.83e-01

## Phosphoproteome
PT-identity phosphosites tested: 75; grade-differential (p<0.05): 2

## Verdict (honest)
Module coherence: SUPPORTED. The PT-identity proteins form a coherent, positively-correlated module at the protein layer (mean pairwise correlation +0.395) -- the module is a real cross-omic program, not an RNA-only co-expression artifact.
Grade association: NOT powered to replicate. The protein-level grade association is non-significant (p=0.34); the direction is consistent with the RNA finding (most genes trend down in high grade, FBP1 significant at p=0.03) but CPTAC (60+50 tumours) is far smaller than TCGA (~530) and underpowered for this test. The phosphoproteome shows nothing, as expected for transporter/metabolic genes.
Overall: the PT-identity module is cross-omically real as a coherent program; its clinical (grade) association is established at RNA scale (TCGA) but not powered to confirm at the protein layer (CPTAC).
