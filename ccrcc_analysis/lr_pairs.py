"""External ligand-receptor pairs (the honest Z): tumor-side ligand -> myeloid-side receptor.

Curated from established tumor-associated-macrophage / myeloid-recruitment biology
(CellPhoneDB / CellChat / Ramilowski 2015 consensus pairs), restricted to directional
tumor->myeloid signaling relevant to ccRCC. This is external knowledge NOT recoverable from
the expression matrix of a single compartment, which is why an intercellular claim built on it
is not bounded by the single-cell data-processing inequality argument.

Each entry: (ligand_gene, [receptor_gene(s) on myeloid cells]).
"""
LR_PAIRS = [
    ("SPP1",   ["CD44", "ITGAV", "ITGB1"]),   # osteopontin -> TAM (dominant in ccRCC)
    ("CSF1",   ["CSF1R"]),                      # macrophage survival/recruitment
    ("IL34",   ["CSF1R"]),
    ("CCL2",   ["CCR2"]),                       # monocyte recruitment
    ("CXCL12", ["CXCR4"]),
    ("VEGFA",  ["FLT1", "NRP1"]),               # tumor VEGF -> myeloid FLT1/NRP1
    ("CD47",   ["SIRPA"]),                       # "don't eat me"
    ("GAS6",   ["MERTK", "AXL"]),               # efferocytosis / M2 polarization
    ("PROS1",  ["AXL", "MERTK"]),
    ("ANXA1",  ["FPR1", "FPR3"]),               # FPR3 = a recurrent silent-shifter here
    ("CXCL16", ["CXCR6"]),
    ("CCL5",   ["CCR1", "CCR5"]),
    ("MIF",    ["CD74", "CD44"]),
    ("LGALS9", ["HAVCR2"]),                      # galectin-9 -> TIM-3
    ("TGFB1",  ["TGFBR1", "TGFBR2"]),
    ("ICAM1",  ["ITGAL", "ITGAM"]),
    ("CXCL10", ["CXCR3"]),
]

LIGANDS = [lg for lg, _ in LR_PAIRS]
RECEPTORS = sorted({r for _, rs in LR_PAIRS for r in rs})
LR_GENES = sorted(set(LIGANDS) | set(RECEPTORS))
