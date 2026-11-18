"""Report 07 figure: kidney rows of Extended Table 6 of the Phikon-v2 paper (arXiv:2409.09173), as transcribed in 07_phikon_pretraining_assessment.md section 1, against the 510 analysed slides."""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).parent))
from common_style import *
import numpy as np
ROOT = Path(__file__).resolve().parents[2]
rows = [  # label, count, group
 ("TCGA-KIRC (FFPE)", 519, "FFPE"), ("TCGA-KIRC (FF)", 1654, "FF"), ("CPTAC-CCRCC", 783, "other"),
 ("TCGA-KIRP (FFPE)", 284, "FFPE"), ("TCGA-KIRP (FF)", 473, "FF"),
 ("TCGA-KICH (FFPE)", 121, "FFPE"), ("TCGA-KICH (FF)", 205, "FF"),
 ("GTEx kidney cortex", 85, "other"), ("GTEx kidney medulla", 4, "other"),
]
N_BAGS = len(list((ROOT.parent / "data/embeddings").glob("*.h5")))  # recounted from the repository
print("h5 bags in data/embeddings:", N_BAGS)
assert N_BAGS == 510
col = {"FFPE": CAT[0], "FF": CAT[1], "other": "#52606d"}
fig, ax = plt.subplots(figsize=(6.4, 3.0))
y = np.arange(len(rows))[::-1]
ax.barh(y, [r[1] for r in rows], color=[col[r[2]] for r in rows], height=0.62)
for yi, r in zip(y, rows): ax.text(r[1] + 25, yi, f"{r[1]:,}", va="center", fontsize=7.5, bbox=dict(fc="white", ec="none", pad=0.6))
ax.axvline(N_BAGS, color="#1f2933", lw=1.2, ls=(0, (4, 2)))
ax.text(N_BAGS + 20, y[0] + 0.62, f"{N_BAGS} analysed TCGA-KIRC slides", fontsize=7.2, va="bottom", ha="left")
ax.set_yticks(y); ax.set_yticklabels([r[0] for r in rows]); ax.set_xlim(0, 1900); ax.set_ylim(-0.6, len(rows) + 0.2)
ax.set_xlabel("Whole-slide images in PANCAN-XL (pretraining corpus)")
from matplotlib.patches import Patch
ax.legend(handles=[Patch(color=col["FFPE"], label="TCGA, FFPE"), Patch(color=col["FF"], label="TCGA, fresh frozen"), Patch(color=col["other"], label="CPTAC or GTEx"),
                   plt.Line2D([], [], color="#1f2933", ls=(0, (4, 2)), label="slides analysed in this repository")],
          frameon=False, fontsize=7, loc="lower right")
fig.savefig(ROOT / "figures/report_07/pancan_xl_kidney_slides.pdf", bbox_inches="tight")
