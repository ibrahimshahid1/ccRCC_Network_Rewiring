"""Report 06 figures: (1) novelty matrix heatmap from the report's own Table (section B); (2) search-log summary parsed from 06_novelty_matrix.md appendix."""
import re, sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).parent))
from common_style import *
import numpy as np
from matplotlib.colors import ListedColormap
ROOT = Path(__file__).resolve().parents[2]
cols = ["Previously established\nor reproduction", "New association,\nexisting data", "Methodological\nextension or application",
        "Novel hypothesis,\nneeds validation", "Unsupported\nnovelty claim", "Recognised\nconfounder (rigor)"]
# value 2 = classification given first in the report's row, 1 = also named in the same row
rows = [
 ("1  PT module prognostic in TCGA-KIRC", {0: 2}, "Büttner 2015; Khalil 2026"),
 ("2  PT identity falls with grade and stage", {0: 2}, "Khalil 2026; Wettersten 2015"),
 ("3  PT identity as FAO/oxidative signature", {0: 2}, "Du 2017; Hakimi 2016"),
 ("4  PT-low pole is myeloid/EMT/stromal", {0: 2, 1: 1}, "McDermott 2018; Braun 2021"),
 ("5  PT-high: higher angiogenesis/HIF-target scores", {1: 2}, "Gordan 2008; Motzer 2020"),
 ("6  Four-state classifier, survival by state", {4: 2}, "McDermott 2018; Motzer 2020"),
 ("7  Glycolytic coordination gain (single cell)", {3: 2}, "none found; Skinnider 2019 (method)"),
 ("8  Coordination adds nothing; ceiling theorem", {2: 2}, "de la Fuente 2010; Bruns 2025"),
 ("9  Silent shifter and calibrated rewiring statistic", {2: 2}, "de la Fuente 2010; Tesson 2010"),
 ("10 Tumour-to-macrophage ligand-receptor (n=7)", {4: 2, 3: 1}, "Vuong 2026; Raghubar 2023"),
 ("11 H&E to PT identity (Phikon-v2 + MIL)", {2: 2, 0: 1}, "Hassanpour 2022; Fu 2020"),
 ("12 Image-predicted PT and survival", {0: 2}, "Cheng 2017; Marostica 2021"),
 ("13 Image-predicted PT-FAO coupling r=0.916", {4: 2}, "none retrieved (inference)"),
 ("14 Hypoxia signalling conditional on PT", {3: 2}, "none found; Gordan 2008 nearest"),
 ("15 Benign PT admixture as confound", {5: 2}, "Aran 2015; Rhee 2018"),
]
M = np.zeros((len(rows), len(cols)))
for i, (_, d, _) in enumerate(rows):
    for j, v in d.items(): M[i, j] = v
fig, ax = plt.subplots(figsize=(3.2, 5.6))
cmap = ListedColormap(["#f3f6f9", "#9ec2ee", "#12457f"])
ax.imshow(M, cmap=cmap, vmin=0, vmax=2, aspect="auto")
ax.set_xticks(range(len(cols))); ax.set_xticklabels([c.replace("\n", " ") for c in cols], fontsize=6.6, rotation=90, ha="center", va="bottom")
ax.xaxis.tick_top()
ax.set_yticks([])
ax.set_xticks(np.arange(-.5, len(cols)), minor=True); ax.set_yticks(np.arange(-.5, len(rows)), minor=True)
ax.grid(which="minor", color="white", linewidth=1.6); ax.tick_params(which="both", length=0)
for s_ in ax.spines.values(): s_.set_visible(False)
for i in range(len(rows)):
    for j in range(len(cols)):
        if M[i, j] == 2: ax.text(j, i, "primary", ha="center", va="center", fontsize=5.6, color="white", fontweight="bold")
        elif M[i, j] == 1: ax.text(j, i, "also", ha="center", va="center", fontsize=5.6, color="#12457f")
    ax.text(-0.62, i - 0.14, rows[i][0], ha="right", va="center", fontsize=7.4)
    ax.text(-0.62, i + 0.22, "closest precedent: " + rows[i][2], ha="right", va="center", fontsize=6.4, color=MUTED)
fig.savefig(ROOT / "figures/report_06/novelty_matrix_heatmap.pdf", bbox_inches="tight")

# ---------------- search log
txt = (ROOT / "06_novelty_matrix.md").read_text(encoding="utf-8")
app = txt.split("## Appendix: search log")[1]
pre, post = app.split("**POST-CLAIM")
pat = re.compile(r"^- PubMed E-utilities esearch \| (.*?) \| count (\d+)\s*$", re.M)
q = [(m.group(1), int(m.group(2)), "pre") for m in pat.finditer(pre)] + [(m.group(1), int(m.group(2)), "post") for m in pat.finditer(post)]
G = [
 ("H&E or image to RNA program, nuclear grade", r"H&E|histolog|whole slide|WSI|deep learning|HE2RNA|SEQUOIA|tRNAsformer|Hierarchical image|Kather|Tabibu|Marostica|Acosta|Phikon|foundation model|UNI |Virchow|Prov-GigaPath|CONCH|Integrating spatial|Computational pathology|Estimating clear cell|Pan-cancer image|Fu pan|leakage|pretraining"),
 ("Hypoxia, HIF, pseudohypoxia, VHL", r"hypoxi|HIF|VHL|pimonidazole|belzutifan|Buffa|Ragnum|14q|EPAS1|CA9|Von Hippel"),
 ("Co-expression, coordination, TOST, networks", r"co-?expression|coexpress|TOST|differential network|DiffCoEx|single-cell co|Skinnider|WGCNA|confounds"),
 ("Benign admixture, purity, deconvolution", r"purity|contamination|admixture|deconvolution|ESTIMATE|ABSOLUTE"),
 ("Macrophage, myeloid, ligand-receptor, signatures", r"macrophage|TREM2|SPP1|myeloid|IMmotion|ligand|Angiogenesis gene"),
 ("PT identity, differentiation, metabolism, subtypes", r".*"),
]
def grp(s):
    for name, rx in G:
        if re.search(rx, s, re.I): return name
post_idx = [i for i, x in enumerate(q) if x[2] == "post"]
meta = set(post_idx[-5:])  # the report states that the last five post-claim items are metadata lookups
gl = [(grp(s), s, c, ("meta" if i in meta else w)) for i, (s, c, w) in enumerate(q)]
names = [g[0] for g in G]
zero = [sum(1 for g, s, c, w in gl if g == n and c == 0) for n in names]
some = [sum(1 for g, s, c, w in gl if g == n and c > 0) for n in names]
print("queries:", len(q), "zero:", sum(zero), "nonzero:", sum(some), "post-claim:", sum(1 for x in q if x[2] == "post"))
fig, ax = plt.subplots(figsize=(6.4, 2.6))
y = np.arange(len(names))[::-1]
ax.barh(y, zero, color="#6250d6", height=0.6, label="zero hits (low sensitivity, see text)", edgecolor="white")
ax.barh(y, some, left=zero, color="#2a78d6", height=0.6, label="at least one hit", edgecolor="white")
for yi, z, s in zip(y, zero, some): ax.text(z + s + 0.3, yi, f"{z + s}", va="center", fontsize=7.5)
ax.set_yticks(y); ax.set_yticklabels(names, fontsize=7.5); ax.set_xlabel("PubMed esearch queries logged")
ax.legend(frameon=False, fontsize=7, loc="lower right")
ax.set_xlim(0, max(a + b for a, b in zip(zero, some)) + 3)
fig.savefig(ROOT / "figures/report_06/search_log_summary.pdf", bbox_inches="tight")

# ---------------- LaTeX longtable of the full log, grouped by topic of the query text
def tex(s): 
    return (s.replace("\\", r"\textbackslash{}").replace("&", r"\&").replace("%", r"\%").replace("#", r"\#").replace("_", r"\_")
            .replace("α", r"$\alpha$").replace("\u2019", "'"))
out = []
out.append("\\begin{longtable}{@{}r >{\\raggedright\\arraybackslash}p{4.0in} r l@{}}\n\\caption{\\textbf{Full search log, grouped by topic.} Each row is one logged PubMed E-utilities esearch (99 queries, 2026-11-05). ``Hits'' is the count returned. Source: \\code{research_review/06_novelty_matrix.md} appendix.}\\label{tab:searchlog}\\\\\n\\toprule\n\\# & Query (PubMed E-utilities esearch) & Hits & Run \\\\\n\\midrule\n\\endfirsthead\n\\toprule\n\\# & Query & Hits & Run \\\\\n\\midrule\n\\endhead\n\\bottomrule\n\\endfoot\n")
n = 0
for name in names:
    out.append(f"\\multicolumn{{4}}{{@{{}}l}}{{\\textsf{{\\textbf{{{tex(name)}}}}}}} \\\\\n")
    for g, s, c, w in gl:
        if g != name: continue
        n += 1
        out.append(f"{n} & {tex(s)} & {c:,} & { {'post': 'after claims', 'pre': 'before claims', 'meta': 'metadata lookup'}[w] } \\\\\n".replace(",", "\\,"))
out.append("\\end{longtable}\n")
(ROOT / "figures/report_06/search_log_table.tex").write_text("".join(out), encoding="utf-8")
