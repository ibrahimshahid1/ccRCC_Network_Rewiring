"""Report 05 figure: reviewed papers per topic and publication year, counted from 08_verified_references.bib."""
import re, sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).parent))
from common_style import *
import numpy as np
ROOT = Path(__file__).resolve().parents[2]
bib = (ROOT / "08_verified_references.bib").read_text(encoding="utf-8").split("% ===================== UNVERIFIED")[0]
years = {m.group(1): int(m.group(2)) for m in re.finditer(r"@\w+\{([^,]+),.*?\n  year = \{(\d{4})\}", bib, re.S)}
T = {
 "Subtypes and metabolism": "tcga2013ccrcc brannon2010 brooks2014clearcode34 beuselinck2015 ricketts2018 clark2019 mcdermott2018 motzer2020cancercell motzer2020javelin braun2020natmed hakimi2016 wettersten2015 li2014fbp1 du2017cpt1a yoshimura2023hnf4a",
 "Proximal-tubule identity": "young2018 buttner2015 khalil2026tms zhang2021pnas zhang2024snrcc wang2022scatac han2005kim1 vila2004havcr1",
 "Myeloid and microenvironment": "braun2021cancercell krishna2021 bi2021 obradovic2021 li2022cancercell au2021 raghubar2023 vuong2026",
 "H&E to molecular phenotype": "schmauch2020he2rna he2020stnet alsaafin2023 pizurica2024sequoia fu2020 kather2020pancancer diao2021 chen2022hipt chen2024uni lu2024conch vorontsov2024virchow xu2024gigapath filiot2023phikon filiot2024phikonv2 neidlinger2026 marostica2021 cheng2017 tabibu2019 acosta2022 chen2021emt zheng2025 hassanpour2022asco manescu2025",
 "Hypoxia and HIF": "liao2024 raval2005 gordan2007 gordan2008 shen2011 monzon2011 shenoy2020 chen2016hif2 jonasch2021 winter2007 buffa2010 ragnum2015",
 "Co-expression and purity": "rhee2018 aran2015 yoshihara2013 delafuente2010 tesson2010 chowdhury2020 bruns2025 su2024 skinnider2019",
}
T = {k: v.split() for k, v in T.items()}
assigned = [x for v in T.values() for x in v]
assert len(assigned) == len(set(assigned)) == len(years), (len(assigned), len(set(assigned)), len(years), set(years) ^ set(assigned))
print("papers:", len(years), {k: len(v) for k, v in T.items()})
bins = [(2004, 2009), (2010, 2014), (2015, 2019), (2020, 2021), (2022, 2023), (2024, 2026)]
blab = ["2004-09", "2010-14", "2015-19", "2020-21", "2022-23", "2024-26"]
order = sorted(T, key=lambda k: -len(T[k]))
fig, (a, b) = plt.subplots(1, 2, figsize=(6.4, 2.9), gridspec_kw={"width_ratios": [1, 1.25], "wspace": 0.55})
tot = [len(T[k]) for k in order]
y = np.arange(len(order))[::-1]
a.barh(y, tot, color=[CAT[i] for i in range(len(order))], height=0.62)
for yi, t in zip(y, tot): a.text(t + 0.4, yi, str(t), va="center", fontsize=8)
a.set_yticks(y); a.set_yticklabels(order); a.set_xlabel("Papers in bibliography"); a.set_xlim(0, 27)
a.set_title("(a) By topic", loc="left", fontsize=8.5)
bottom = np.zeros(len(bins))
for i, k in enumerate(order):
    c = np.array([sum(1 for x in T[k] if lo <= years[x] <= hi) for lo, hi in bins])
    b.bar(np.arange(len(bins)), c, bottom=bottom, color=CAT[i], width=0.68, label=k, edgecolor="white", linewidth=1.2)
    bottom += c
for xi, t in enumerate(bottom): b.text(xi, t + 0.3, str(int(t)), ha="center", fontsize=8)
b.set_xticks(range(len(bins))); b.set_xticklabels(blab, fontsize=6.5, rotation=35, ha="right"); b.set_ylabel("Papers"); b.set_ylim(0, max(bottom) + 4)
b.set_title("(b) By publication year", loc="left", fontsize=8.5)
fig.savefig(ROOT / "figures/report_05/corpus_by_topic_year.pdf", bbox_inches="tight")
