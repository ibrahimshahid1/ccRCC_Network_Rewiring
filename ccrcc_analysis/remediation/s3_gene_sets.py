"""S3: build every hypoxia and angiogenesis gene set from its retrieved source, with no list typed by hand.

Each set is parsed from a file under data/external/ whose URL and hash are in the RECEIPT.csv beside it, or read from
modules.py when the set is the repository's own. For the HIF isoform sets the sources are sentences, so each entry holds the
exact phrase, which must occur in the retrieved text, and the gene symbol the phrase names.
    .venv/bin/python -I ccrcc_analysis/remediation/s3_gene_sets.py
"""
from __future__ import annotations

import csv
import html
import json
import re
import sys
import xml.etree.ElementTree as ET
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import REPO, outdir, sha256  # noqa: E402
import modules as mod  # noqa: E402

EXT = REPO / "data" / "external"
TEXTS = EXT / "primary_texts_2026-11-05"
CARDS = EXT / "msigdb_cards_2026-11-05"
HALLMARK = EXT / "enrichr_hallmark_2026-11-05" / "MSigDB_Hallmark_2020.txt"
OUT = outdir("hypoxia")
PT_ALL = sorted(mod.PT_IDENTITY)  # the 10-gene score plus FBP1
FAO = sorted(mod.FATTY_ACID_OXIDATION)


def article_text(name):
    root = ET.parse(TEXTS / name).getroot()
    return " ".join("".join(root.itertext()).split())


def receipt_row(directory, name):
    with open(directory / "RECEIPT.csv", newline="", encoding="utf-8") as handle:
        for row in csv.DictReader(handle):
            if row["file"] == name:
                return row
    raise KeyError(name)


def parse_hallmark(term="Hypoxia"):
    for line in HALLMARK.read_text(encoding="utf-8").splitlines():
        parts = line.split("\t")
        if parts[0] == term:
            return sorted({g.split(",")[0] for g in parts[2:] if g})
    raise KeyError(term)


def parse_card(name):
    """Symbols from the hidden member table of a public MSigDB gene set card, read as text."""
    source = (CARDS / f"{name}.html").read_text(encoding="utf-8", errors="ignore")
    start = source.index('id="geneListing"')
    end = source.index("</table>", start)
    block = source[start:end]
    declared = re.search(r"(\d+) source identifiers mapped to (\d+) genes", source)
    rows = re.findall(r"<tr[^>]*>(.*?)</tr>", block, re.S)
    genes = []
    for row in rows[1:]:
        cells = [html.unescape(re.sub(r"<[^>]+>", " ", c)).strip() for c in re.findall(r"<td[^>]*>(.*?)</td>", row, re.S)]
        # Columns are source id, NCBI gene id, gene symbol, description.
        if len(cells) >= 3 and cells[2] and re.fullmatch(r"[A-Z0-9][A-Za-z0-9\-\.]*", cells[2].split()[0]):
            genes.append(cells[2].split()[0])
    return sorted(set(genes)), int(declared.group(1)), int(declared.group(2)), [h for h in re.findall(r"<th[^>]*>(.*?)</th>", block, re.S)][:6]


def table_rows(xml_name, title):
    root = ET.parse(TEXTS / xml_name).getroot()
    for wrap in root.iter("table-wrap"):
        if title in " ".join("".join(wrap.itertext()).split()):
            return [[" ".join("".join(cell.itertext()).split()) for cell in row] for row in wrap.iter("tr")]
    raise KeyError(title)


def parse_buffa_table2():
    rows = table_rows("buffa2010_PMC2816644.xml", "Top-ranked genes of the common hypoxia metagene")
    return [r[0] for r in rows if r and re.fullmatch(r"[A-Z0-9]+", r[0])]


def parse_ragnum():
    rows = table_rows("ragnum2015_PMC4453458.xml", "Pimonidazole gene signature")
    blocks, current = {}, None
    for row in rows:
        if len(row) == 1 or (row and row[0].lower().endswith(("sets", "setd", "setsd")) and "gene" in row[0].lower()):
            current = row[0]
            blocks[current] = []
        elif current and len(row) >= 2 and re.fullmatch(r"\d+", row[0]):
            blocks[current].append(re.sub(r"(PKM)e$", r"\1", row[1]))
    return blocks


# Exact sentences retrieved from the primary sources. Each phrase is asserted to occur in the retrieved text.
ISOFORM_EVIDENCE = [
    dict(source="raval2005_PMC1157001.xml", phrase="the protumorigenic genes encoding cyclin D1, transforming growth factor alpha, and vascular endothelial growth factor respond specifically to HIF-2", genes=["CCND1", "TGFA", "VEGFA"], direction="HIF-2 preferential", system="VHL-defective RCC cell lines"),
    dict(source="raval2005_PMC1157001.xml", phrase="the proapoptotic gene encoding BNip3 responds positively to HIF-1", genes=["BNIP3"], direction="HIF-1 preferential", system="VHL-defective RCC cell lines"),
    dict(source="gordan2008_PMC2621440.xml", phrase="a HIF-1α specific target gene (PGK)", genes=["PGK1"], direction="HIF-1 preferential", system="used as a knockdown control in cell lines, citing Hu 2003"),
    dict(source="gordan2008_PMC2621440.xml", phrase="a HIF-2α specific target gene (Oct-4)", genes=["POU5F1"], direction="HIF-2 preferential", system="used as a knockdown control in cell lines, citing Covello 2006"),
    dict(source="gordan2008_PMC2621440.xml", phrase="expression of c-Myc-activated targets Cyclin D2 and E2F1 was 2–3 fold higher in H2 tumors", genes=["CCND2", "E2F1"], direction="higher in H2 tumors (HIF-2 alpha protein only)", system="primary ccRCC, QRT-PCR, groups defined by IHC"),
    dict(source="gordan2008_PMC2621440.xml", phrase="c-Myc-repressed targets p21 and p27 were decreased in H2 tumors", genes=["CDKN1A", "CDKN1B"], direction="lower in H2 tumors (HIF-2 alpha protein only)", system="primary ccRCC, QRT-PCR, groups defined by IHC"),
    dict(source="hu2003_PMC309606.xml", phrase="stimulates glycolytic gene expression in both types of cells", genes=[], direction="HIF-1 preferential; the abstract names a category, no gene", system="engineered HEK293 and other cell lines"),
    dict(source="gordan2007_PMC3145406.xml", phrase="transcriptional effects on both activated and repressed target genes", genes=[], direction="HIF-2 enhances c-Myc activity; the retrievable record names no gene", system="abstract only; the retrievable XML has no body"),
]


def main():
    records = {}

    def add(key, genes, source, derived_in, note, url="", digest=""):
        records[key] = dict(genes=sorted(set(genes)), source=source, derived_in=derived_in, note=note, url=url, sha256=digest)

    add("hif_target", mod.HIF_TARGET, "repository modules.py", "curated in this repository, not from a named publication", "Contains CA9, VEGFA and EGLN3, which VHL loss raises without low oxygen")
    add("vegf_ligand_hypoxia", mod.VEGF_LIGAND_HYPOXIA, "repository modules.py", "curated in this repository, not from a named publication", "Shares genes with hif_target")
    row = receipt_row(HALLMARK.parent, HALLMARK.name)
    add("hallmark_hypoxia", parse_hallmark(), "MSigDB Hallmark 2020 through the Enrichr library", "mixed cell types and tissues, not kidney-specific", "Hallmark gene sets summarize founder sets across contexts", row["source_url"], row["sha256"])
    # Buffa.
    genes, sources, mapped, header = parse_card("BUFFA_HYPOXIA_METAGENE")
    row = receipt_row(CARDS, "BUFFA_HYPOXIA_METAGENE.html")
    top = parse_buffa_table2()
    missing_top = sorted(set(top) - set(genes))
    if len(genes) != mapped:
        raise ValueError(f"Buffa parse {len(genes)} != declared {mapped}")
    if len(missing_top) > 1:  # one source identifier on the card did not map to a gene
        raise ValueError(f"Card parse disagrees with Table 2 of the paper: {missing_top}")
    # The paper states 51 genes. The card maps 51 identifiers to 50 genes and omits one Table 2 gene, so the union restores 51.
    add("buffa_metagene", list(genes) + list(missing_top), "MSigDB card BUFFA_HYPOXIA_METAGENE (Table S5 of Buffa 2010) plus Table 2 of the paper", "head and neck and breast cancer", f"Card states {sources} source identifiers mapped to {mapped} genes; Table 2 of the paper lists {len(top)} top genes, of which {missing_top} is not on the card and was added, giving the 51 genes the paper states", row["source_url"], row["sha256"])
    # Winter. The card named METAGENE is the literature seed list; the derived genes are in WINTER_HYPOXIA_UP.
    genes, sources, mapped, _ = parse_card("WINTER_HYPOXIA_UP")
    row = receipt_row(CARDS, "WINTER_HYPOXIA_UP.html")
    add("winter_up", genes, "MSigDB card WINTER_HYPOXIA_UP, Table 2S of Winter 2007", "head and neck cancer", f"Genes clustering around known hypoxia genes. Card states {sources} source identifiers mapped to {mapped} genes; {len(genes)} parsed. WINTER_HYPOXIA_METAGENE on MSigDB is the literature seed list (Table 1S), so it is not used as the metagene", row["source_url"], row["sha256"])
    if len(genes) != mapped:
        raise ValueError(f"Winter parse {len(genes)} != declared {mapped}")
    seed, sources_seed, mapped_seed, _ = parse_card("WINTER_HYPOXIA_METAGENE")
    # Ragnum.
    blocks = parse_ragnum()
    row = receipt_row(TEXTS, "ragnum2015_PMC4453458.xml")
    all_ragnum = [g for v in blocks.values() for g in v]
    add("ragnum32", all_ragnum, "Table 2 of Ragnum 2015", "prostate cancer, pimonidazole immunoscore", f"Blocks: { {k: len(v) for k, v in blocks.items()} }. Most genes are proliferation genes, so this is not a pure hypoxia set", row["source_url"], row["sha256"])
    hypoxia_block = next(v for k, v in blocks.items() if k.lower().startswith("hypoxia"))
    add("ragnum_hypoxia_block", hypoxia_block, "Hypoxia block of Table 2 of Ragnum 2015", "prostate cancer", "Descriptive only; not in a test family", row["source_url"], row["sha256"])
    # IMmotion150 angiogenesis, checked against the retrieved Methods sentence.
    text = article_text("mcdermott2018_PMC6721896.xml")
    match = re.search(r"Angio\d*: ([A-Z0-9, and]+);", text)
    named = [g.strip() for g in re.split(r",| and ", match.group(1)) if g.strip()]
    row = receipt_row(TEXTS, "mcdermott2018_PMC6721896.xml")
    if set(named) != set(mod.IMMOTION_ANGIO):
        raise ValueError(f"IMmotion150 list differs from the repository: {named}")
    add("immotion_angio", named, "Methods of McDermott 2018 (IMmotion150)", "metastatic RCC trial specimens", "Matches the repository list exactly", row["source_url"], row["sha256"])
    # HIF isoform evidence.
    evidence = []
    for item in ISOFORM_EVIDENCE:
        text = article_text(item["source"])
        found = item["phrase"] in text
        row = receipt_row(TEXTS, item["source"])
        evidence.append(dict(item, found_in_retrieved_text=found, url=row["source_url"], sha256=row["sha256"]))
        if not found:
            raise ValueError(f"Phrase not in {item['source']}: {item['phrase']}")
    hif1 = sorted({g for e in evidence if e["direction"] == "HIF-1 preferential" for g in e["genes"]})
    hif2 = sorted({g for e in evidence if e["direction"] == "HIF-2 preferential" for g in e["genes"]})
    add("hif1_pref", hif1, "Raval 2005 abstract and Gordan 2008 text", "cell lines", "Names only what the retrieved text names. Hu 2003 and Gordan 2008 also state that glycolytic genes are HIF-1 specific but name no list in the retrieved text")
    add("hif2_pref", hif2, "Raval 2005 abstract and Gordan 2008 text", "cell lines", "VEGFA is called HIF-2 specific by Raval 2005 in RCC lines and a shared target by Gordan 2008, so the sources disagree on it")
    add("gordan_h2_up", ["CCND2", "E2F1"], "Gordan 2008", "primary ccRCC by QRT-PCR", "Higher in tumors with HIF-2 alpha protein only")
    add("gordan_h2_down", ["CDKN1A", "CDKN1B"], "Gordan 2008", "primary ccRCC by QRT-PCR", "Lower in tumors with HIF-2 alpha protein only")
    add("glycolysis", mod.GLYCOLYSIS, "repository modules.py", "curated in this repository", "Calibration only; Hu 2003 states glycolytic expression is HIF-1 preferential but names no list")
    add("angiogenesis", mod.ANGIOGENESIS, "repository modules.py", "curated in this repository", "Calibration only")
    add("hypoxia_glycolysis", mod.HYPOXIA_GLYCOLYSIS, "repository modules.py", "curated in this repository", "Calibration only")
    add("endothelial_angio", mod.ENDOTHELIAL_ANGIO, "repository modules.py", "curated in this repository", "Calibration only")
    # SPP1 proxy from the main text of Vuong 2026; Table S5 could not be retrieved.
    text = article_text("vuong2026_PMC13383571.xml")
    for phrase in ("expression of Spp1, Gpnmb, and Arg1", "GPNMB, an immune cell-restricted marker of SPP1 TAMs"):
        if phrase not in text:
            raise ValueError(phrase)
    row = receipt_row(TEXTS, "vuong2026_PMC13383571.xml")
    add("spp1_tam_text_proxy", ["SPP1", "GPNMB"], "Main text of Vuong 2026; Table S5 blocked", "mouse model markers; GPNMB stated as an immune-restricted marker in human imaging", "Not the published signature. Table S5 returned a 1817-byte HTML page and the Europe PMC supplement route a 297-byte XML error", row["source_url"], row["sha256"])

    exclude = set(PT_ALL) | set(FAO)
    output = dict(pt_and_fbp1=PT_ALL, fao=FAO, sets={})
    for key, value in records.items():
        output["sets"][key] = dict(value, genes_after_removal=sorted(set(value["genes"]) - exclude), removed_pt_fao=sorted(set(value["genes"]) & exclude))
    output["isoform_evidence"] = evidence
    output["winter_seed_list_not_used"] = dict(genes=len(seed), source_identifiers=sources_seed, mapped=mapped_seed)
    path = OUT / "gene_sets.json"
    path.write_text(json.dumps(output, indent=1, ensure_ascii=False), encoding="utf-8")
    # Pairwise overlap of the sets, before any expression is read.
    keys = list(records)
    with open(OUT / "gene_set_overlap.csv", "w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(["set_a", "set_b", "size_a", "size_b", "shared", "jaccard", "shared_genes"])
        for i, a in enumerate(keys):
            for b in keys[i + 1:]:
                sa, sb = set(output["sets"][a]["genes_after_removal"]), set(output["sets"][b]["genes_after_removal"])
                shared = sa & sb
                writer.writerow([a, b, len(sa), len(sb), len(shared), round(len(shared) / max(1, len(sa | sb)), 4), " ".join(sorted(shared))])
    print("gene_sets.json", sha256(path))
    for key, value in output["sets"].items():
        print(f"{key:24s} n={len(value['genes']):4d} after_removal={len(value['genes_after_removal']):4d} removed={value['removed_pt_fao']}")
    print("Buffa note:", output["sets"]["buffa_metagene"]["note"])
    print("Ragnum note:", output["sets"]["ragnum32"]["note"])


if __name__ == "__main__":
    main()
