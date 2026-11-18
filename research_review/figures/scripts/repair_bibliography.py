#!/usr/bin/env python
"""Repair research_review/08_verified_references.bib against NCBI E-utilities.

For every entry with a PMID (field or note), efetch the PubMed XML record, compare
the title with the bib title (case and punctuation normalised) and, where they match,
replace author/journal/year/volume/number/pages/doi/pmid with the record values.
Mismatches are searched by title; if no record is found the entry is reported.
Non-PubMed items (arXiv, medRxiv, meeting abstract) are handled by their own APIs.
Writes the new bib and bib_verification_log.csv. Uses tool=ccrcc_review, no email,
at most 3 requests per second.
"""
import csv, json, re, sys, time, unicodedata, urllib.parse, urllib.request
import xml.etree.ElementTree as ET
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SRC = Path(sys.argv[1]) if len(sys.argv) > 1 else ROOT / "08_verified_references.bib"
OUT = ROOT / "08_verified_references.bib"
LOG = ROOT / "bib_verification_log.csv"
EU = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
TOOL = "ccrcc_review"
_last = [0.0]


def get(url, data=None):
    wait = 0.40 - (time.time() - _last[0])
    if wait > 0:
        time.sleep(wait)
    _last[0] = time.time()
    req = urllib.request.Request(url, data=data, headers={"User-Agent": "ccrcc_review/1.0"})
    for attempt in range(4):
        try:
            with urllib.request.urlopen(req, timeout=60) as r:
                return r.read()
        except Exception as e:  # retry on transient errors
            time.sleep(1.5 * (attempt + 1))
            err = e
    raise err


# ---------------------------------------------------------------- parse bib
text = SRC.read_text(encoding="utf-8")
split_at = text.index("% ===================== UNVERIFIED")
body, tail = text[:split_at], text[split_at:]
header = re.sub(r"% Author fields:[^\n]*\n", "% Author fields: full author lists from the fetched records (see repair note below).\n", body[: body.index("@")])
entries = []
for m in re.finditer(r"@(\w+)\{([^,]+),\n(.*?)\n\}\n", body, re.S):
    typ, key, fb = m.groups()
    fields = {}
    for fm in re.finditer(r"^\s*(\w+)\s*=\s*\{(.*)\},?\s*$", fb, re.M):
        fields[fm.group(1)] = fm.group(2)
    entries.append({"type": typ, "key": key, "f": fields})
print("entries parsed:", len(entries))


def norm(t):
    t = unicodedata.normalize("NFKD", t)
    t = "".join(c for c in t if not unicodedata.combining(c))
    t = t.replace("{", "").replace("}", "").replace("\\", "")
    t = t.replace("α", "alpha").replace("β", "beta").replace("κ", "kappa").replace("γ", "gamma")
    t = t.lower()
    t = re.sub(r"[^a-z0-9]+", " ", t)
    return t.strip()


def titles_match(a, b):
    a, b = norm(a), norm(b)
    return a == b or (min(len(a), len(b)) > 40 and (a.startswith(b) or b.startswith(a)))


def esc(s):
    """Escape for BibTeX/LaTeX: special characters and Greek letters."""
    s = s.replace("&", r"\&").replace("%", r"\%").replace("#", r"\#").replace("_", r"\_")
    for g, r in {"α": r"$\alpha$", "β": r"$\beta$", "γ": r"$\gamma$", "κ": r"$\kappa$",
                 "–": "--", "—": "---", "‘": "'", "’": "'", "“": "``", "”": "''",
                 "−": "-", " ": " ", " ": " ", " ": " ", "≤": r"$\leq$", "≥": r"$\geq$"}.items():
        s = s.replace(g, r)
    return s


# ---------------------------------------------------------------- PubMed
def pm_title(art):
    el = art.find(".//ArticleTitle")
    t = "".join(el.itertext()).strip() if el is not None else ""
    return re.sub(r"\s+", " ", t).rstrip(".") if not t.endswith("?") else t


def pm_record(art):
    pmid = art.findtext(".//MedlineCitation/PMID")
    authors = []
    for a in art.findall(".//AuthorList/Author"):
        coll = a.findtext("CollectiveName")
        if coll:
            authors.append("{" + coll + "}")
            continue
        last = a.findtext("LastName") or ""
        ini = a.findtext("Initials") or ""
        suf = a.findtext("Suffix")
        ini = " ".join(c + "." for c in ini if c.isalpha()) if ini.isalpha() else ini
        if not last:
            continue
        authors.append(f"{last}, {suf}, {ini}" if suf else (f"{last}, {ini}" if ini else last))
    jr = (art.findtext(".//Journal/ISOAbbreviation") or art.findtext(".//Journal/Title") or "").rstrip(".")
    yr = art.findtext(".//JournalIssue/PubDate/Year")
    if not yr:
        md = art.findtext(".//JournalIssue/PubDate/MedlineDate") or ""
        mm = re.search(r"\d{4}", md)
        yr = mm.group(0) if mm else (art.findtext(".//ArticleDate/Year") or "")
    vol = art.findtext(".//JournalIssue/Volume") or ""
    iss = art.findtext(".//JournalIssue/Issue") or ""
    pages = art.findtext(".//Pagination/MedlinePgn") or ""
    if not pages:
        for e in art.findall(".//ELocationID"):
            if e.get("EIdType") == "pii" and e.text:
                pages = e.text
    doi = ""
    for e in art.findall("PubmedData/ArticleIdList/ArticleId"):
        if e.get("IdType") == "doi":
            doi = (e.text or "").strip()
    if not doi:
        for e in art.findall("MedlineCitation/Article/ELocationID"):
            if e.get("EIdType") == "doi":
                doi = (e.text or "").strip()
    m2 = re.fullmatch(r"(\d+)-(\d+)", pages)
    if m2 and len(m2.group(2)) < len(m2.group(1)):
        pages = m2.group(1) + "-" + m2.group(1)[: len(m2.group(1)) - len(m2.group(2))] + m2.group(2)
    return {"pmid": pmid, "title": pm_title(art), "authors": authors, "journal": jr, "year": yr,
            "volume": vol, "number": iss, "pages": pages.replace("-", "--") if "--" not in pages else pages,
            "doi": doi}


def efetch(pmids):
    recs = {}
    pmids = list(dict.fromkeys(pmids))
    for i in range(0, len(pmids), 40):
        chunk = pmids[i:i + 40]
        url = EU + "efetch.fcgi?" + urllib.parse.urlencode(
            {"db": "pubmed", "id": ",".join(chunk), "retmode": "xml", "tool": TOOL})
        root = ET.fromstring(get(url))
        for art in root.findall(".//PubmedArticle"):
            r = pm_record(art)
            recs[r["pmid"]] = r
    return recs


def title_search(title):
    clean = re.sub(r"[\[\]\"]", " ", title)
    term = f"{clean}[Title]"
    url = EU + "esearch.fcgi?" + urllib.parse.urlencode(
        {"db": "pubmed", "term": term, "retmode": "json", "tool": TOOL, "retmax": 5})
    ids = json.loads(get(url))["esearchresult"]["idlist"]
    return ids


def note_pmid(note):
    m = re.search(r"PMID\s+(\d+)", note)
    return m.group(1) if m else ""


def note_doi(note):
    m = re.search(r"DOI\s+(10\.[^\s;]+)", note)
    return m.group(1).rstrip(".,") if m else ""


want = []
for e in entries:
    f = e["f"]
    for p in (f.get("pmid", ""), note_pmid(f.get("note", ""))):
        if p:
            want.append(p)
recs = efetch(want)
print("records fetched:", len(recs), "of", len(set(want)))

log = []
new_fields = {}
unverified_moved = []

for e in entries:
    f, key = e["f"], e["key"]
    note = f.get("note", "")
    fp, np_ = f.get("pmid", ""), note_pmid(note)
    row = {"key": key, "pmid": fp or np_, "doi": f.get("doi", ""), "title_match": "", "action": ""}
    if not (fp or np_):
        e["nonpm"] = True
        continue
    cand = fp or np_
    rec = recs.get(cand)
    flags = []
    if fp and np_ and fp != np_:
        flags.append(f"field PMID {fp} differs from note PMID {np_}")
    if rec and titles_match(rec["title"], f["title"]):
        row["title_match"] = "yes"
        chosen = rec
        act = "replaced fields from PubMed record"
        if np_ and np_ != cand:
            act += f"; note PMID {np_} did not match"
    else:
        row["title_match"] = "no"
        chosen = None
        # try the other pmid, then a title search
        for alt in (np_, fp):
            if alt and alt != cand and alt in recs and titles_match(recs[alt]["title"], f["title"]):
                chosen = recs[alt]
        if chosen is None:
            for pid in title_search(f["title"]):
                r2 = recs.get(pid) or efetch([pid]).get(pid)
                if r2 and titles_match(r2["title"], f["title"]):
                    chosen = r2
                    break
        act = ("PMID/DOI corrected via title search" if chosen else "no record found; moved to UNVERIFIED")
        if chosen is None:
            unverified_moved.append(e)
    if flags:
        act += "; " + "; ".join(flags)
    e["rec"] = chosen
    old_doi = f.get("doi", "")
    if chosen and old_doi and chosen["doi"] and old_doi.lower() != chosen["doi"].lower():
        act += f"; DOI changed from {old_doi}"
    row.update({"pmid": chosen["pmid"] if chosen else cand, "doi": chosen["doi"] if chosen else old_doi, "action": act})
    log.append(row)
    time.sleep(0)

# ---------------------------------------------------------------- non-PubMed
def arxiv(aid):
    root = ET.fromstring(get(f"http://export.arxiv.org/api/query?id_list={aid}"))
    ns = {"a": "http://www.w3.org/2005/Atom"}
    ent = root.find("a:entry", ns)
    title = re.sub(r"\s+", " ", ent.findtext("a:title", namespaces=ns)).strip()
    names = [a.findtext("a:name", namespaces=ns) for a in ent.findall("a:author", ns)]
    pub = ent.findtext("a:published", namespaces=ns)[:10]
    return title, names, pub


def split_name(n):
    p = n.strip().split()
    k = 2 if len(p) > 2 and p[-2] in ("Mac", "Mc", "De", "de", "Van", "van", "Von", "von") else 1
    fam = " ".join(p[-k:])
    giv = p[:-k]
    ini = " ".join(c + "." for g in giv for c in (g.split("-")[0][:1],) if c.isalpha()) if giv else ""
    # Keep hyphenated given names as initials joined
    return f"{fam}, {ini}" if ini else fam


nonpm_info = {}
for e in entries:
    if not e.get("nonpm"):
        continue
    key, f = e["key"], e["f"]
    row = {"key": key, "pmid": "", "doi": f.get("doi", ""), "title_match": "", "action": ""}
    if key in ("chen2022hipt", "filiot2024phikonv2"):
        aid = "2206.02647" if key == "chen2022hipt" else "2409.09173"
        title, names, pub = arxiv(aid)
        ok = titles_match(title, f["title"])
        row["title_match"] = "yes" if ok else "no"
        if ok:
            e["authors"] = [split_name(n) for n in names]
            e["eprint"] = aid
            row["action"] = f"arXiv API record {aid}; authors replaced ({len(names)}); preprint flag kept"
        else:
            row["action"] = f"arXiv title differs ({title}); left unchanged"
        row["pmid"] = ""
        row["doi"] = f"arXiv:{aid}"
    elif key == "filiot2023phikon":
        d = json.loads(get("https://api.biorxiv.org/details/medrxiv/10.1101/2023.07.21.23292757"))["collection"][-1]
        ok = titles_match(d["title"], f["title"])
        row["title_match"] = "yes" if ok else "no"
        if ok:
            names = [x.strip() for x in d["authors"].split(";") if x.strip()]
            e["authors"] = [x.replace(", ", ", ").strip() for x in names]
            row["action"] = f"medRxiv API record; authors replaced ({len(names)}); preprint flag kept; version {d.get('version')}"
        else:
            row["action"] = "medRxiv title differs; left unchanged"
        row["doi"] = "10.1101/2023.07.21.23292757"
    elif key == "hassanpour2022asco":
        try:
            cr = json.loads(get("https://api.crossref.org/works/10.1200/JCO.2022.40.16_suppl.4533"))["message"]
            ctitle = cr["title"][0]
            ok = titles_match(ctitle, f["title"])
            row["title_match"] = "yes" if ok else "no"
            if ok:
                e["authors"] = [f"{a.get('family','')}, " + " ".join(c + "." for c in re.findall(r"[A-Z]", a.get("given", ""))) for a in cr["author"]]
                e["doi_new"] = cr["DOI"]
                row["doi"] = cr["DOI"]
                row["action"] = "Crossref record for ASCO meeting abstract; authors and DOI added; conference-abstract flag kept"
            else:
                row["action"] = f"Crossref title differs ({ctitle}); left unchanged"
        except Exception as ex:
            row["title_match"] = "no"
            row["action"] = f"Crossref lookup failed ({ex}); left unchanged with truncated authors"
    log.append(row)

# ---------------------------------------------------------------- write bib
def clean_note(note):
    parts = [p.strip() for p in re.split(r"(?<=[.;])\s+", note)]
    keep = [p for p in parts if not re.search(r"given name|Given names|PubMed lists|two authors per PubMed|No PMID or DOI retrieved|Author listed by Consensus", p, re.I)]
    return " ".join(keep).strip()


def field(name, val):
    return f"  {name} = {{{val}}}"


out = [header.rstrip() + "\n",
       "% Repaired 2026-11-05 (sonnet_b) with NCBI E-utilities efetch XML (tool=ccrcc_review). Author, journal, year, volume,\n"
       "% number, pages, DOI and PMID fields come from the fetched PubMed record when its title matches the bib title (case and\n"
       "% punctuation normalised). The per-entry result is in bib_verification_log.csv. Full author lists replace the earlier\n"
       "% 'and others' truncations.\n\n"]
for e in entries:
    f, key, typ = e["f"], e["key"], e["type"]
    rec = e.get("rec")
    if e.get("nonpm"):
        lines = []
        authors = e.get("authors")
        if authors:
            lines.append(field("author", " and ".join(esc(a) for a in authors)))
        else:
            lines.append(field("author", f["author"]))
        lines.append(field("title", f["title"]))
        for k in ("howpublished",):
            if k in f and not e.get("eprint"):
                lines.append(field(k, f[k]))
        lines.append(field("year", f["year"]))
        if e.get("eprint"):
            lines += [field("eprinttype", "arxiv"), field("eprint", e["eprint"])]
        doi = e.get("doi_new") or f.get("doi")
        if doi:
            lines.append(field("doi", doi))
        n = clean_note(f["note"])
        if authors:
            n += " Authors" + (" and DOI" if e.get("doi_new") else "") + " re-fetched from the source API on 2026-11-05 (Crossref for the ASCO abstract, arXiv API, medRxiv API)."
        else:
            n += " Author list still truncated: no record with the full list could be retrieved."
        lines.append(field("note", n))
        out.append(f"@{typ}{{{key},\n" + ",\n".join(lines) + "\n}\n\n")
        continue
    if rec is None:
        continue  # moved to UNVERIFIED
    lines = [field("author", " and ".join(esc(a) if not a.startswith("{") else "{" + esc(a[1:-1]) + "}" for a in rec["authors"])),
             field("title", esc(rec["title"])), field("journal", esc(rec["journal"])), field("year", rec["year"])]
    for k in ("volume", "number", "pages"):
        if rec[k]:
            lines.append(field(k, esc(rec[k])))
    if rec["doi"]:
        lines.append(field("doi", rec["doi"]))
    lines.append(field("pmid", rec["pmid"]))
    base = re.sub(r";?\s*PMID\s+\d+;?\s*DOI\s+\S+?(?=\.\s|\.$|$)", "", clean_note(f["note"])).strip(" ;.")
    base = base.split("; PMID")[0].strip(" ;.")
    lines.append(field("note", f"{base}; PMID {rec['pmid']}" + (f"; DOI {rec['doi']}" if rec['doi'] else "")
                       + ". Metadata re-fetched from PubMed efetch XML 2026-11-05 and title matched."))
    out.append(f"@article{{{key},\n" + ",\n".join(lines) + "\n}\n\n")

tail_add = ""
for e in unverified_moved:
    tail_add += (f"%  - {e['key']}: bib title '{e['f']['title']}' (PMID in file: {e['f'].get('pmid','')}, DOI {e['f'].get('doi','')}) "
                 "matched no PubMed record by PMID or title search; removed from the citable section.\n")
if tail_add:
    tail = tail.rstrip() + "\n%\n% Moved here at the 2026-11-05 repair:\n" + tail_add
out.append(tail)
OUT.write_text("".join(out), encoding="utf-8")

with open(LOG, "w", newline="", encoding="utf-8") as fh:
    w = csv.DictWriter(fh, fieldnames=["key", "pmid", "doi", "title_match", "action"])
    w.writeheader()
    w.writerows(log)
print("log rows:", len(log), "mismatches:", [r["key"] for r in log if r["title_match"] == "no"])
