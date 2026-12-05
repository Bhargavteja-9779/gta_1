"""Resolve every reference via Crossref (or arXiv) and keep only verified metadata.
Input: refs_input.tsv  (key <TAB> expected title <TAB> first-author surname <TAB> year [<TAB> doi|arxiv:id])
Output: refs_verified.json, refs_report.md"""
import json, time, urllib.request, urllib.parse, difflib, re, xml.etree.ElementTree as ET, sys
UA = {"User-Agent": "reference-verifier/1.0 (academic use)"}

def get(url):
    for i in range(4):
        try:
            return urllib.request.urlopen(urllib.request.Request(url, headers=UA), timeout=60).read()
        except Exception as e:
            time.sleep(2 + 2 * i); err = e
    raise err

def norm(s): return re.sub(r"[^a-z0-9 ]", "", re.sub(r"<[^>]+>", "", s.lower())).strip()
def sim(a, b): return difflib.SequenceMatcher(None, norm(a), norm(b)).ratio()

def crossref_doi(doi):
    return json.loads(get("https://api.crossref.org/works/" + urllib.parse.quote(doi)))["message"]

def crossref_search(title, author, year):
    q = urllib.parse.urlencode({"query.bibliographic": f"{title} {author} {year}", "rows": 5})
    items = json.loads(get("https://api.crossref.org/works?" + q))["message"]["items"]
    best = max(items, key=lambda it: sim(title, (it.get("title") or [""])[0]))
    return best

def arxiv(aid):
    x = ET.fromstring(get(f"https://export.arxiv.org/api/query?id_list={aid}"))
    ns = {"a": "http://www.w3.org/2005/Atom"}
    e = x.find("a:entry", ns)
    return dict(title=" ".join(e.find("a:title", ns).text.split()), authors=[a.find("a:name", ns).text for a in e.findall("a:author", ns)],
                year=e.find("a:published", ns).text[:4], url=f"https://arxiv.org/abs/{aid}")

out, rep = {}, []
for line in open("refs_input.tsv"):
    if not line.strip() or line.startswith("#"): continue
    parts = line.rstrip("\n").split("\t")
    key, title, author, year = parts[:4]; ident = parts[4] if len(parts) > 4 else ""
    try:
        if ident.startswith("arxiv:"):
            m = arxiv(ident[6:]); s = sim(title, m["title"])
            rec = dict(type="arxiv", title=m["title"], authors=m["authors"], year=m["year"], url=m["url"], arxiv=ident[6:])
        else:
            m = crossref_doi(ident) if ident else crossref_search(title, author, year)
            s = sim(title, (m.get("title") or [""])[0])
            au = [f"{a.get('family','')}, {a.get('given','')}".strip(", ") for a in m.get("author", [])] or [a.get("name", "") for a in m.get("editor", [])]
            yr = (m.get("published-print") or m.get("issued") or m.get("published-online") or {}).get("date-parts", [[None]])[0][0]
            rec = dict(type=m.get("type"), title=(m.get("title") or [""])[0], authors=au, year=yr, journal=(m.get("container-title") or [""])[0],
                       volume=m.get("volume", ""), issue=m.get("issue", ""), pages=m.get("page", "") or m.get("article-number", ""), doi=m.get("DOI"),
                       publisher=m.get("publisher", ""))
        first = (rec["authors"][0] if rec["authors"] else "")
        ok = s >= 0.85 and author.lower() in first.lower()
        rec.update(similarity=round(s, 3), verified=bool(ok), expected_title=title)
        out[key] = rec
        rep.append(f"| {key} | {'OK' if ok else 'CHECK'} | {s:.2f} | {first} | {rec['year']} | {rec['title'][:90]} | {rec.get('doi') or rec.get('url')} |")
    except Exception as e:
        rep.append(f"| {key} | ERROR | | | | {e!r} | |")
    time.sleep(0.3)
json.dump(out, open("refs_verified.json", "w"), indent=1)
open("refs_report.md", "w").write("| key | status | title sim | first author | year | title (Crossref/arXiv) | id |\n|---|---|---|---|---|---|---|\n" + "\n".join(rep) + "\n")
print("\n".join(rep))
