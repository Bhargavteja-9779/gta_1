"""Compute received->accepted (submission-to-acceptance) day distributions from PubMed
history dates for candidate journals. Uses NCBI E-utilities (no key; rate-limited).
Output: acceptance_times.csv and acceptance_summary.csv
Note: only accepted papers are counted; this measures time-to-acceptance of accepted
papers (includes revisions), not decision time, not acceptance rate."""
import time, sys, csv, statistics, urllib.request, urllib.parse, xml.etree.ElementTree as ET, datetime, json, os

BASE = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
OUT = os.path.dirname(os.path.abspath(__file__))

def get(url, tries=5):
    for i in range(tries):
        try:
            with urllib.request.urlopen(url, timeout=60) as r:
                return r.read()
        except Exception as e:
            time.sleep(2 + 3 * i)
    raise RuntimeError(url)

def esearch(term, retmax=400):
    q = urllib.parse.urlencode({"db": "pubmed", "term": term, "retmax": retmax, "retmode": "json", "sort": "pub_date"})
    d = json.loads(get(BASE + "esearch.fcgi?" + q))
    return d["esearchresult"]["idlist"], int(d["esearchresult"]["count"])

def date_of(node):
    try:
        return datetime.date(int(node.findtext("Year")), int(node.findtext("Month")), int(node.findtext("Day")))
    except Exception:
        return None

def efetch(ids):
    rows = []
    for i in range(0, len(ids), 200):
        q = urllib.parse.urlencode({"db": "pubmed", "id": ",".join(ids[i:i+200]), "retmode": "xml"})
        root = ET.fromstring(get(BASE + "efetch.fcgi?" + q))
        for art in root.findall(".//PubmedArticle"):
            pmid = art.findtext(".//PMID")
            types = [t.text for t in art.findall(".//PublicationType")]
            h = {p.get("PubStatus"): date_of(p) for p in art.findall(".//PubMedPubDate")}
            rows.append((pmid, h.get("received"), h.get("accepted"), ";".join(t or "" for t in types)))
        time.sleep(0.5)
    return rows

JOURNALS = sys.argv[1:] if len(sys.argv) > 1 else []
if __name__ == "__main__":
    summ = []
    with open(os.path.join(OUT, "acceptance_times.csv"), "a", newline="") as f:
        w = csv.writer(f)
        for j in JOURNALS:
            term = f'"{j}"[jour] AND ("2025/01/01"[dp] : "2026/11/30"[dp]) AND journal article[pt] NOT review[pt] NOT editorial[pt]'
            ids, n = esearch(term)
            rows = efetch(ids)
            d = [(a - r).days for _, r, a, _ in rows if r and a and (a - r).days >= 0]
            for pmid, r, a, t in rows:
                w.writerow([j, pmid, r, a, (a - r).days if r and a else ""])
            if d:
                d.sort(); q1 = d[len(d)//4]; q3 = d[3*len(d)//4]
                s = (j, n, len(rows), len(d), statistics.median(d), q1, q3, round(sum(x <= 72 for x in d)/len(d), 3))
            else:
                s = (j, n, len(rows), 0, "", "", "", "")
            print(s, flush=True); summ.append(s)
            time.sleep(1)
    p = os.path.join(OUT, "acceptance_summary.csv"); new = not os.path.exists(p)
    with open(p, "a", newline="") as f:
        w = csv.writer(f)
        if new: w.writerow(["journal_abbrev", "pubmed_hits_2025_2026", "fetched", "with_dates", "median_days", "q1", "q3", "frac_le_72d"])
        w.writerows(summ)
