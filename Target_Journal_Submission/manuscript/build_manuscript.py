"""Assemble the Frontiers in Plant Science manuscript from the Markdown template and machine-generated results.

- {{key}} placeholders are filled ONLY from results/, tables/ and data summaries (numbers.json is written for audit).
- References are formatted in Frontiers Harvard style from refs/refs_verified.json (Crossref/arXiv/OpenAlex metadata).
- A citation audit checks that every in-text (Author, Year) citation has a reference entry and vice versa.
Outputs: Final_Manuscript.md, Final_Manuscript.docx (pandoc, native equations), numbers.json, citation_audit.md
"""
import os, re, json, glob, sys
import pandas as pd, numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
TS = os.path.dirname(HERE)
RES, TAB, FIG = os.path.join(TS, "results"), os.path.join(TS, "tables"), os.path.join(TS, "figures")
sys.path.insert(0, HERE)
from numbers_from_results import compute_numbers  # noqa: E402

REFS = json.load(open(os.path.join(HERE, "refs", "refs_verified.json")))
CITE_NAME = {  # in-text form -> reference key
}


def surname(a):
    s = a.split(",")[0].strip() if "," in a else a.split()[-1]
    return s.title() if s.isupper() else s


def fmt_authors(auth):
    out = []
    for a in auth:
        if "," in a:
            s, g = [x.strip() for x in a.split(",", 1)]
        else:  # "Given Family"
            parts = a.split(); s, g = parts[-1], " ".join(parts[:-1])
        ini = "".join(p[0] + "." for p in re.split(r"[\s\-]+", g) if p)
        out.append(f"{s}, {ini}" if ini else s)
    if len(out) > 6:  # Frontiers: list up to 6? keep full list but cap very long lists with et al.
        out = out[:6] + ["et al."]
    return ", ".join(out[:-1]) + (", and " if len(out) > 1 and out[-1] != "et al." else (", " if len(out) > 1 else "")) + out[-1] if len(out) > 1 else out[0]


def fmt_ref(k, r):
    au = fmt_authors(r["authors"]) if r.get("authors") else ""
    yr = r.get("year"); t = r["title"].rstrip(".")
    t = re.sub(r"<[^>]+>", "", t)
    if r.get("type") == "arxiv":
        return f"{au} ({yr}). {t}. arXiv [Preprint]. {r['url']}"
    j = r.get("journal", ""); v = r.get("volume", ""); p = r.get("pages", "")
    doi = f" doi: {r['doi']}" if r.get("doi") else ""
    if r.get("type") in ("posted-content",) or "bioRxiv" in (r.get("publisher") or "") or (r.get("doi") or "").startswith("10.64898"):
        return f"{au} ({yr}). {t}. bioRxiv [Preprint].{doi}"
    if r.get("type") == "book" or k == "vovk2005":
        return f"{au} ({yr}). {t}. New York: Springer.{doi}"
    s = f"{au} ({yr}). {t}. {j}"
    if v: s += f" {v}"
    if p: s += f", {p.replace('-', '–')}"
    return s + "." + doi


def ref_cite_forms(k, r):
    """Possible in-text forms: 'Surname, Year', 'Surname and Surname2, Year', 'Surname et al., Year'."""
    a = r.get("authors") or []
    s1 = surname(a[0]) if a else ""
    yr = str(r.get("year"))
    if len(a) == 1: forms = [f"{s1}, {yr}", f"{s1} ({yr}"]
    elif len(a) == 2: forms = [f"{s1} and {surname(a[1])}, {yr}", f"{s1} and {surname(a[1])} ({yr}"]
    else: forms = [f"{s1} et al., {yr}", f"{s1} et al. ({yr}"]
    return forms


def main():
    nums = compute_numbers(RES, TAB, TS)
    json.dump(nums, open(os.path.join(HERE, "numbers.json"), "w"), indent=1, default=str)
    parts = [open(f).read() for f in sorted(glob.glob(os.path.join(HERE, "template", "*.md")))]
    text = "\n\n".join(parts)
    missing = sorted(set(re.findall(r"\{\{(\w+)\}\}", text)) - set(nums))
    for k, v in nums.items():
        text = text.replace("{{" + k + "}}", str(v))
    # ---- citation audit
    used = {}
    for k, r in REFS.items():
        for f in ref_cite_forms(k, r):
            if f in text:
                used[k] = f; break
    in_text = set(re.findall(r"([A-Z][A-Za-zéèüöçñ'\-]+(?: et al\.| and [A-Z][A-Za-zéèüöçñ'\-]+)?,? \(?\d{4}[a-z]?)", text))
    report = ["# Citation audit (auto-generated)", "", f"Unfilled placeholders: {missing or 'none'}", "", "## References cited in text"]
    report += [f"- {k}: '{f}'" for k, f in sorted(used.items())]
    unused = [k for k in REFS if k not in used]
    report += ["", "## Verified references NOT cited (excluded from list)"] + [f"- {k}" for k in unused]
    # in-text citations without reference
    known = set(f.split(",")[0].split(" (")[0] for k in used for f in ref_cite_forms(k, REFS[k]))
    particles = {"Campos et al.": "de los Campos et al.", "Campos": "de los Campos", "Kaam": "van Kaam"}
    def matched(c):
        head = c.split(",")[0].split(" (")[0]
        if head in known: return True
        return any(head.endswith(x) and any(kk.endswith(particles[x].split()[-1]) for kk in known) for x in particles) or \
            any(head.split(" and ")[-1] in kk for kk in known if " and " in head)
    orphan = sorted({c for c in in_text if not matched(c) and not re.search(r"(Table|Figure|Section|Equation|RQ)", c)})
    report += ["", "## In-text author-year strings without a matched reference (check manually)"] + [f"- {c}" for c in orphan]
    open(os.path.join(HERE, "citation_audit.md"), "w").write("\n".join(report) + "\n")
    # ---- reference list (alphabetical)
    refs = sorted(used, key=lambda k: (surname(REFS[k]["authors"][0]).lower() if REFS[k].get("authors") else k, str(REFS[k].get("year"))))
    text += "\n\n# References {.unnumbered}\n\n" + "\n\n".join(fmt_ref(k, REFS[k]) for k in refs) + "\n"
    open(os.path.join(HERE, "Final_Manuscript.md"), "w").write(text)
    print("placeholders missing:", missing, "| refs cited:", len(used), "| orphans:", orphan)


if __name__ == "__main__":
    main()
