# Journal verification log (2026-12-05)

## Methods
- **Acceptance times:** `pubmed_acceptance.py` queries NCBI E-utilities for `"<abbrev>"[jour] AND 2025/01/01:2026/11/30[dp] AND journal article[pt] NOT review[pt] NOT editorial[pt]`, sorted by publication date. It retrieves up to 400 most recent records and parses `PubMedPubDate` `received` and `accepted`. Raw rows: `acceptance_times.csv`; summary: `acceptance_summary.csv`.
- **JIF and quartile (Frontiers):** downloaded https://www.frontiersin.org/about/impact. The page states: "Following the 2026 release of the Web of Science Group's Journal Citation Report (JCR 2025)". Parsed table: `frontiers_jcr2025_extract.csv` (columns: JIF 2025, CiteScore, JCR quartile, CiteScore quartile).
- **Journal facts:** https://www.frontiersin.org/journals/plant-science/about (ISSN 1664-462X; 5.9 Impact Factor; 10.8 CiteScore; indexed in SCIE, PubMed, PMC, DOAJ, Scopus; COPE member).
- **Article types:** https://www.frontiersin.org/journals/plant-science/for-authors/article-types (Original Research: maximum 12,000 words; Abstract/Introduction/Materials and Methods/Results/Discussion).
- **Author guidelines:** https://www.frontiersin.org/guidelines/author-guidelines (fetched).

## Cross-checks against third-party sources (web search)
- journalmetrics.org: Briefings in Bioinformatics median 119 d (n=100, 2024–25), versus 127 d measured here (n=399, 2025–26). Bioinformatics: 142 d there versus 153 d here. These are consistent given the different windows.
- Briefings in Bioinformatics About page: "8 days submission to first/final decision". This is a decision time that includes desk rejections and is not comparable to acceptance time. This illustrates why decision times were not used.

## What could NOT be verified
- An official Clarivate JCR record (subscription required); quartiles were taken from the publisher's JCR-derived page.
- The exact current APC for an A-type article in Front. Plant Science (DOAJ maximum: 3,150 CHF).
- Acceptance rate (not published; never estimated here).
- Decision-time statistics for Front. Plant Science.
