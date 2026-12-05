# Research Pipeline — Resume State

**To resume in a new session:** read this file top to bottom, then continue from "NEXT STEP".
Branch: `claude/compassionate-maxwell-n7svv0`. All work lives under `Target_Journal_Submission/`.

## Environment notes
- 4 CPU, ~15 GB RAM, no GPU. Research must be CPU-feasible.
- Network: open (user granted full access on 2026-12-05). academic.oup.com returns 403 to curl; use WebSearch for OUP pages.

## Phase log
- [x] Environment inspected
- [x] Phase 0: Journal selected = Frontiers in Plant Science (see journal_selection/)
- [x] Phase 1-2: Topic = relatedness-aware conformal prediction for genomic selection (supplementary/design/topic_selection.md)
- [ ] Phase 3-5: Literature, novelty, contribution
- [ ] Phase 6-19: Experiments
- [ ] Phase 20-23: Figures, manuscript, audits
- [ ] Phase 24-33: 10 review rounds
- [ ] Phase 34-42: Final audits, DOCX, cover letter, risk report

## Key facts gathered so far (Phase 0)
- Third-party (journalmetrics.org, PubMed dates, 2024–25) received→accepted medians:
  Bioinformatics 142 d; Briefings in Bioinformatics ~119 d; BMC Bioinformatics 140 d; Bioinformatics Advances 107 d.
- Frontiers in Artificial Intelligence: JIF 2025 = 6.7, JCR Q1 (AI; Information Systems) per journalmetrics/Frontiers.
- User constraint: verified final acceptance <= 72 days; Q1 JCR; high IF; Oxford/Frontiers fine; NOT MDPI.

## NEXT STEP
Implement code package (Target_Journal_Submission/code): data loaders (SOY, RICE, WHEAT, MAIZE-H, SIM), GBLUP/PEV, conformal methods, run_all.py. Design is pre-registered in supplementary/design/research_design.md: DO NOT change hypotheses after seeing results; log any deviation in supplementary/design/deviations.md.
