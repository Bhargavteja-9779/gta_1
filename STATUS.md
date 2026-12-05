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
- [x] Phase 3-5: novelty map in supplementary/design (literature matrix in progress)
- [ ] Phase 6-19: Experiments (code done, full grid running)
- [ ] Phase 20-23: Figures, manuscript, audits
- [ ] Phase 24-33: 10 review rounds
- [ ] Phase 34-42: Final audits, DOCX, cover letter, risk report

## Key facts gathered so far (Phase 0)
- Third-party (journalmetrics.org, PubMed dates, 2024–25) received→accepted medians:
  Bioinformatics 142 d; Briefings in Bioinformatics ~119 d; BMC Bioinformatics 140 d; Bioinformatics Advances 107 d.
- Frontiers in Artificial Intelligence: JIF 2025 = 6.7, JCR Q1 (AI; Information Systems) per journalmetrics/Frontiers.
- User constraint: verified final acceptance <= 72 days; Q1 JCR; high IF; Oxford/Frontiers fine; NOT MDPI.

## NEXT STEP
- Full experiment grid: `cd Target_Journal_Submission/code && python3 run_all.py --mode full --jobs 4 > ../results/experiment_logs/run_full.log 2>&1` (RESUMABLE: skips configs whose results/metrics/<cfg>.csv exists). Started 2026-12-05 ~19:15 UTC. If the session restarted, relaunch the same command.
- In parallel, write: src/statistics/analysis.py, src/visualization/figures.py, src/evaluation/tables.py, experiments/decision_analysis.py (E9), experiments/timing.py (E6), references (Crossref-verified).
- Early observation (one fold, SOY yield, group shift): GAUSS/CV+ NOT under-covering (0.91-0.92), group methods over-cover (~0.965). H2 may be false for NAM. Report honestly whatever the full grid shows.
