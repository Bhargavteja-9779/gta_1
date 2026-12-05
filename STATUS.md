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
1. Full grid is running DETACHED (`nohup setsid python3 run_all.py --mode full --jobs 4`), log: Target_Journal_Submission/results/experiment_logs/run_full.log. If the session restarted: `cd Target_Journal_Submission/code && nohup setsid python3 run_all.py --mode full --jobs 4 > ../results/experiment_logs/run_full.log 2>&1 &` (resumes per repeat; partial results are in results/partial/).
2. When the grid is done: `python3 experiments/decision_analysis.py`, `python3 experiments/timing.py`, `python3 run_all.py --mode analyse`, then `cd ../manuscript && python3 build_manuscript.py`.
3. Manuscript: template/01_front_intro_methods.md is written (Intro + Methods). TODO: template/02_results_discussion.md using {{placeholders}} from numbers_from_results.py (extend that module), then DOCX formatting (Frontiers), cover letter, 10 review rounds (REVIEW/), final audit, risk report.
4. INTERIM (12 SOY configs, 21:20 UTC): group shift -> GAUSS/SCP/CV+ ~0.82-0.84, CQR 0.87, RACP 0.91 (best interval score); A_noPEV ~= RACP (gain comes from group folds); random CV: RACP over-covers 0.95.
5. Early signal (quick mode, WHEAT): under cluster shift GAUSS/SCP/CV+/CQR covered ~0.79-0.85 while RACP ~0.87-0.92; under random CV RACP over-covers (~0.95, wider). SOY timing fold: no undercoverage. Report whatever the full grid shows.
