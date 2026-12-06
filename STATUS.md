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

## NEXT STEP (updated 2026-12-06 ~03:40 UTC)
1. Full grid: main 136 configs DONE. Robustness + SOYFULL still running DETACHED (`run_all.py --mode full --jobs 4`, log results/experiment_logs/run_full2.log). If the session died: `cd Target_Journal_Submission/code && nohup setsid python3 run_all.py --mode full --jobs 4 > ../results/experiment_logs/run_full3.log 2>&1 < /dev/null &` (skips finished configs, resumes per repeat).
2. Decision analysis (E9) running detached: `python3 experiments/decision_analysis.py` (log results/experiment_logs/decision.log; resumable). Then run `python3 experiments/timing.py` (E6).
3. Then: `python3 run_all.py --mode analyse` -> `cd ../manuscript && python3 build_manuscript.py && python3 build_docx.py && python3 build_pdf.py`.
4. Manuscript templates: template/00_front.md (title, abstract), 01 (intro+methods), 02 (results/discussion). STILL TODO in 02: replace {{ROBUSTNESS_PARAGRAPH}}, {{DECISION_PARAGRAPH}}, {{TIMING_PARAGRAPH}} with text using numbers (keys R_*, D_*, time_* in numbers_from_results.py). Verify Discussion claim "conclusions not specific to number of clusters" against robustness results.
5. Done: figures (checked visually), tables (main: Table1, Table2_summary, Table3_tests_main, Table5_ablation, Table5_decision_summary, Table8_efficiency; supp S1-S8), figure_captions.json, cover letter (manuscript/cover_letter.docx), literature matrix (supplementary/design/literature_matrix.md), Supplementary_Material.docx, PDF via Chromium (LibreOffice cannot render OMML equations; Word can).
6. Remaining phases: 10 review rounds (REVIEW/review_01..10.md) with fixes, claim-evidence audit, consistency + reproducibility audits, final_audit.md, rejection-risk report, manifest, READY decision.
7. KEY RESULTS (main grid, alpha 0.1): S-GROUP coverage SCP 0.819, CV+ 0.835, LWCP 0.829, GAUSS 0.876, CQR 0.875, RACP 0.915 (best interval score 4.08; not sig. vs GAUSS). S-RAND RACP over-covers 0.949. Group folds carry the gain (A_noGroup 0.878; A_noPEV 0.915). Relatedness slopes weak (RQ2 weakly supported). RICE amylose: RACP 0.78 (LGBM) - CQR 0.94 best there. Decision: FDR inflated (~0.2-0.28) under group shift for all calibrations.
