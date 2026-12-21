# PROGRESS (running log; resume from the last entry)
Format: timestamp | phase | status | key numbers | decisions | next
2026-12-21 10:10 IST | P0 setup | done | clean list 45 (cohort70_controls_clean.txt); PLAN.md, analysis_rules.md written | clean set = 50 minus 5 flagged (author); held-out per plan | check space, launch P2
2026-12-21 10:11 | P2 | launched analyze.nf bg, log batches/analysis.log | | | poll 10-20 min
2026-12-21 10:28 | P2 | STOPPED (needs author) | analyze.nf: 70/70 gates done; NIPTeR control group failed 'non-conformable arrays'; diagnostic (scripts/cohort70/check_nipter_bins.R, batches/nipter_check.out): only SRR358373 (clean control, FC6135BAAXX) fails, 64/65 ok. SRR358266 (test) failed FF gate 0.0364<0.04 -> no-call, 19 tests remain | no code or threshold changed | await decision on SRR358373
2026-12-21 10:38 | P1/P2 | author chose option 1 | clean set 44, draws_v2 | relaunch analyze.nf -resume --min_controls 44 | poll
2026-12-21 11:53 | P2 | DONE, then STOPPED (pre-registered rule c) | run 1h10m42s, 146 tasks ok, ref controls = clean 44, 19 tests; arm1 flagged median 3 max 13 (8/19 tests >=5 flagged, below the 'half' implausible rule); arm2 median 0 max 2; arms same flagged set 5/19 -> disagreement on 14/19 = majority; ff 0.077-0.241 | tables docs/cohort70/main_run_tests.tsv, scripts/cohort70/summarise_main.py | await author before P3/P4
