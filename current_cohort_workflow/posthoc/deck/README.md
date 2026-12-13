# PI deck code (post-hoc, 2026-12-09 to 2026-12-13)

The code that builds the final PI decks of the post-hoc analysis, with both cohorts (previous Dec-2025, new Nov-2026).
Methods only: no figures, tables, decks or data. The slide-word files with hard-coded results (`v4_content.py`,
`talk_content.py`) stay in the local project.

## Folders
- `pi_final_v3_code/`: the figure engine and the v3 deck.
  - `fig_grammar.py`: the one figure rule of every result slide. Panels: previous | new | both cohorts, one y axis.
    Active = red circle, Passive group = blue square (filled = previous, open = new); grey line = one yoke pair; group
    mean bar + line; amber band + arrow where to look; significance marks (yoke-pair exact sign-flip for Active vs
    Passive group, exact Wilcoxon signed-rank for a change inside one group).
  - `figs_A.py` (behaviour) and `figs_B.py` (assays, pupil, models): one figure per slide. Every number is read from
    the analysis tables; layout checks in `arrow_clear.py` and `fig_grammar.check`.
  - `stats_A.py`, `compute_A.py`, `compute_B10.py`, `fmt_A.py`: tests and number formats.
  - `spec_A.py`: the v3 notes (numbers are placeholders filled from the tables).
  - `patch_B6_causes_20261209.py` (build order in its docstring), `patch_specs_v2.py`, `check_slide_refs_v31.py` /
    `check_slide_refs_v33.py` (slide-number references after an inserted slide), `render_nospace_uno.py` (LibreOffice
    render to PDF / PNG).
- `pi_final_v4_code/`: the v4 deck (v4.3 = current).
  - `make_pi_v4.py`: builds the EN + KR decks and runs about 8,500 checks (numbers only from the verified text, the
    same numbers in EN and KR, word rules, layout).
  - `v4_figs.py`: the v4 figure switches (environment `PI_V4_*`; without them every figure is the v3 figure).
  - `fig_a7_days6_10.py`: slide A7 (p(lick), day 10 -> 11-13) with every Yoked day 6-10 drawn (2026-12-13).
  - `fig_a6_days6_10.py`: slide A6 (p(lick), day 5 -> the Yoked days) with days 6-10; days 9-10 = the same Active
    change test, added (not registered) (2026-12-13).
  - `fig_b11a_equal_access.py`: slide B11a (TI vs morphine drops per mouse) on the Equal Access days, the package's
    primary test (2026-12-13).
  - `fig_b4_explain.py`: three plain explanation figures for slide B4 (reward pupil with licking taken out: the
    drop-locked pupil and licks, the two ways of taking licking out, the three answers side by side) (2026-12-13).
- `pi_talk_v1_code/`: `make_talk_v1.py`, the easy talk deck (19 slides, speech script in the notes); it imports
  `make_pi_v4` read only.
  - `make_talk_v2.py` (2026-12-13): v2 = v1 + 4 slides after slide 14 (the plain reward-pupil figures of
    `fig_b4_explain.py`, including the lick GLM explained with a made-up example); it runs v1's builders and checks
    read only on the v2 words (the words file stays local).

## Paths
As in `../README.md`: `<PROJECT_ROOT>`, `<USER_HOME>`, `<DRIVE_X>:`, `<USER>`.

## Rules the code follows
- Days 6-10 (Yoked): the Passive group gets its partner's replay through an intraoral spout. Its lick line is not
  licks, so the Passive group is not drawn or tested on those days.
- Days 11-18: both groups earn by their own PR ('Passive group (own PR)').
- Unit = the yoke pair (Active vs Passive group) or the mouse (a change inside one group), exact tests. The new cohort
  alone (4 yoke pairs) cannot reach p below 0.125.
- Statistics go in the speaker notes; one figure rule per deck; no header or footer.
