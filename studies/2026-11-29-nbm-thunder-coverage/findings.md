# NBM thunder coverage for NBM_Wx: findings (2026-11-29)

**Answer:** Jason was right that the tool under-calls thunderstorm coverage. The real problem is that Numerous and Widespread are almost never drawn, more than that Scattered is drawn too much. The fix:
- combine the two 3-h thunder chances into one 6-h chance with the "either window" formula, 1-(1-p1)(1-p2);
- take the highest value within 5 cells instead of smoothing;
- classify at Iso 15 / Sct 25 / Num 40 / Wide 55.

On held-out weeks, every coverage word then covers 0.98-1.16x the water GOES lightning showed for it, in both basins. This is the only rule that met the study's pre-set test in both basins on both training and held-out weeks.

## Key points
1. **Today's settings draw Numerous and Widespread far too rarely.**
   - On held-out weeks, Num covers 0.41x (Atlantic) and 0.28x (Pacific) of the water where lightning showed Num coverage. Wide covers 0.20x and 0.04x.
   - Num and Wide together are 2% of the Atlantic thunder area drawn, against 11% observed.
2. **The new rule gets every word's area right.**
   - Held-out area against lightning, Atlantic / Pacific: Iso 0.99 / 1.16, Sct 1.06 / 1.08, Num 0.98 / 1.08, Wide 1.04 / 1.11.
   - Num + Wide is 11.1% of the drawn thunder area against 11.1% observed in the Atlantic, and 6.2% against 6.4% in the Pacific.
3. **More observed Num/Wide water gets the right word, at an honest false-alarm price.**
   - Atlantic hit rates rise from 4% to 11% for Num and from 6% to 12% for Wide.
   - Most observed Num/Wide water still gets a lower word.
   - Where the new rule draws Num/Wide, GLM saw no thunder coverage at 28% of it in the Atlantic and 41% in the Pacific. Today's settings miss at 22% and 33%, but draw about a third as much.
4. **Smoothing does not cause the problem, but it is the wrong treatment.** Smoothed and unsmoothed fields fit to the same thresholds. A neighbourhood max keeps the cores, and it is the version that gets all four areas right.
5. **The thresholds match areas; they are not a calibration of the chances.**
   - Lightning came within 10 km at only 25-29% of the points where NBM 6-h said 30-49% (Atlantic, training weeks). In the Pacific, NBM runs high from 10% up.
   - So "Num at 40" does not mean 40% of points get lightning. It means the area drawn as Num matches the area where lightning reached Num coverage.
   - "Chance = coverage" (5/25/55/75) draws even less Num/Wide than today.

## Other ways of making the 6-h chance (kept as presets in the tool)
- **NBM's own 6-h chance (TstmPrb6):**
  - Smoothed, 10/20/30/40.
  - Held-out areas: Iso 1.41 / 1.88, Sct 0.91 / 1.02, Num 0.85 / 1.16, Wide 1.03 / 1.17.
  - Gerrity 0.306 / 0.228, against 0.287 / 0.198 for the default.
  - It never met the area test for Iso on training weeks. It is also a grid we have not confirmed exists in Jason's NBMOceanic database.
- **Higher of the two 3-h chances:** smoothed, 10/15/25/35. Held-out areas 0.67-1.03x; Gerrity 0.255 / 0.173.
- **The Gerrity score is a weak judge here.** The old code defaults (5/6/35/50) score the highest of all, 0.362 / 0.325, by painting Scattered over 6.5-10x the observed area. Area match was therefore the deciding rule, as set in the design card.

## Truth and sample
- **Truth:** GOES GLM flashes (quality 0; GOES-East east of 105W, GOES-West west).
  - A point has thunder if a flash came within one 10 km cell during the 6 h.
  - Coverage is the share of ocean points with thunder in a 15x15-cell box.
  - Bins: Iso 5-25%, Sct 25-55%, Num 55-75%, Wide 75% and up.
- **Sample:** 91 six-hour windows (every 4th day, 2025-12-01 to 2026-11-28), alternating 18-24Z and 06-12Z, all at lead 18-24 h. Both basins, 0-55N, 180-10W, open water. 71 windows for tuning; the 20 held-out windows were scored once.

## Limits
- **The truth is a stand-in for what the desk means.**
  - The box shrinks from about 150 km at the equator to 105 km at 45N, and it is not a forecast zone.
  - Any flash within 10 km at any time in 6 h counts, which runs coverage higher than "storms at any one time".
- **The definition moves the thresholds by about one slider step** (shown for the NBM 6-h chance):
  - two flashes: 15/25/35/45;
  - 20 km: 10/15/25/35;
  - 90 km box: 15/20/25/30.
  - Every version puts Num and Wide far below today's 35/55.
- **Day and night.**
  - At night the new rule draws Pacific Num at 1.4x. Its other night areas are 0.9-1.2x.
  - By day the NBM 6-h rule draws Wide at only 0.6-0.9x. GLM undercounts by day, so the real daytime shortfall is probably larger.
  - A day/night split may be worth a later test. Twenty held-out windows cannot settle it.
- **What the sample does not cover.** Seasons and regions were not tuned separately, and only lead 18-24 h was tested. The neighbourhood is in grid cells tuned on NBM's 10 km cells; if Jason's GFE grid spacing differs, the size should scale.
- **No intensity test.** NBM Oceanic has no field that can be verified as a severe cue, so the QPF-based "+" on thunder is off by default.

## Follow-ups (2026-11-30)
**Small patches can be folded away at no cost.** Applying the default rule and then folding every patch of one word smaller than 25 grid cells into its surroundings (`speck.py`, `speck.csv`):
- thunder patches per window fall from 78.9 to 47.2 (Atlantic) and 38.4 to 25.8 (Pacific) on held-out weeks;
- thunder catch is unchanged (0.501 / 0.405), and no word's area moves by more than 0.03.
NBM_Wx now does this by default (slider, 0 = off). Held-out rows are a check, not a blind test.

**NBM's own thunder coverage (THUNC) is no better than the default rule** (`thunc.py`, `thunc.csv`).
- THUNC is a 1-h category (isolated, few, scattered, numerous; no widespread) posted every 3 h, so a 6-h window has two; the higher was used.
- Read as named, held-out Atlantic / Pacific: thunder area 0.72 / 0.67 of GLM, Num 0.17 / 0.04, Wide never; catch 39% / 28% against 50% / 40% for the default rule.
- Read one word up (scattered = Num, numerous = Wide): Num 2.3 / 2.7x, Wide 0.24 / 0.11x, and no Scattered at all.
- So THUNC is not offered in the tool. (Default-rule numbers in this table differ from the main table by up to 0.06 because the main study rounded chances to whole percent before classifying.)

## Checks
- **Independent recompute:** a second agent rebuilt the held-out tables from the saved histograms using only the spec, for today's settings, the NBM 6-h rule and the default either-window rule, including the "observed none" shares. Every number matched to three decimals.
- **Review panel:**
  - The desk referee confirmed every number in the first draft.
  - The referee also found that the draft had recommended a rule (NBM 6-h, 10/20/30/40) that failed the design's own area test, while the either-window rule passed it.
  - Other referee findings: the false-alarm cost was missing; the Gerrity score had been leaned on; the day/night reasoning was backwards; the claim that the guidance "places the core" was unsupported. All five are fixed above.
- **Code review:** the GFE reviewer found two real bugs in the rewritten tool, both fixed with tests. One wrote over the second half of existing 3-h grids; the other wrote outside the selected time.

## Tables
`scores.csv` (every rule, split, basin, day/night), `fitted_thresholds.csv`, `reliability_tune.csv`, `confusion_held_out.csv`, `sensitivity.csv`.
