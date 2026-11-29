# NBM thunder coverage for NBM_Wx: design card

*Agreed by Jason 2026-11-29 ("go" on every recommendation; then "we should just make 6 hours grids instead of 3. combine the 3 hr thunder probs").*

**Question** (Jason's words): "it uses scattered Tstorm coverage too frequently when it should be higher category. we need to fine tune the coverage and intensities"

**What would change if the answer is yes:** the thunder thresholds, the way the 6 h thunder chance is made, and the defaults of the GFE procedure `NBM_Wx` (awips-tools `GFE/procedures/NBM_Wx.py`; GFE code, Jason merges after an AWIPS run).

**Truth:** GOES GLM lightning (L2 LCFA flashes, quality flag 0; GOES-19 east of 105W, GOES-18 west). A point has thunder when GLM saw at least one flash within one 10 km NBM cell (3x3 neighbourhood) in the 6 h window. Observed coverage at a point = share of ocean points with thunder in the 15x15-cell box around it (about 150 km at the equator, 105 km at 45N). Coverage terms: Iso 5-25%, Sct 25-55%, Num 55-75%, Wide 75%+ (midpoints between the NWS bands; the 5% floor is our choice). GLM undercounts by day, so day and night are reported apart. Sensitivity: 2 flashes, 20 km, 90 km box.

**Baseline to beat:** the tool as the window opens today (smoothed 3 h chance, Iso 5 / Sct 15 / Num 35 / Wide 55), its code defaults (5/6/35/50), and "chance = coverage" (5/25/55/75).

**Win means:** each coverage term covers 0.8-1.25x the water GLM shows for it, with the best Gerrity score among rules that do; on held-out weeks.

**Cases:** 91 six-hour windows, every 4th day 2025-12-01 .. 2026-11-28, alternating day (18-24Z, NBM 00Z f018-024) and night (06-12Z, previous 12Z f018-024); both basins 0-55N, 180-10W, open water (GFS land dilated one cell removed). Held-out weeks per `rk.cases.held_out`.

**Data:** ~47 GB of GLM streamed (approved), reduced on the fly to flash counts on the NBM grid; ~0.3 GB of NBM byte ranges (TSTM 3 h halves, TSTM 6 h, APCP 6 h > 0.254 mm). Local cache only.

**Reused / new:** `rk.fetch.get` (HTTP, build-window wait), `rk.cases.split`, `rk.fetch.gfs_global` (land). New in rk: `rk.glm` (GLM flashes, a new truth source) and `rk.nbm` (NBM oc byte-range records).

**Methods tried, simplest first:**
1. Today's settings; code defaults; chance = coverage.
2. Thresholds fitted (steps of 5, so the sliders still work) on: higher of the two 3 h chances; either-window 1-(1-p1)(1-p2); NBM native 6 h; each raw, smoothed (sigma 2.5 cells as the tool does) and as a 5-cell neighbourhood max (and 9-cell for the 6 h).
3. Each with a one-step bump of Sct/Num where PoP6 >= 70.

**Out of scope:** intensity "+" (no NBM oc field to verify a severe cue against; QPF "+" on T dropped by default as Jason agreed), fog, snow, rain-as-showers (desk switches, not scored here).
