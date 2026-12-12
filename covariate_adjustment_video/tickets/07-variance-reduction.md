# CA-07 — Why subtract prognosis rather than a random number?

Status: specification / not implemented. Parent: [CA-00](00-master.md). Target duration: 90 seconds (nominal, adapt to measured narration). Dependencies: 06. Use shared fixture, style, caption/audio pipeline and QA gates from CA-00.

## Learning objective

Zero mean is necessary for this construction; correlation and scaling determine usefulness.

## Scene contract and storyboard

Treat each row as a beat, not a static slide. Timing ranges are indicative; align final cues to measured audio and preserve question pauses. Quoted text is the proposed narration and subtitle source; split at natural phrase boundaries, do not display a wall of text. Keep a clean frame in the caption-safe area. Use original Manim primitives, visual state continuity and direct labels; no generic slide transitions.

### Beat 1 (0–15 s)

**Visual / action:** Show two baseline columns: Hgb and a number drawn independently before assignment (not shoe size as definitive irrelevant predictor).

**Narration:** If subtracting any fixed baseline contrast is legitimate, why not subtract the difference in a random number printed on each patient's chart? It would also average to zero. But it would probably tell us nothing useful.

### Beat 2 (15–35 s)

**Visual / action:** Two scatterplots on identical axes, x = standardized fixed-score imbalance, y = unadjusted estimation error. Generate deterministic synthetic repeated randomized assignments of same larger cohort, known constant effect; choose independent random score and predictive score, show actual computed covariance. Draw fitted/oracle line on prognostic panel, not empirical claim.

**Narration:** In these hypothetical repeated experiments, each point is an allocation. We know the true effect because we constructed the example. If the imbalance tells us nothing about the error, there is little reason to correct for it.

### Beat 3 (35–56 s)

**Visual / action:** On same prognostic points, show vertical movement by -bD (in matching units, if standardized b includes units). Trace two points opposite signs, reveal post-adjustment residual scatter. Keep zero and scale.

**Narration:** But if the treatment group starts out with a higher predicted outcome, its unadjusted estimate tends to be too high. If it starts out lower, the estimate tends to be too low. Subtracting an appropriately scaled prediction can account for both.

### Beat 4 (56–77 s)

**Visual / action:** Compare b=0, appropriate oracle b*, and exaggerated b using derived variance/SD; nonprognostic example b≠0 can widen. Keep expectation fixed.

**Narration:** The amount we subtract matters. A poor score or a correction that is too large can make the estimate less precise. The model helps only to the extent that it tells us something about the original estimation error.

### Beat 5 (77–90 s)

**Visual / action:** Display paired statements and hold.

**Narration:** Randomization tells us what we can subtract without introducing bias. Prediction tells us what is worth subtracting.


## Critical review / failure modes

Prefer exact balanced enumeration of small larger cohort (e.g. 10–12) over simulated clouds if feasible. Nonprognostic random scores can correlate by chance in a fixed cohort; do not assert exactly zero unless constructed/tested. Include covariance formula in optional developer notes, not main narration.

## Acceptance criteria

- [ ] Deterministic data/assignments and rendered points generated from pure functions, no handpicked points; distinguish standardized score units from outcome error units.
- [ ] Include b=0, helpful b and harmful overcorrection; compare numeric Var from identity with direct variance; show mean unchanged for exact enumeration or explain Monte Carlo error if sampled.
- [ ] Label oracle coefficient unavailable in real trial; error only visible in constructed world; same axes, both directions shown.
- [ ] Render standalone scene in preview and final quality using shared runner. Provide at least one frame per major reveal, visual inspection, measured cue/audio timings, and numeric test evidence where applicable.
- [ ] Confirm narration and captions match; check signs, units, safe-area layout, readability, contrast, and intentional hold before answer. Record any deviation from storyboard and rationale in QA log.
- [ ] End state supports CA-08; no unplanned jump in card identity, color or axis conventions.

## Deliverable

Scene code, final script/beat manifest, audio/caption segments, preview/final render, evidence of passing criteria. Mark complete only after integration into master build and review; no independent publication.
