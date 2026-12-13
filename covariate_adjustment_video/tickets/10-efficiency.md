# CA-10 — How much information can prediction recover?

Status: specification / not implemented. Parent: [CA-00](00-master.md). Target duration: 85 seconds (nominal, adapt to measured narration). Dependencies: 07–09. Use shared fixture, style, caption/audio pipeline and QA gates from CA-00.

## Learning objective

Translate predictive performance into variance, CI width and equivalent sample size, under explicit assumptions.

## Scene contract and storyboard

Treat each row as a beat, not a static slide. Timing ranges are indicative; align final cues to measured audio and preserve question pauses. Quoted text is the proposed narration and subtitle source; split at natural phrase boundaries, do not display a wall of text. Keep a clean frame in the caption-safe area. Use original Manim primitives, visual state continuity and direct labels; no generic slide transitions.

### Beat 1 (0–17 s)

**Visual / action:** Show stylized variance bar labeled 'within-arm outcome variance'; predictable and remaining pieces; ask what happens if 50% predictable.

**Narration:** Suppose our baseline information explains half of the variation in an outcome. How much could that matter for a trial? We will use a simple continuous-outcome example with equal group sizes and a common additive treatment effect.

### Beat 2 (17–38 s)

**Visual / action:** Animate R² 0,.25,.50. Remove predictable component from residual representation; maintain fixed bar scale. Separately show sampling distributions centered on same truth, normalized densities on common x/y scales or dot clouds.

**Narration:** The better the prediction, the less unexplained variation remains for the adjusted comparison. Under these simplifying conditions, explaining half the outcome variance can reduce the variance of the treatment effect estimator by half.

### Beat 3 (38–60 s)

**Visual / action:** Show variance ratios 1,.75,.5; SE ratios 1,.866,.707; equal-center CIs shrink accordingly. Explicitly label estimator sampling variance distinct from individual outcome variance.

**Narration:** That is not a fifty percent reduction in the standard error. The standard error is a square root of variance. At fifty percent explained, the interval is about twenty-nine percent narrower.

### Beat 4 (60–85 s)

**Visual / action:** Render patient count bars on same scale 1,000 adjusted versus 2,000 unadjusted (R²=.5). Keep conditional label, no reduction of real planned enrollment recommendation.

**Narration:** In this idealized setting, an adjusted trial of one thousand patients could have the same precision as an unadjusted trial of two thousand. The gain is not universal. But we routinely invest enormous effort in recruiting more patients. We should also ask how much reliable information we can obtain from those already enrolled.


## Critical review / failure modes

Avoid excessive numbers. Focus on 50% endpoint; formulas in notes. Exact toy gain from CA-08 not used as empirical input.

## Acceptance criteria

- [ ] R²=0/.25/.5 values, SE sqrt and N multiplier correct; final 1000 vs 2000, ~29.3% narrower.
- [ ] No unnormalized density or clipped tails; distinguish within-arm variation from estimator variance and CI width.
- [ ] Explicitly restrict relationship to simplified continuous additive case, not a quantitative claim for sepsis mortality.
- [ ] Render standalone scene in preview and final quality using shared runner. Provide at least one frame per major reveal, visual inspection, measured cue/audio timings, and numeric test evidence where applicable.
- [ ] Confirm narration and captions match; check signs, units, safe-area layout, readability, contrast, and intentional hold before answer. Record any deviation from storyboard and rationale in QA log.
- [ ] End state supports CA-11; no unplanned jump in card identity, color or axis conventions.

## Deliverable

Scene code, final script/beat manifest, audio/caption segments, preview/final render, evidence of passing criteria. Mark complete only after integration into master build and review; no independent publication.
