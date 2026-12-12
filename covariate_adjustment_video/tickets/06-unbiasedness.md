# CA-06 — Subtracting zero, on average

Status: specification / not implemented. Parent: [CA-00](00-master.md). Target duration: 85 seconds (nominal, adapt to measured narration). Dependencies: 05. Use shared fixture, style, caption/audio pipeline and QA gates from CA-00.

## Learning objective

Exact control-variate proof with minimal notation; same estimand before and after.

## Scene contract and storyboard

Treat each row as a beat, not a static slide. Timing ranges are indicative; align final cues to measured audio and preserve question pauses. Quoted text is the proposed narration and subtitle source; split at natural phrase boundaries, do not display a wall of text. Keep a clean frame in the caption-safe area. Use original Manim primitives, visual state continuity and direct labels; no generic slide transitions.

### Beat 1 (0–17 s)

**Visual / action:** Display U as observed contrast, annotation E_A[U]=Δ (average assignment effect among same four patients). Keep D_m on separate line, annotation E_A[D_m]=0.

**Narration:** The usual difference in observed group means is unbiased under complete randomization. Across the possible assignments it averages to the true average treatment effect for these patients. Our baseline prediction difference averages to zero.

### Beat 2 (17–36 s)

**Visual / action:** Bring U and D_m into V=U-D_m; animate expected values as labels beneath respective terms. Ask what expected V is; 3 s hold.

**Narration:** What if we subtract the predicted difference from the observed difference? We have changed the estimator. Have we changed its expected value?

### Beat 3 (36–58 s)

**Visual / action:** Transform matching colored terms into E_A[V]=E_A[U]-E_A[D_m]=Δ-0=Δ. Keep equality visible for several seconds.

**Narration:** An estimator that is right on average, minus something that is zero on average, is still right on average. We have not made a new assumption about how the prediction model describes the world. The cancellation comes from the experiment itself.

### Beat 4 (58–75 s)

**Visual / action:** Show V_b=U-bD_m; b fixed badge, optional b=1 example; note exact for fixed scores and fixed b, not arbitrary fitted regression.

**Narration:** We could subtract any fixed multiple of this baseline difference. That would still be unbiased. This is not a claim that every regression adjustment has exact finite-sample unbiasedness. It is a constructive example of why valid adjustment is possible.

### Beat 5 (75–85 s)

**Visual / action:** End 'Unbiasedness ≠ precision'.

**Narration:** We have established legitimacy. We have not yet established that the adjusted estimator is any better. That is the next question.


## Critical review / failure modes

The slide must not be a black-box appeal to a regression model. Keep equation readable while caption is visible. Avoid implying 'unbiased' means correct for a single experiment.

## Acceptance criteria

- [ ] Notation consistent; E is over assignments, not outcome probability or repeated patient recruitment; Δ fixed cohort ATE.
- [ ] Proof appears term-by-term; no assumption of constant treatment effect for unbiasedness; full follow-up/consistency/no interference stated on-screen compactly or in spoken note.
- [ ] Fixed-score/fixed-b boundary unmistakable; no claim arbitrary fitted adjustment exactly unbiased.
- [ ] Render standalone scene in preview and final quality using shared runner. Provide at least one frame per major reveal, visual inspection, measured cue/audio timings, and numeric test evidence where applicable.
- [ ] Confirm narration and captions match; check signs, units, safe-area layout, readability, contrast, and intentional hold before answer. Record any deviation from storyboard and rationale in QA log.
- [ ] End state supports CA-07; no unplanned jump in card identity, color or axis conventions.

## Deliverable

Scene code, final script/beat manifest, audio/caption segments, preview/final render, evidence of passing criteria. Mark complete only after integration into master build and review; no independent publication.
