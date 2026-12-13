# CA-11 — Does adjustment compromise randomization?

Status: specification / not implemented. Parent: [CA-00](00-master.md). Target duration: 80 seconds (nominal, adapt to measured narration). Dependencies: 06–10. Use shared fixture, style, caption/audio pipeline and QA gates from CA-00.

## Learning objective

Resolve strongest objections: models assist randomized estimation rather than establish its causal identification.

## Scene contract and storyboard

Treat each row as a beat, not a static slide. Timing ranges are indicative; align final cues to measured audio and preserve question pauses. Quoted text is the proposed narration and subtitle source; split at natural phrase boundaries, do not display a wall of text. Keep a clean frame in the caption-safe area. Use original Manim primitives, visual state continuity and direct labels; no generic slide transitions.

### Beat 1 (0–18 s)

**Visual / action:** Two pathways: observational nonrandom assignment → identification assumptions/control confounding → causal claim; randomized assignment → identified assignment contrast (ideal design) → optional efficiency adjustment.

**Narration:** In an observational study, we may need a model and assumptions about confounding to identify a causal effect. An incorrect assumption can invalidate the causal comparison. In an ideal randomized trial, the assignment mechanism provides the basis for that comparison.

### Beat 2 (18–40 s)

**Visual / action:** Highlight randomized pathway and fixed D_m; show small warning 'fixed score and coefficient'.

**Narration:** Our example did not require a correct outcome model for unbiasedness. A bad fixed score may waste precision. That is a different problem. More flexible regression estimators fitted within a trial can also have rigorous guarantees, but those require appropriate methods. Our exact proof does not apply to every fitted model.

### Beat 3 (40–63 s)

**Visual / action:** Reveal four safeguards one at a time, baseline only; prespecified strategy; same target; valid design-aware uncertainty. Visual timeline contrasts safe pre-randomization inputs and excluded downstream variables.

**Narration:** Use information determined before randomization. Specify the adjustment strategy before seeing comparative outcomes. Preserve the estimand and the randomized comparison. Use uncertainty estimates appropriate to the design and estimator.

### Beat 4 (63–80 s)

**Visual / action:** Show cautions weak predictors, overfit, small samples, missing data; finish with shared randomized pathway.

**Narration:** Adjustment is not automatically an improvement. Weak predictors, overfitting, small samples and missing data can matter. The objective is to use informative baseline variables rigorously, not to search for a result we like.


## Critical review / failure modes

Avoid blanket statement all observational models invalidate causal inference or all pre-treatment adjustments are safe; context is ideal complete RCT and appropriate estimators.

## Acceptance criteria

- [ ] Four safeguards clear in voice/captions; post-assignment variable exclusion qualified to this baseline-adjustment task.
- [ ] Distinction between exact fixed-score proof and design-based/asymptotic guarantees for suitable fitted estimators; no universal exact OLS claim.
- [ ] No change of estimand, no claim randomization fixes loss to follow-up/interference.
- [ ] Render standalone scene in preview and final quality using shared runner. Provide at least one frame per major reveal, visual inspection, measured cue/audio timings, and numeric test evidence where applicable.
- [ ] Confirm narration and captions match; check signs, units, safe-area layout, readability, contrast, and intentional hold before answer. Record any deviation from storyboard and rationale in QA log.
- [ ] End state supports CA-12; no unplanned jump in card identity, color or axis conventions.

## Deliverable

Scene code, final script/beat manifest, audio/caption segments, preview/final render, evidence of passing criteria. Mark complete only after integration into master build and review; no independent publication.
