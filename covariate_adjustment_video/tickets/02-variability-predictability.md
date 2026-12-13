# CA-02 — Variability is not the same as unpredictability

Status: specification / not implemented. Parent: [CA-00](00-master.md). Target duration: 65 seconds (nominal, adapt to measured narration). Dependencies: 01. Use shared fixture, style, caption/audio pipeline and QA gates from CA-00.

## Learning objective

Show the same raw follow-up data becoming predictable once identities and baseline are revealed.

## Scene contract and storyboard

Treat each row as a beat, not a static slide. Timing ranges are indicative; align final cues to measured audio and preserve question pauses. Quoted text is the proposed narration and subtitle source; split at natural phrase boundaries, do not display a wall of text. Keep a clean frame in the caption-safe area. Use original Manim primitives, visual state continuity and direct labels; no generic slide transitions.

### Beat 1 (0–12 s)

**Visual / action:** On Hgb axis, show only four follow-up no-intervention measurements for an illustrative separate stability vignette (not the trial's potential outcomes); use e.g. baseline [7.0,7.5,8.0,8.5], end [7.05,7.55,7.95,8.45] and no intervention. Use unnamed IDs.

**Narration:** Is hemoglobin highly variable? Across a group of patients, it can be. Just look at these four measurements.

### Beat 2 (12–28 s)

**Visual / action:** Reveal baseline points and intermediate trajectories, connecting each patient to its own endpoint. Hold before connecting.

**Narration:** But what if we know each patient's earlier measurements? In stable patients over a short interval, those measurements may be quite informative. The range of follow-up values has not changed. Our ability to predict them has.

### Beat 3 (28–49 s)

**Visual / action:** Morph to side-by-side absolute Hgb and observed minus baseline. Use identical 2 g/dL vertical spans and tick spacing; absolute vs residual axes explicitly labeled, zero on residual. Connect endpoints to residual offsets without changing point identities.

**Narration:** Subtract each patient's baseline value. Much of the spread disappears from this representation. The original measurements are unchanged. We are accounting for a predictable part of the variation, not changing biology.

### Beat 4 (49–65 s)

**Visual / action:** Display 'Variable ≠ unpredictable'; transition to baseline cards A–D, dropping vignette data.

**Narration:** Some outcomes are difficult to predict even if we know a lot about the patient. Others vary widely but are easy to predict. That difference will matter when we estimate a treatment effect.


## Critical review / failure modes

Show individuals, not bell curves. This is a representation of outcome variation, not yet the estimator sampling distribution. Do not make apparent narrowing through zoom.

## Acceptance criteria

- [ ] Same raw values/units through transform; residuals computed from displayed baseline, scale not rescaled.
- [ ] Separate vignette explicitly marked from subsequent trial (no premature reveal of actual Y(0)).
- [ ] No claim that within-person and between-person variance are universally separable by simple subtraction; endpoint and residual label visible.
- [ ] Render standalone scene in preview and final quality using shared runner. Provide at least one frame per major reveal, visual inspection, measured cue/audio timings, and numeric test evidence where applicable.
- [ ] Confirm narration and captions match; check signs, units, safe-area layout, readability, contrast, and intentional hold before answer. Record any deviation from storyboard and rationale in QA log.
- [ ] End state supports CA-03; no unplanned jump in card identity, color or axis conventions.

## Deliverable

Scene code, final script/beat manifest, audio/caption segments, preview/final render, evidence of passing criteria. Mark complete only after integration into master build and review; no independent publication.
