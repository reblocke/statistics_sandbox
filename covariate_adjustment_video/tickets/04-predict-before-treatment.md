# CA-04 — Can we predict the difference before treatment?

Status: specification / not implemented. Parent: [CA-00](00-master.md). Target duration: 85 seconds (nominal, adapt to measured narration). Dependencies: 03. Use shared fixture, style, caption/audio pipeline and QA gates from CA-00.

## Learning objective

Establish observed-minus-predicted comparison, while preserving the randomized control group.

## Scene contract and storyboard

Treat each row as a beat, not a static slide. Timing ranges are indicative; align final cues to measured audio and preserve question pauses. Quoted text is the proposed narration and subtitle source; split at natural phrase boundaries, do not display a wall of text. Keep a clean frame in the caption-safe area. Use original Manim primitives, visual state continuity and direct labels; no generic slide transitions.

### Beat 1 (0–16 s)

**Visual / action:** Keep AB/CD panels and baseline means. Add forecast row labeled 'predicted Hgb if untreated (baseline as forecast)'. D_m=-1.0; outcomes hidden. Pause.

**Narration:** Suppose we use baseline hemoglobin as a simple forecast of follow-up hemoglobin without treatment. Which group should have a higher value if the intervention did nothing? The control group, by about one gram per deciliter.

### Beat 2 (16–35 s)

**Visual / action:** Reveal observed Y only: A 8.1, B 8.3, C 8.2, D 8.4. Show means 8.20/8.30, U=-0.10. Question then hold.

**Narration:** Now we observe the outcome. The treatment group's average is eight point two; the control group's is eight point three. The crude difference is negative. Does that mean the intervention lowers hemoglobin?

### Beat 3 (35–55 s)

**Visual / action:** Compute residual per arm +0.95/+0.05; animate observed minus predicted difference as number-line interval from -1.0 to -0.1; show +0.9.

**Narration:** The treatment group did almost a gram better than its forecast. The control group did only slightly better. Comparing these deviations between the randomized groups gives a positive effect of zero point nine grams per deciliter.

### Beat 4 (55–72 s)

**Visual / action:** Show U - D_m = -0.1 - (-1.0)=+0.9; keep predicted dashed and observed solid.

**Narration:** We have not substituted the forecast for a randomized control group. We still compare both groups. We simply account for a difference that was predictable before treatment.

### Beat 5 (72–85 s)

**Visual / action:** Freeze result, then question 'What if the prediction is wrong?'

**Narration:** This feels reasonable. But perhaps our forecast is wrong. Why should subtracting its difference be legitimate?


## Critical review / failure modes

Do not say adjustment proves the true effect is 0.9. It is an estimate. Do not show true effect or other potential outcomes yet.

## Acceptance criteria

- [ ] Exact means, residuals, subtraction and signs from fixture; no counterfactual reveal.
- [ ] Number-line length .9 on shared scale; no shifting goalposts; explicit g/dL.
- [ ] Narration distinguishes forecasts from observed outcomes and from causal before-after changes.
- [ ] Render standalone scene in preview and final quality using shared runner. Provide at least one frame per major reveal, visual inspection, measured cue/audio timings, and numeric test evidence where applicable.
- [ ] Confirm narration and captions match; check signs, units, safe-area layout, readability, contrast, and intentional hold before answer. Record any deviation from storyboard and rationale in QA log.
- [ ] End state supports CA-05; no unplanned jump in card identity, color or axis conventions.

## Deliverable

Scene code, final script/beat manifest, audio/caption segments, preview/final render, evidence of passing criteria. Mark complete only after integration into master build and review; no independent publication.
