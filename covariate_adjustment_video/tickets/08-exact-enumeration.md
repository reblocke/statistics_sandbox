# CA-08 — A complete randomized experiment, repeated every possible way

Status: specification / not implemented. Parent: [CA-00](00-master.md). Target duration: 125 seconds (nominal, adapt to measured narration). Dependencies: 03–07. Use shared fixture, style, caption/audio pipeline and QA gates from CA-00.

## Learning objective

Verify the entire theorem and precision gain by exhaustively enumerating toy trial.

## Scene contract and storyboard

Treat each row as a beat, not a static slide. Timing ranges are indicative; align final cues to measured audio and preserve question pauses. Quoted text is the proposed narration and subtitle source; split at natural phrase boundaries, do not display a wall of text. Keep a clean frame in the caption-safe area. Use original Manim primitives, visual state continuity and direct labels; no generic slide transitions.

### Beat 1 (0–22 s)

**Visual / action:** Reveal canonical full potential-outcome table for first time. Explicitly mark hypothetical omniscient view, actual trial reveals one outcome per patient. True Δ=+1.0.

**Narration:** Here is our complete hypothetical world. We know what every patient would experience with and without treatment. That is something we cannot observe in real life. We have designed the example so that the intervention raises every patient's hemoglobin by exactly one gram per deciliter.

### Beat 2 (22–42 s)

**Visual / action:** AB/CD first, render factual observed cells only for current assignment. Compute D=-1,U=-.1,V=.9. Drop paired points on stacked estimator axes with true effect reference at 1.

**Narration:** For the first allocation, we see only the treated outcomes for A and B and the control outcomes for C and D. The raw estimate is minus zero point one. The adjusted estimate is plus zero point nine.

### Beat 3 (42–77 s)

**Visual / action:** Step through CD, AC, BD, AD, BC (complement pairs). For each, cards move, observed cells highlight, compute contrasts, dots accumulate; label repeated dots with multiplicity or stack. Slow enough to follow, one calculation per allocation.

**Narration:** Now reverse the assignment. Then consider the other four possibilities. Each time we compare the outcomes of the two randomized groups, and each time subtract the baseline prediction difference. We keep the same patients, the same potential outcomes, and the same rule.

### Beat 4 (77–99 s)

**Visual / action:** Show all six estimates per estimator on same x-scale [-.5,2.5] g/dL, means both 1, SD .65 vs .18, optionally 92% toy variance reduction. No Gaussian curves.

**Narration:** Both averages equal the true effect. The unadjusted estimates are spread out. The adjusted estimates are much more concentrated around one. These are all the possible results, not a random sample of simulations.

### Beat 5 (99–115 s)

**Visual / action:** Highlight AC and BD (raw error .2, adjusted .3), AD/BC unchanged; explicitly identify two worse and two unchanged.

**Narration:** Did adjustment improve every individual estimate? No. In two allocations it moved the estimate a little farther from the truth. In two it changed nothing. The advantage is in the performance of the procedure across possible experiments.

### Beat 6 (115–125 s)

**Visual / action:** Leave both distributions and title 'Same experiment. More precise estimator.'

**Narration:** We have not changed the experiment. We have changed how efficiently we use the information it generated.


## Critical review / failure modes

This chapter is the core deliverable. Exact enumeration beats opaque Monte Carlo. Do not use smooth density curves for six outcomes or infer individual treatment effect homogeneity from real data.

## Acceptance criteria

- [ ] Numerical fixture from master, all 6 exactly equally weighted, no duplication, means and population variance/SD verified; true effect only revealed at this chapter.
- [ ] Each allocation reveals only assigned outcome on cards, omniscient table separately identified; counterfactual not used to compute U or V.
- [ ] Same axes/units and truth line; duplicate points stacked; AC/BD worsened examples correct. No empirical generalization of 92%.
- [ ] Render standalone scene in preview and final quality using shared runner. Provide at least one frame per major reveal, visual inspection, measured cue/audio timings, and numeric test evidence where applicable.
- [ ] Confirm narration and captions match; check signs, units, safe-area layout, readability, contrast, and intentional hold before answer. Record any deviation from storyboard and rationale in QA log.
- [ ] End state supports CA-09; no unplanned jump in card identity, color or axis conventions.

## Deliverable

Scene code, final script/beat manifest, audio/caption segments, preview/final render, evidence of passing criteria. Mark complete only after integration into master build and review; no independent publication.
