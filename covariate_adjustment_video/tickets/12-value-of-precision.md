# CA-12 — What do we owe our trial participants?

Status: specification / not implemented. Parent: [CA-00](00-master.md). Target duration: 70 seconds (nominal, adapt to measured narration). Dependencies: 10–11. Use shared fixture, style, caption/audio pipeline and QA gates from CA-00.

## Learning objective

End with null-centered evidence; precision is scientifically valuable regardless of significance.

## Scene contract and storyboard

Treat each row as a beat, not a static slide. Timing ranges are indicative; align final cues to measured audio and preserve question pauses. Quoted text is the proposed narration and subtitle source; split at natural phrase boundaries, do not display a wall of text. Keep a clean frame in the caption-safe area. Use original Manim primitives, visual state continuity and direct labels; no generic slide transitions.

### Beat 1 (0–16 s)

**Visual / action:** Number line for mortality risk difference (treatment minus control); zero center; important benefit ≤-5 pp and harm ≥+5 pp; shade middle neutrally. Label thresholds hypothetical.

**Narration:** Imagine a mortality trial with an estimated effect of zero. Suppose we agree that a difference of five percentage points in either direction would be clinically important.

### Beat 2 (16–34 s)

**Visual / action:** Unadjusted CI [-6,+6] with endcaps; then adjusted CI [-4.2,+4.2], both center zero; same axis. Pause to compare.

**Narration:** Both analyses are statistically nonsignificant. The wider interval still includes important benefit and important harm. The narrower interval excludes effects of the specified important magnitude, given valid inference.

### Beat 3 (34–52 s)

**Visual / action:** Keep both intervals, highlight outer regions excluded by narrower interval. No success/failure colors.

**Narration:** We have not established that the effect is exactly zero. But we have learned something useful about how large the effect could plausibly be. That may help decide whether another trial is worth doing. Precision matters whether the treatment helps, harms, or does neither.

### Beat 4 (52–70 s)

**Visual / action:** Fade to three statements one at a time: 'Randomization protects the comparison.' 'Prognostic adjustment can reduce uncertainty.' 'Both help us learn what the treatment does.' Hold final frame.

**Narration:** Trial participants contribute information at a cost, sometimes at a risk. We owe them a rigorous analysis that uses that information well. Randomization protects the comparison. Prognostic adjustment can reduce uncertainty. Both help us learn what the treatment actually does.


## Critical review / failure modes

End on learning, not power or positive trials. Distinguish clinically chosen thresholds from observed confidence limits; inference requires valid coverage. No music or extra citation slide unless separately approved.

## Acceptance criteria

- [ ] CI positions [-6,+6],[-4.2,+4.2], thresholds ±5 pp, sign labels correct, both include zero.
- [ ] Hypothetical CIs not derived from 50% formula for mortality; no claim true zero, universal equivalence, or automatic abandonment.
- [ ] Final frame stable/readable for >=4 s; no 'significance achieved' celebration.
- [ ] Render standalone scene in preview and final quality using shared runner. Provide at least one frame per major reveal, visual inspection, measured cue/audio timings, and numeric test evidence where applicable.
- [ ] Confirm narration and captions match; check signs, units, safe-area layout, readability, contrast, and intentional hold before answer. Record any deviation from storyboard and rationale in QA log.
- [ ] End state supports final assembly; no unplanned jump in card identity, color or axis conventions.

## Deliverable

Scene code, final script/beat manifest, audio/caption segments, preview/final render, evidence of passing criteria. Mark complete only after integration into master build and review; no independent publication.
