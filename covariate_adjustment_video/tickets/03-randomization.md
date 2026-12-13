# CA-03 — Randomization does not make groups identical

Status: specification / not implemented. Parent: [CA-00](00-master.md). Target duration: 70 seconds (nominal, adapt to measured narration). Dependencies: 02; canonical fixture. Use shared fixture, style, caption/audio pipeline and QA gates from CA-00.

## Learning objective

The audience understands realized imbalance can occur under fair assignment.

## Scene contract and storyboard

Treat each row as a beat, not a static slide. Timing ranges are indicative; align final cues to measured audio and preserve question pauses. Quoted text is the proposed narration and subtitle source; split at natural phrase boundaries, do not display a wall of text. Keep a clean frame in the caption-safe area. Use original Manim primitives, visual state continuity and direct labels; no generic slide transitions.

### Beat 1 (0–15 s)

**Visual / action:** Show permanent A–D patient cards with fixed baseline Hgb 7.0, 7.5, 8.0, 8.5; two empty arm panels. Define treated minus control and two per arm.

**Narration:** Now consider four hypothetical patients. Their starting hemoglobin values range from seven to eight point five. We will assign two to treatment and two to control, with every pair equally likely.

### Beat 2 (15–32 s)

**Visual / action:** Move AB to treatment, CD control. Mean labels 7.25/8.25; contrast -1.0. Ask 'Has randomization failed?' hold 3 s.

**Narration:** Suppose the first two patients are assigned to treatment. Before anyone is treated, the treatment group already has a hemoglobin one gram per deciliter lower than the control group. Has randomization failed?

### Beat 3 (32–52 s)

**Visual / action:** Show AD/BC balanced (7.75/7.75) then CD/AB reverse (8.25/7.25). Animate card moves, preserve baseline tags; no post-treatment outcomes.

**Narration:** No. Another equally possible allocation produces equal means. Yet another reverses the difference. All are legitimate outcomes of the same assignment procedure.

### Beat 4 (52–70 s)

**Visual / action:** Restore AB/CD; show 'Fair assignment ≠ identical groups'.

**Narration:** Randomization gives neither group a systematic advantage before treatment. It does not promise that the groups in this particular trial will be identical. A fair procedure can produce an unfortunate allocation.


## Critical review / failure modes

Distinguish design from realized allocation. Avoid implying adjustment is needed only after imbalance is detected.

## Acceptance criteria

- [ ] Exactly 2 patients per arm, no duplication, baseline unchanged; contrasts -1,0,+1 verified.
- [ ] No baseline balance hypothesis tests or post-assignment exclusions.
- [ ] End with AB/CD preserved for CA-04.
- [ ] Render standalone scene in preview and final quality using shared runner. Provide at least one frame per major reveal, visual inspection, measured cue/audio timings, and numeric test evidence where applicable.
- [ ] Confirm narration and captions match; check signs, units, safe-area layout, readability, contrast, and intentional hold before answer. Record any deviation from storyboard and rationale in QA log.
- [ ] End state supports CA-04; no unplanned jump in card identity, color or axis conventions.

## Deliverable

Scene code, final script/beat manifest, audio/caption segments, preview/final render, evidence of passing criteria. Mark complete only after integration into master build and review; no independent publication.
