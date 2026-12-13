# NI-01 — You can test almost any hypothesis

Status: specification / not implemented. Parent: [NI-00](00-master.md). Nominal 60 seconds; adapt to measured narration. Dependencies: Shared fixed-result fixture and DifferenceAxis; establishes visual object for NI-02/03/08/10.

## Learning objective

Make the viewer identify the relevance problem before hearing noninferiority.

## Beat storyboard and narration

Use master fixtures, visual grammar, caption-safe layout and measured audio timing. Each beat is a visual reasoning operation, not a separate slide. Timing windows are indicative; align final speech and reveals to actual audio. Split draft narration into readable cues, preserve question pauses, no extra methods.

### Beat 1 (0–13 s)

**Visual / action:** Draw one excess mortality axis (new minus standard, pp), reveal +2.0 and 95% CI [+0.5,+3.5]; identify synthetic trial.

**Narration:** Imagine a trial comparing two treatments. The new treatment increases estimated mortality by two percentage points. The confidence interval ranges from half a point to three and a half.

### Beat 2 (13–30 s)

**Visual / action:** Draw a neutral candidate boundary +3, shade composite null to right; replace with +5, then +8. CI motionless. Hold 3 seconds for audience prediction.

**Narration:** We could test whether the treatment increases mortality by at least three points. Or at least five. Or at least eight. Which hypotheses can we reject?

### Beat 3 (30–47 s)

**Visual / action:** Reveal three decisions: 3 not excluded; 5 and 8 excluded at one-sided .025. Optional exact p labels secondary, never p=0. No green success labels.

**Narration:** We cannot exclude an increase of three points. We can exclude increases of five or eight at the chosen error threshold. But which exclusion matters?

### Beat 4 (47–60 s)

**Visual / action:** Hold fixed CI and guides, fade verdicts. Text: Why this hypothesis?

**Narration:** A statistical test can tell us how incompatible data are with a hypothesis, under its assumptions. It cannot tell us whether the hypothesis is worth testing. That requires a reason outside the test.

## Critical review / failure modes

Do not introduce NI terminology before the question/reveal. No probability-of-hypothesis interpretation or logical impossibility outside CI. No clinical acceptability verdict.

## Acceptance criteria

- [ ] CI/axis invariant across all boundaries; null shading right; 3/5/8 decisions match master.
- [ ] Audience can explain why distant boundaries are easier to reject without being more informative.
- [ ] Opening result identified as estimator-level synthetic fixture, not planning case.
- [ ] Render standalone preview and final quality; inspect major reveal frames/transitions; save timecode/frame evidence and relevant numeric tests.
- [ ] Verify narration/subtitles, measured timing, signs/units, question pauses, legible contrast/labels and no caption overlap.
- [ ] Verify continuity with adjacent chapter; log deviations, corrections, rerenders, actual duration and unresolved issues.

## Deliverable

Scene code, final script/beat manifest, audio/caption segments, preview/final render and QA evidence. Mark complete only after integration and relevant master gates pass. No independent publication.
