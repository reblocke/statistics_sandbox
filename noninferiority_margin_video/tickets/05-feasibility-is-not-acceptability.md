# NI-05 — The sample size cannot justify the clinical margin

Status: specification / not implemented. Parent: [NI-00](00-master.md). Nominal 100 seconds; adapt to measured narration. Dependencies: NI-03; shared pure design math; feeds NI-09.

## Learning objective

Expose reverse-engineered margins and explain NI versus superiority planning distance.

## Beat storyboard and narration

Use master fixtures, visual grammar, caption-safe layout and measured audio timing. Each beat is a visual reasoning operation, not a separate slide. Timing windows are indicative; align final speech and reveals to actual audio. Split draft narration into readable cues, preserve question pauses, no extra methods.

### Beat 1 (0–18 s)

**Visual / action:** Independent planning world: both anticipated mortality 10%, n=1000/arm. Draw normal sampling distribution centered at assumed d=0 and separate anticipated CI half-width ±2.63. Label planning, not observed fixture.

**Narration:** Imagine we can recruit a thousand participants per group and expect ten percent mortality in each. We can estimate expected precision: a confidence interval extending about two point six points on either side of an estimate.

### Beat 2 (18–36 s)

**Visual / action:** Separate panel margin delta≈4.35, 90% power, alpha=.025. Estimator rejection cutoff delta−zSE; shaded sampling mass to left 90%, not CI probability.

**Narration:** If we insist on ninety percent power to demonstrate noninferiority, we can work backward. With this sample size and assumed true difference zero, the margin would need to be about four point three five points.

### Beat 3 (36–55 s)

**Visual / action:** Change only n 1000→250→4000→1000; fixed risks, d, preferences, alpha/power; sampling width and reverse margin move 4.35→8.70→2.17→4.35, h 2.63→5.26→1.31→2.63. Fixed scale.

**Narration:** With only two hundred and fifty per group the margin needed for the same power is nearly nine points. With four thousand it is just over two. Have patients changed what they are willing to sacrifice?

### Beat 4 (55–75 s)

**Visual / action:** Two distance diagrams: superiority hypothesized benefit below zero to null zero; NI d=0 to delta=5; move d→+2 while holding margin/variance proxy fixed; gap 5→3; n 757→2102/arm.

**Narration:** Superiority is often powered to detect a hypothesized benefit against zero. Noninferiority is often powered under equal efficacy to exclude a specified loss. If we expect a loss instead, the gap shrinks and required sample grows.

### Beat 5 (75–100 s)

**Visual / action:** Two sequences: meaningful threshold → needed information → n; available n → achievable precision → invented clinical acceptability. Cross out last arrow only.

**Narration:** Resources determine what we can estimate and how precisely. They do not determine what mortality penalty is acceptable. Choosing a margin because the study can pass it reverses the logic. Prespecifying it may protect statistical inference, but cannot repair the clinical rationale.

## Critical review / failure modes

No conflation of sampling distribution and CI, observed result and design case, half-width and margin. No post hoc power. Fixed approximate variance explicitly stated when d changes; 90% power impossible at d>=delta.

## Acceptance criteria

- [ ] n=250/1000/4000: h 5.2591/2.6296/1.3148, reverse margin 8.6979/4.3489/2.1745 pp; calculated power .9 at full precision.
- [ ] At delta=5 d=0→2, approximate n=757→2102/arm, fixed variance proxy.
- [ ] Viewer can explain why n→precision is valid but precision→acceptability is unjustified; distribution normalized and axis stable.
- [ ] Render standalone preview and final quality; inspect major reveal frames/transitions; save timecode/frame evidence and relevant numeric tests.
- [ ] Verify narration/subtitles, measured timing, signs/units, question pauses, legible contrast/labels and no caption overlap.
- [ ] Verify continuity with adjacent chapter; log deviations, corrections, rerenders, actual duration and unresolved issues.

## Deliverable

Scene code, final script/beat manifest, audio/caption segments, preview/final render and QA evidence. Mark complete only after integration and relevant master gates pass. No independent publication.
