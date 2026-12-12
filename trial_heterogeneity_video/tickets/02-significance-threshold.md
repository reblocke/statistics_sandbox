# TH-02 — A decision threshold is not a scientific discontinuity

Status: specification / not implemented. Parent: [TH-00](00-master.md). Nominal 50 seconds; adapt to actual narration. Dependencies: TH-01; same axis and dot.

## Learning objective

Show a categorical reporting change produced by a tiny continuous precision change.

## Beat storyboard and narration

Use the master fixture, visual grammar and timing/QA contract. Each beat is a visual reasoning operation; timing windows are planning guides, not fixed subtitle offsets. Narration below is the starting spoken script and caption source, split into readable cues after alignment. Do not add tangential statistical material. Keep subtitle-safe space, question pauses and logical continuity.

### Beat 1 (0–13 s)

**Visual / action:** Collapse two forest rows to one; hold estimate -5 pp fixed. Start SE=2.0 and move toward 2.54. Show continuous CI and p readout computed from SE.

**Narration:** Keep the treatment estimate fixed. Suppose we make it slightly less precise. The confidence interval widens and the p-value increases. The estimate itself does not move.

### Beat 2 (13–30 s)

**Visual / action:** Slow motion through SE 2.54 → 2.56 (upper end -0.0216 → +0.0176 pp; p .0490 → .0508). Pause at cutoff; update label abruptly using unrounded p. Optional inset magnifies zero region, explicitly labeled as magnified and retains full axis.

**Narration:** Just before the interval touches zero, we call the result statistically significant. Just after, we call it nonsignificant. What changed about the treatment estimate? Nothing. The precision barely changed.

### Beat 3 (30–43 s)

**Visual / action:** Keep near-threshold frames side by side, if necessary; show fixed estimate, near-identical CI, opposite decisions. No red/green celebration.

**Narration:** A prespecified threshold can be useful for making a decision. But it does not create a discontinuity in the scientific evidence. That discontinuity comes from how we classify the result.

### Beat 4 (43–50 s)

**Visual / action:** Transition to a trial-protocol icon, not a new topic.

**Narration:** The category changed much more than the information did.


## Critical review / failure modes

This is a controlled what-if about estimator precision, not a literal change to an already collected dataset. Avoid a generic critique of NHST.

## Acceptance criteria

- [ ] Sweep recomputes p and endpoints from same unrounded SE; exact threshold 5/z_.975, not rounded label. Check endpoints at 2.54 and 2.56.
- [ ] Dot and main axis remain fixed. Zoom, if used, visibly labeled; no misleading change in scale.
- [ ] No claim p=.05 has no legitimate decision role; no implication that two classifications are equally precise.
- [ ] Render standalone preview and final quality; inspect major reveal frames and transitions; save frame/timecode evidence and numerical test outputs where relevant.
- [ ] Narration and captions match, timing and readability verified; no overlapping objects, unexplained sign/scale changes or answers revealed before question pause.
- [ ] End state supports TH-03. Log deviations, fixes and actual duration; no extra scene or unsupported empirical claims.

## Deliverable

Scene code, final beat script, audio/caption segments, preview/final render and QA evidence. Mark complete only when integrated into master assembly and all relevant gates pass.
