# NI-03 — Noninferiority is a test with a movable boundary

Status: specification / not implemented. Parent: [NI-00](00-master.md). Nominal 60 seconds; adapt to measured narration. Dependencies: NI-01/02; fixed CI.

## Learning objective

Change the verdict without changing the evidence; show the pragmatic implication of the label.

## Beat storyboard and narration

Use master fixtures, visual grammar, caption-safe layout and measured audio timing. Each beat is a visual reasoning operation, not a separate slide. Timing windows are indicative; align final speech and reveals to actual audio. Split draft narration into readable cues, preserve question pauses, no extra methods.

### Beat 1 (0–15 s)

**Visual / action:** Restore CI, add +5 dashed amber margin, null theta >= +5 pp. Upper limit +3.5 left of margin.

**Narration:** Here is the original result. Suppose the authors choose a noninferiority margin of five percentage points. They test whether the new treatment increases mortality by at least five points.

### Beat 2 (15–28 s)

**Visual / action:** Reveal NI criterion met and nominal evidence of higher mortality side by side, pause to reconcile.

**Narration:** The upper confidence limit is below five. The noninferiority test succeeds. Yet the same interval lies above zero. The result is also evidence of higher mortality.

### Beat 3 (28–45 s)

**Visual / action:** Move only margin from 5 to 3 to 8, then 3.5. Keep point and endpoints pixel-fixed. Label sensitivity exercise; boundary equality explicit.

**Narration:** Change the margin. At three points noninferiority is not established. At eight it is established. Nothing about the observed data has changed.

### Beat 4 (45–60 s)

**Visual / action:** Remove verdict; leave CI and question 'Why is that loss acceptable?'

**Narration:** With a matching confidence interval, the test classifies evidence we already have. Prespecification can protect the error rate. It does not justify the classification as a clinical conclusion.

## Critical review / failure modes

No post hoc margin choice endorsed; no NI=equal, failure=proven inferior relative to margin, or safe status. Nominal evidence of higher mortality is not a separate prespecified superiority claim.

## Acceptance criteria

- [ ] Strict U<delta: 3 and 3.5 not met, 5 and 8 met. Equality handled at full precision.
- [ ] CI excludes zero in harmful direction; coexistence not paradoxical.
- [ ] Frame-level geometry check verifies only margin and corresponding annotation change.
- [ ] Render standalone preview and final quality; inspect major reveal frames/transitions; save timecode/frame evidence and relevant numeric tests.
- [ ] Verify narration/subtitles, measured timing, signs/units, question pauses, legible contrast/labels and no caption overlap.
- [ ] Verify continuity with adjacent chapter; log deviations, corrections, rerenders, actual duration and unresolved issues.

## Deliverable

Scene code, final script/beat manifest, audio/caption segments, preview/final render and QA evidence. Mark complete only after integration and relevant master gates pass. No independent publication.
