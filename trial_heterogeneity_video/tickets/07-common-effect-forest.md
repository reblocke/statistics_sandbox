# TH-07 — What should a forest plot look like if every trial estimates the same effect?

Status: specification / not implemented. Parent: [TH-00](00-master.md). Nominal 65 seconds; adapt to actual narration. Dependencies: TH-03/06; canonical five-study collection A feeds TH-08.

## Learning objective

Change the reference from the no-effect line to a fitted common estimate and expected dispersion.

## Beat storyboard and narration

Use the master fixture, visual grammar and timing/QA contract. Each beat is a visual reasoning operation; timing windows are planning guides, not fixed subtitle offsets. Narration below is the starting spoken script and caption source, split into readable cues after alignment. Do not add tangential statistical material. Keep subtitle-safe space, question pauses and logical continuity.

### Beat 1 (0–18 s)

**Visual / action:** Construct five fixed, illustrative study rows in order [-8,-6,-5,-4,-2] pp, SE 2.5 each. Label as deliberately chosen rounded example, not a randomly sampled simulation or real trials. All rows drawn on same axis. Show zero and significance labels.

**Narration:** Imagine five trials of the same treatment. They give different estimates. Three reject the null in favor of benefit; two do not. Does this establish that their treatment effects differ?

### Beat 2 (18–35 s)

**Visual / action:** Fade labels; deemphasize but retain zero. Reveal equal-weight mean -5 pp (inverse-variance mean because SEs equal); draw teal reference line. Show dots' offsets from that line, not their CI crossings.

**Narration:** Suppose these trials estimate one common effect. Our best estimate of it in this simplified example is minus five percentage points. Instead of looking at which intervals cross zero, look at how far the estimates are from that common estimate.

### Beat 3 (35–53 s)

**Visual / action:** Animate an SE ruler of 2.5 pp next to 3 pp farthest residual; explain CI half-width 4.9 vs SE 2.5. Keep pooled line estimated, not known truth. Brief connection to TH-03 sampling model.

**Narration:** Each estimate has a standard error of two and a half percentage points. We expect some variation even if the underlying effect never changes. The width of each interval tells us something about the variability we should anticipate.

### Beat 4 (53–65 s)

**Visual / action:** Freeze collection A for TH-08. Ask 'How surprising is this spread?'

**Narration:** The question is no longer whether the forest plot varies. It is whether it varies more than we expect.


## Critical review / failure modes

Do not add pooled CI, meta-analysis estimator methods, or another forest plot dataset. This scene sets up one controlled comparison.

## Acceptance criteria

- [ ] Collection A order, mean, intervals, 3/2 vote count exactly verified; same plot recreated at TH-08.
- [ ] Explicitly label common estimate as fitted, not true known effect; no comparison of CI overlap with pooled line as test.
- [ ] Selected pedagogical fixture clearly labeled; separate from RNG-generated scene TH-03.
- [ ] Render standalone preview and final quality; inspect major reveal frames and transitions; save frame/timecode evidence and numerical test outputs where relevant.
- [ ] Narration and captions match, timing and readability verified; no overlapping objects, unexplained sign/scale changes or answers revealed before question pause.
- [ ] End state supports TH-08. Log deviations, fixes and actual duration; no extra scene or unsupported empirical claims.

## Deliverable

Scene code, final beat script, audio/caption segments, preview/final render and QA evidence. Mark complete only when integrated into master assembly and all relevant gates pass.
