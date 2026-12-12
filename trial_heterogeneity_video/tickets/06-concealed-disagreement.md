# TH-06 — Two negative trials can actually disagree

Status: specification / not implemented. Parent: [TH-00](00-master.md). Nominal 65 seconds; adapt to actual narration. Dependencies: TH-05 direct-contrast component.

## Learning objective

Prove converse: same significance decisions can hide evidence for different underlying effects.

## Beat storyboard and narration

Use the master fixture, visual grammar and timing/QA contract. Each beat is a visual reasoning operation; timing windows are planning guides, not fixed subtitle offsets. Narration below is the starting spoken script and caption source, split into readable cues after alignment. Do not add tangential statistical material. Keep subtitle-safe space, question pauses and logical continuity.

### Beat 1 (0–13 s)

**Visual / action:** Present two new synthetic trials C,D, each p=.072. Show 'both nonsignificant'; ask if concordant. Reveal C=-4.5, D=+4.5 pp, both SE=2.5, CIs [-9.4,.4],[-.4,9.4].

**Narration:** Now consider two different trials, both conventionally called negative. Would counting their decisions make them look consistent? Look at the estimated effects.

### Beat 2 (13–31 s)

**Visual / action:** Same mortality-effect axis. Reveal connecting bracket of length 9 pp. Briefly mark overlapping CI region near zero, not as test.

**Narration:** One estimates a four-and-a-half point reduction in mortality. The other estimates an increase of the same magnitude. Their intervals even overlap slightly. But the two estimates are nine percentage points apart.

### Beat 3 (31–49 s)

**Visual / action:** Transform to direct-contrast D-C, SE=sqrt(12.5)=3.5355, CI [2.07,15.93] pp and p≈.011 if shown. Mark zero-equal-effect reference. Keep direction clear.

**Narration:** Comparing them directly, the uncertainty in the difference is about three and a half points. The ninety-five percent interval for that difference runs from about two to sixteen. These results are difficult to reconcile with equal effects, under our assumptions.

### Beat 4 (49–65 s)

**Visual / action:** Return A/B and C/D as compact 2-row comparison: different labels/0 pp versus same labels/9 pp. No red/green.

**Narration:** Vote counting can manufacture apparent disagreement where there is no observed difference. It can also conceal evidence of disagreement. The labels are not the scientific comparison.


## Critical review / failure modes

Keep attention on direct effect difference; avoid turning into a lecture about interaction tests or multiple testing.

## Acceptance criteria

- [ ] Numerical direct-contrast CI and individual p/CI verified; overlap visible ([-.4,.4]); no clipping.
- [ ] No assertion each trial establishes benefit or harm; no conflation of direct contrast with intervention effect.
- [ ] No rule of CI overlap; no claim differences must be biological. Present both counterexamples clearly.
- [ ] Render standalone preview and final quality; inspect major reveal frames and transitions; save frame/timecode evidence and numerical test outputs where relevant.
- [ ] Narration and captions match, timing and readability verified; no overlapping objects, unexplained sign/scale changes or answers revealed before question pause.
- [ ] End state supports TH-07. Log deviations, fixes and actual duration; no extra scene or unsupported empirical claims.

## Deliverable

Scene code, final beat script, audio/caption segments, preview/final render and QA evidence. Mark complete only when integrated into master assembly and all relevant gates pass.
