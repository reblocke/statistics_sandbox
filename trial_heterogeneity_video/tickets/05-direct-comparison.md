# TH-05 — Which hypothesis are we actually interested in?

Status: specification / not implemented. Parent: [TH-00](00-master.md). Nominal 70 seconds; adapt to actual narration. Dependencies: TH-01 shared A/B; feeds TH-06.

## Learning objective

Redirect the inferential comparison from each estimate versus zero to the difference between effects.

## Beat storyboard and narration

Use the master fixture, visual grammar and timing/QA contract. Each beat is a visual reasoning operation; timing windows are planning guides, not fixed subtitle offsets. Narration below is the starting spoken script and caption source, split into readable cues after alignment. Do not add tangential statistical material. Keep subtitle-safe space, question pauses and logical continuity.

### Beat 1 (0–18 s)

**Visual / action:** Restore A/B forest rows and zero line. Two arrows from each point to zero; label individual nulls theta_A=0, theta_B=0 (small notation, narration plain).

**Narration:** Return to our first two trials. Each p-value asks how compatible its own result is with an effect of zero, under the testing model. Neither p-value asks whether the effects in the two trials are different.

### Beat 2 (18–37 s)

**Visual / action:** Fade those arrows, highlight equal points; morph comparison into bracket D=estimate_B-estimate_A=0. Reveal target theta_B-theta_A. Use distinct axis labeled difference between trial effects; zero means equal effects here, not no treatment effect.

**Narration:** If we want to know whether the trials disagree, we need to compare their effects directly. The observed difference is zero. But both estimates are uncertain, so their difference is uncertain too.

### Beat 3 (37–56 s)

**Visual / action:** Show each SE (2,3 pp); combine independent variances 4+9=13, SE=sqrt(13)=3.61; 95% CI 0 ± 7.07 pp. Use concise visual: two variance squares add, or simple equation; do not add SEs. Show direct contrast CI with distinct axis.

**Narration:** For independent estimates, we add their variances. The uncertainty in the difference corresponds to a standard error of about three point six percentage points. A ninety-five percent interval extends from about minus seven to plus seven points.

### Beat 4 (56–70 s)

**Visual / action:** Hold direct contrast; annotate 'Observed difference = 0; meaningful differences remain possible.'

**Narration:** We have not proved that the underlying effects are equal. We have shown that different significance labels are not evidence that they differ. We cannot answer one scientific question by conducting two tests of another.


## Critical review / failure modes

Avoid making direct heterogeneity testing into another binary classification ritual. The uncertainty interval matters.

## Acceptance criteria

- [ ] Difference orientation B-A consistent throughout. CI ±7.0668 pp with z≈1.96; p=1 for direct equality null (optional display; not a verdict).
- [ ] Independent-estimate assumption stated; normal approximation clear; no inference from overlap of two CIs.
- [ ] Explicitly distinguish both zero reference meanings; do not claim equivalence.
- [ ] Render standalone preview and final quality; inspect major reveal frames and transitions; save frame/timecode evidence and numerical test outputs where relevant.
- [ ] Narration and captions match, timing and readability verified; no overlapping objects, unexplained sign/scale changes or answers revealed before question pause.
- [ ] End state supports TH-06. Log deviations, fixes and actual duration; no extra scene or unsupported empirical claims.

## Deliverable

Scene code, final beat script, audio/caption segments, preview/final render and QA evidence. Mark complete only when integrated into master assembly and all relevant gates pass.
