# TH-08 — Same votes. Same average. Different evidence of heterogeneity.

Status: specification / not implemented. Parent: [TH-00](00-master.md). Nominal 100 seconds; adapt to actual narration. Dependencies: TH-07; central scene. Prototype first alongside TH-01/05/06.

## Learning objective

Isolate excess dispersion relative to known precision; show why the reference distribution matters.

## Beat storyboard and narration

Use the master fixture, visual grammar and timing/QA contract. Each beat is a visual reasoning operation; timing windows are planning guides, not fixed subtitle offsets. Narration below is the starting spoken script and caption source, split into readable cues after alignment. Do not add tangential statistical material. Keep subtitle-safe space, question pauses and logical continuity.

### Beat 1 (0–19 s)

**Visual / action:** Duplicate collection A, then shift five B estimates symmetrically to [-13,-9,-5,-1,+3]. Each 95% CI moves with its estimate and extends 4.9 percentage points on either side (9.8 points wide). Use same axis for both (e.g. -20 to +10) and zero/pooled -5 guides. Reveal both sets have 3 significant benefit, 2 nonreject, same pooled estimate and SE.

**Narration:** Here is a second collection. Same number of significant results, same number of nonsignificant results, same average effect, same precision in every trial. The only thing we have changed is the dispersion of the estimates.

### Beat 2 (19–38 s)

**Visual / action:** Ask which needs more explanation; hold. Draw signed residual arrows from common estimate to dots, show standardized distance of e.g. 3/2.5=1.2 vs 8/2.5=3.2. Show fixed-reference inset: departure 4 pp with SE 1 vs 4 gives 4 vs 1 SE units, contributions 16 vs 1; label hypothetical residual comparison, not recomputing pooled mean.

**Narration:** Which set is more difficult to reconcile with a single underlying effect? We should judge each departure in relation to the uncertainty of that estimate. Four points away means something very different for a precise trial than for an imprecise one.

### Beat 3 (38–61 s)

**Visual / action:** Square standardized residuals and accumulate (A 1.44+.16+0+.16+1.44=3.2; B 10.24+2.56+0+2.56+10.24=25.6). Reveal Q as sum; optional one simple formula. Do not put every number on screen at once.

**Narration:** We can measure that dispersion by squaring each distance in standard error units and adding the results. This is the intuition behind Cochran's Q. The first collection has a value of three point two. The second has a value of twenty-five point six.

### Beat 4 (61–86 s)

**Visual / action:** Transform Q values into two markers on a chi-square(4) reference density. Explain one common effect estimated from five studies, so expected Q=4, not 5. Highlight right-tail mass continuously; optionally use calibrated phrases (A ~52.5% tail; B ~0.00381%, about 4 in 100,000) instead of binary labels. Ensure tiny tail remains geometrically accurate (use labeled magnification if needed).

**Narration:** If the effects are truly equal and the sampling uncertainty is correctly described, we can predict how this statistic varies. For five independent studies with one fitted common effect, its average is four. Three point two is ordinary. Twenty-five point six is far out in the tail of what the model predicts.

### Beat 5 (86–100 s)

**Visual / action:** Return paired plots; hold identical vote counts and different dispersion. No significance label for Q. End on central question.

**Narration:** Chance is not just a vague explanation. It makes a quantitative prediction. We are not asking whether the estimates vary. We are asking whether they vary more than the uncertainty of the experiments would lead us to expect.


## Critical review / failure modes

This is the strongest multi-trial counterexample. Keep all controlled quantities constant, avoid simulation-selected favorable collections. Do not infer significance from CI crossings or explain B biologically.

## Acceptance criteria

- [ ] A/B fixture, means -5, same 3/2 classification counts and SEs, Q=3.2/25.6; df=4, expected Q=4, upper tails .5249309468 and .00003809866. No off-screen CI endpoints.
- [ ] Q calculated with inverse-variance fitted common mean; unequal SE example separate and fixed-reference; show test for heterogeneous SEs in pure math tests.
- [ ] Reference density correctly normalized, axis includes both markers, no exaggerated tail or new p<.05 decision rule. Known variances/independence/normality stated as simplifications.
- [ ] Do not equate low tail probability with probability of common effect or magnitude of biological heterogeneity.
- [ ] Render standalone preview and final quality; inspect major reveal frames and transitions; save frame/timecode evidence and numerical test outputs where relevant.
- [ ] Narration and captions match, timing and readability verified; no overlapping objects, unexplained sign/scale changes or answers revealed before question pause.
- [ ] End state supports TH-09. Log deviations, fixes and actual duration; no extra scene or unsupported empirical claims.

## Deliverable

Scene code, final beat script, audio/caption segments, preview/final render and QA evidence. Mark complete only when integrated into master assembly and all relevant gates pass.
