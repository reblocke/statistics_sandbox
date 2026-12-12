# TH-03 — What if we conducted the same trial over and over again?

Status: specification / not implemented. Parent: [TH-00](00-master.md). Nominal 65 seconds; adapt to actual narration. Dependencies: TH-02; same RD sign and clinical scenario; feeds TH-04.

## Learning objective

Create the sampling distribution as a collection of trial results, with a fixed true effect.

## Beat storyboard and narration

Use the master fixture, visual grammar and timing/QA contract. Each beat is a visual reasoning operation; timing windows are planning guides, not fixed subtitle offsets. Narration below is the starting spoken script and caption source, split into readable cues after alignment. Do not add tangential statistical material. Keep subtitle-safe space, question pauses and logical continuity.

### Beat 1 (0–16 s)

**Visual / action:** Show fixed protocol: hypothetical sepsis intervention, identical eligibility, comparator, 28-day mortality, sample size and analysis. Mark true RD -5 pp as known only in thought experiment. Use estimator model N(-5, s²), s=5/(z_.975+z_.8).

**Narration:** Imagine a world in which we know the intervention reduces mortality by five percentage points. We conduct the same trial repeatedly: same design, same population, same sample size and same analysis. Each trial enrolls new patients and randomizes them independently.

### Beat 2 (16–36 s)

**Visual / action:** Animate protocol generating one estimate at a time; show first 12–18 unselected consecutive draws from pinned RNG seed; label each dot 'one trial'. Stack/bin dots without shifting x values. Then accelerate and build a histogram of the complete prespecified draw set (e.g. 500).

**Narration:** Each new experiment produces its own estimate. Some overestimate the benefit; some underestimate it. Nothing about the underlying effect has changed. Random sampling and assignment produce variation in the estimates.

### Beat 3 (36–53 s)

**Visual / action:** Overlay normalized theoretical sampling density centered at -5, horizontal scale shared; histogram density properly normalized. Show SE as one SD in distribution, then one example 95% CI on separate row with half-width z*. SE. Label these distinct objects.

**Narration:** The standard error describes how much an estimate varies across repetitions. In this simple setting, the half-width of a ninety-five percent confidence interval is about twice the standard error. That uncertainty gives us a yardstick for how far estimates can wander.

### Beat 4 (53–65 s)

**Visual / action:** Retain distribution, distinguish true effect vs no effect line. Indicate future rejection threshold in next chapter only.

**Narration:** Replication does not require reproducing the same number. It requires independently measuring the same underlying quantity.


## Critical review / failure modes

If illustrating tails, use honest density and label them. Do not say confidence intervals are distributions of patient responses or probabilities for the fixed true effect.

## Acceptance criteria

- [ ] Use fixed analytic normal estimator model, not simulated patient data mislabeled as such; deterministic seed and draw order recorded, no seed hunting or excluded draws.
- [ ] Each dot is a trial estimate, not an outcome. Draws, distribution center/SD and CI all use one model; no hidden changed true effect.
- [ ] Keep actual axes honest; no forced wrong-sign example from cherry-picked runs; explain occasional extremes only as model implication.
- [ ] Render standalone preview and final quality; inspect major reveal frames and transitions; save frame/timecode evidence and numerical test outputs where relevant.
- [ ] Narration and captions match, timing and readability verified; no overlapping objects, unexplained sign/scale changes or answers revealed before question pause.
- [ ] End state supports TH-04. Log deviations, fixes and actual duration; no extra scene or unsupported empirical claims.

## Deliverable

Scene code, final beat script, audio/caption segments, preview/final render and QA evidence. Mark complete only when integrated into master assembly and all relevant gates pass.
