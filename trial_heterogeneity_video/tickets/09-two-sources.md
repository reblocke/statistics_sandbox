# TH-09 — Observed dispersion and underlying effect variation are different

Status: specification / not implemented. Parent: [TH-00](00-master.md). Nominal 60 seconds; adapt to actual narration. Dependencies: TH-08; conceptual not a fitted model.

## Learning objective

Separate noisy measurement of a common truth from genuine variation of trial-specific effects; show limits of inference.

## Beat storyboard and narration

Use the master fixture, visual grammar and timing/QA contract. Each beat is a visual reasoning operation; timing windows are planning guides, not fixed subtitle offsets. Narration below is the starting spoken script and caption source, split into readable cues after alignment. Do not add tangential statistical material. Keep subtitle-safe space, question pauses and logical continuity.

### Beat 1 (0–18 s)

**Visual / action:** On one common RD axis, depict world 1 with fixed true -5 and a set of fixed illustrative errors (e.g. [-3,-1,0,1,3]) producing estimates. Diamonds for truths, circles for estimates, connecting error segments. Label 'known only in constructed world'.

**Narration:** In one possible world, every trial has the same underlying effect. The observed estimates differ because of estimation error.

### Beat 2 (18–36 s)

**Visual / action:** Duplicate rows and keep the same residual errors and SEs; shift truth diamonds by explicit offsets (e.g. [-4,-2,0,2,4]) and carry estimates with them. This is an illustrative second world, not a claim to infer its truths from TH-08.

**Narration:** In another world, the actual average effects differ between studies. Each estimate still has its own uncertainty. Now there is an additional source of dispersion: differences in the underlying effects.

### Beat 3 (36–49 s)

**Visual / action:** Hide latent truth diamonds and connectors in both worlds; retain only visible estimate dots and CIs. Display 'Estimate = underlying effect + estimation error'.

**Narration:** In real clinical literature we see only the estimates and their uncertainty. With few or imprecise studies, it may be difficult to separate these possibilities.

### Beat 4 (49–60 s)

**Visual / action:** Reveal concise caveat: excess dispersion can reflect different effects, bias, estimands, or mischaracterized uncertainty.

**Narration:** Failure to detect heterogeneity does not prove the effects are identical. And evidence of excess dispersion does not establish a biological cause. Finding a phenomenon and explaining it are separate tasks.


## Critical review / failure modes

True trial effects are hypothetical latent quantities in this animation. Keep a short, visual two-layer argument rather than a random-effects lecture.

## Acceptance criteria

- [ ] Truth and estimates distinct shapes and labels; same residuals before hiding; no invented inference of individual trial true effects from Q.
- [ ] No random-effects estimation, tau², I², prediction interval, or patient-level HTE. Brief mention of bias and estimand differences only.
- [ ] No implication that a nonsignificant heterogeneity test proves homogeneity, or Q quantifies a biological mechanism.
- [ ] Render standalone preview and final quality; inspect major reveal frames and transitions; save frame/timecode evidence and numerical test outputs where relevant.
- [ ] Narration and captions match, timing and readability verified; no overlapping objects, unexplained sign/scale changes or answers revealed before question pause.
- [ ] End state supports TH-10. Log deviations, fixes and actual duration; no extra scene or unsupported empirical claims.

## Deliverable

Scene code, final beat script, audio/caption segments, preview/final render and QA evidence. Mark complete only when integrated into master assembly and all relevant gates pass.
