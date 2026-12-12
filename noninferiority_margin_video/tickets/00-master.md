# Noninferiority: testing what matters

This master specifies the six-minute replacement for the original ten-chapter film. The audience is a clinician, critical-care fellow or investigator reading a trial abstract. The review copy and its execution evidence are described in the [verification report](../VERIFICATION.md).

## Editorial brief

A fictional trial met its noninferiority criterion. Its best estimate was two additional deaths within one year per 100 patients given the new treatment. A viewer should understand how both findings can hold, what could justify the protocol margin, and what to ask about the proposed benefit of switching treatments. Put the result on screen immediately and state both findings within 15 seconds. The target is six minutes, with an acceptable range of 5:45–6:15 and a working narration budget of 755 words.

Use a fixed one-year mortality risk difference, new minus standard, in percentage points. Positive values mean higher mortality with the new treatment. Keep the estimator-level trial result, the worlds with known risks, and the enrollment example visibly distinct. The examples assume the stated probability model, valid random assignment, complete outcome follow-up and a separately measured serious nonfatal toxicity. The film addresses how to interpret a study and gives no individual treatment recommendation.

## Viewing order

| Stable ID | Time budget | What must be visible | Earlier design material |
|---|---:|---|---|
| NI-03 | 0:45 | The fictional abstract, fixed estimate and 95% interval, and prespecified +5 margin. The whole interval favors standard care on mortality. | [NI-01](01-test-any-hypothesis.md), [NI-02](02-what-matters.md), [NI-03](03-movable-null.md) |
| NI-06 | 1:15 | Fifteen assumed toxicities avoided per 100, in three groups of five. Show a separately labeled patient break-even line at +3 beside the protocol line. The interval permits net gain or loss. | [NI-06](06-derive-the-margin.md) |
| NI-04 | 1:25 | Change untreated mortality from 20% to 13% while keeping active-treatment outcomes and preferences fixed. The 50% preservation rule reverses. | [NI-04](04-historical-efficacy.md) |
| NI-07 | 0:40 | Carry the untreated comparison into the question of access to an effective alternative. Explain historical applicability, assay sensitivity, the rationale for retaining an effect and separate evidence for safety. | [NI-07](07-regulatory-steelman.md) |
| NI-05 | 1:30 | One change from 1,000 to 4,000 per arm shows the implied margin for 90% power and the anticipated 95% interval half-width. Explain how to design for precision. | [NI-05](05-feasibility-is-not-acceptability.md), [NI-09](09-design-for-precision.md) |
| NI-10 | 0:25 | Rewrite the abstract with the estimate, interval, five-point exclusion and three-point uncertainty. Ask what evidence supports a toxicity reduction. | [NI-08](08-claims-across-interval.md), [NI-10](10-evidence-not-label.md) |

The linked tickets record the original storyboards. This master and the six-entry assembly manifest govern the replacement. The earlier film source is in commit `c12518f`. The shared teaching conventions come from the pinned [covariate-adjustment specification](https://github.com/reblocke/statistics_sandbox/blob/ceaaca159c881f0978125a7092951a852d1358a1/covariate_adjustment_video/tickets/00-master.md) and [trial-heterogeneity specification](https://github.com/reblocke/statistics_sandbox/blob/1738dafc106b5b164366eba1a2c7135b45092900/trial_heterogeneity_video/tickets/00-master.md).

## Locked statistical contract

Single canonical fixture and pure math functions reused in every render/caption. Internally use proportions for binomial variance, convert explicitly to pp for display/inference. Full precision for decisions, round display only. Three separate domains must never be silently combined.

**A. Observed synthetic estimator-level result (NI-03/06/10):** theta = risk(new)−risk(standard), pp, positive worse. x=+2 pp; SE=s=1.5/z pp with z=Phi^−1(.975)=1.95996398454; CI exactly [0.5,3.5] by construction. Not derived from specific sample or planning case C. Symmetric known-variance normal Wald illustration. NI H0 theta>=delta vs theta<delta, p_NI=Phi((x−delta)/s), least favorable boundary. Strict p<.025 corresponds to U<delta. Handle exact equality with numerical tolerance, not display rounding. Oracles s=.7653201854; at delta 3 p=.09566705 (not met), 3.5 p=.025 (boundary, not met), 5 p=.0000442877 (met), 8 p≈2.2553e−15 (met; never p=0). Two-sided zero test p≈.00896764: nominal evidence of increased mortality, not a separate prespecified confirmatory superiority test. NI is not equality, NI failure not evidence of inferiority beyond margin. CI exclusion is not impossibility. Whole-interval truth regions: theta>0 yes, theta<5 yes, theta<3 not established, theta>1 not established. For one fixed estimand and valid confidence set C, asserting a claim with truth set S only if C is contained in S protects against false assertions through coverage (if theta not in S, theta not in C). Not a posterior probability or license for selective reporting/multiple endpoints. Distinguish nominal interpretation from prespecified confirmatory testing.

**B. Exact hypothetical risks (NI-04/06):** same active joint consequences/preferences stipulated across worlds, no sampling uncertainty. World A untreated 20%, standard 10%, new 12%. World B untreated 13%, standard 10%, new 12%. Active contrast +2 pp unchanged. Toxicity standard 20%, new 5%, 15 fewer per 100. Retained fraction (p0−p_new)/(p0−p_std)=.8 and 1/3. Illustrative 50% absolute preservation permits loss .5*(p0−p_std)=5 vs 1.5 pp. Point-value rule met in A not B, no formal NI significance. Zero/negative historical benefit invalid for fraction. Pairwise choice invariant only under stipulated active outcomes/preferences; historical efficacy can matter if untreated is feasible alternative. NI-06 simplified additive utility: five toxicities disutility-equivalent to one death, known reduction 15/100 gives break-even delta=3, five/100 gives delta=1. Death-equivalent net benefit/100=15/5−theta; if toxicity gain known, opening estimate maps to +1, CI [−.5,+2.5]. Hypothetical weights not preference data/ethical endorsement; same horizon, no double counting. If ancillary benefit uncertain, need joint estimation and covariance/uncertainty; no post hoc confirmatory margin substitution. Decision depends on preferences, expected utility, risk and other alternatives, not solely CI crossing.

**C. Separate design example (NI-05):** balanced groups, anticipated 10% risks each, n per arm, fixed variance proxy v=.18. SE(pp)=100 sqrt(v/n). Anticipated 95% CI half-width h=z SE, not guaranteed realized width. One-sided alpha=.025 NI power at assumed true d (pp), fixed variance = Phi((delta−d)/SE−z). q=Phi^−1(.9)=1.28155156554, margin for 90% power delta=d+(z+q)SE. Forward n=ceil(v*(z+q)^2/((delta−d)/100)^2) for d<delta; at d=delta power .025, d>delta cannot reach .9 for finite n. Precision n=ceil(v*(z/(h/100))^2) for h>0. Changing d holding v fixed explicitly approximate teaching exercise, not exact unequal-risk binomial design. No observed post hoc power. NI often powered under equal efficacy, not always. Superiority often anticipates nonzero benefit versus zero; NI gap is anticipated true effect versus margin.

| n/arm | h (pp) | margin for .90 power at d=0 (pp) |
|---:|---:|---:|
| 250 | 5.259135 | 8.697899 |
| 500 | 3.718770 | 6.150343 |
| 1000 | 2.629568 | 4.348949 |
| 2000 | 1.859385 | 3.075172 |
| 4000 | 1.314784 | 2.174475 |

Independent calculator oracles: n/arm at delta=5,d=0: 757; delta=2.5,d=0: 3027; delta=5,d=2: 2102; delta=3,d=0: 2102; delta=3,d=2: 18914. Target h=2.5 pp: 1107/arm. At n=1000 delta=5, d=0 vs 2 power .9613705 vs .6087659. Test monotonic h and 4x n for half h (before rounding), forward/reverse power identity, sensitivity to d, invalid n/h/SE/probabilities, d>=delta, pp conversion, boundary equality, comparison sign reversal and separation of A/B/C. Validate with independent oracles, not duplicate code. Full CI axis and visual labels must match actual computations.

## Production

Use the package's own calculation functions, pinned Manim environment, graphics, local narration and FFmpeg build. The chapter IDs remain stable across revisions. Every reader, renderer and verifier uses manifest viewing order. Retain the standalone preview, final render, assembly, subtitle and verification commands. Advance scene marks and subtitle cues on the measured 48 kHz speech clock. Rebuild stale narration before assembly.

Use a charcoal background, a neutral fixed interval, an amber dashed protocol margin, and a separately labeled, visually distinct patient threshold. Keep the historical chart on its 0–25% scale. Compare both planning quantities on explicitly labeled scales. Reserve the lower fifth of the picture for subtitles and keep text legible at normal playback size. Give viewers time to predict the historical reversal and interpret the patient threshold. Use the existing local voice at a conversational pace, with no background music.

## Six acceptance gates

- [x] G1. Check all three fixture domains with the pure Python suite and an independent base R calculation. Verify printed values, signs, units and positions in the finished picture.
- [x] G2. Review the narrated prototypes and the assembled film for the first-15-second result, the clinical trade-off, the historical reversal, the regulatory rationale, the power/precision distinction and a usable abstract. Record actual timecodes and corrections.
- [x] G3. Run the locked environment, regression tests, six separate preview and final renders, and the normal ordered assembly. Test both one-frame repairs in both join orders, stale pause receipts, and substitution of the clean movie for the captioned copy.
- [x] G4. Inspect decoded key frames, motion, cuts and the whole sequence at the intended pace. Verify the fixed interval and active bars, readable labels, caption clearance and continuity.
- [x] G5. Deliver intelligible narration, matching transcript and SRT/VTT, with audio/video drift of at most one frame. Check actual cue boundaries within 200 ms, at most two lines of 42 characters each, and at most 17 characters per second. Verify that the captioned picture contains the expected subtitles.
- [x] G6. Deliver the clean and captioned 1920×1080, 30 fps H.264/AAC movies, transcript, subtitles, ordered chapter index, contact sheets, checksums and verification evidence. Record actual runtime, revisions and outstanding limitations. The handoff is local for review.

## Sources

The distinction between replacement and an additional treatment option draws on [Tweed et al. (2024)](https://doi.org/10.1136/bmj-2023-078000). For historical efficacy, constancy and assay sensitivity, see [FDA, Non-Inferiority Clinical Trials to Establish Effectiveness, §§III.C–D](https://www.fda.gov/media/78504/download). Whole-interval claims follow [McCaskey and Rainey (2015)](https://www.carlislerainey.com/papers/meaningful.pdf). All figures and teaching examples are original and synthetic.
