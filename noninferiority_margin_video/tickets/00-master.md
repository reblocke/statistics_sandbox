# Noninferiority: testing what matters

This master specifies the five-chapter film for clinicians, critical-care fellows and investigators reading a trial abstract. The six-chapter cut is preserved at `c559e77` and the original ten-chapter film at `c12518f`. The [verification report](../VERIFICATION.md) records the delivered edition.

## Editorial brief

What makes a particular loss worth ruling out? In the fictional trial, the upper confidence limit determines which margins meet the statistical criterion. A reader still needs a reason to connect a particular loss to a treatment decision. A narrow arbitrary margin has the same defect as a wide one. A threshold with a defensible clinical or regulatory purpose can answer a worthwhile question.

Show the estimated two extra deaths per 100 at one year on the first frame. Ask why a five-point loss is the right boundary within 15 seconds. In three successive demonstrations, move a boundary across fixed data, change untreated mortality while holding the switching consequences fixed, and change enrollment under fixed design assumptions. Use the last two chapters to show how a treatment choice can justify a margin and how to report the trial. Aim for 5:35 at the established speaking pace and allow a cut closer to five minutes when the argument is complete.

Use new minus standard for the mortality risk difference. Positive values mean more deaths with the new treatment. Label the fictional estimator-level trial, the exact hypothetical worlds and the separate planning example on screen. The stipulated toxicity advantage in the hypothetical worlds is distinct from the evidence a trial would need to establish that advantage.

## Viewing order

| Stable ID | Time budget | What the viewer should see or hear | Earlier design material |
|---|---:|---|---|
| NI-03 | 1:15 | Move the margin from +3 to +5 to +8 over the same estimate and interval. Ask for a prediction, reveal the decisions, and distinguish the prespecified +5 from the other illustrations. | [NI-01](01-test-any-hypothesis.md), [NI-02](02-what-matters.md), [NI-03](03-movable-null.md) |
| NI-04 | 1:05 | Change only untreated mortality. The 50% historical rule reverses while the two additional deaths and 15 fewer serious nonfatal toxicities per 100 stay fixed. Pause before the second verdict. | [NI-04](04-historical-efficacy.md) |
| NI-05 | 1:25 | Increase enrollment on one fixed scale. Compare the margin giving 90% power with the anticipated 95% interval half-width. Show how to report feasible precision. | [NI-05](05-feasibility-is-not-acceptability.md), [NI-09](09-design-for-precision.md) |
| NI-06 | 0:55 | Relate a maximum acceptable mortality loss to a proposed benefit. Ask for evidence of that benefit. Change the comparator for the regulatory question and explain what supports a historical efficacy claim. | [NI-06](06-derive-the-margin.md), [NI-07](07-regulatory-steelman.md) |
| NI-10 | 0:55 | Return to the opening interval and replace the binary abstract conclusion with the estimate, uncertainty and consequences for the patient. Close with “A hypothesis test cannot make an arbitrary boundary meaningful.” | [NI-08](08-claims-across-interval.md), [NI-10](10-evidence-not-label.md) |

The linked tickets preserve the earlier storyboards and worked examples. This master and the five-entry manifest govern the current film. The shared teaching conventions come from the pinned [covariate-adjustment specification](https://github.com/reblocke/statistics_sandbox/blob/ceaaca159c881f0978125a7092951a852d1358a1/covariate_adjustment_video/tickets/00-master.md) and [trial-heterogeneity specification](https://github.com/reblocke/statistics_sandbox/blob/1738dafc106b5b164366eba1a2c7135b45092900/trial_heterogeneity_video/tickets/00-master.md).

## Locked statistical contract

Single canonical fixture and pure math functions reused in every render/caption. Internally use proportions for binomial variance, convert explicitly to pp for display/inference. Full precision for decisions, round display only. Three separate domains must never be silently combined.

**A. Observed synthetic estimator-level result (NI-03/10):** theta = risk(new)−risk(standard), pp, positive worse. x=+2 pp; SE=s=1.5/z pp with z=Phi^−1(.975)=1.95996398454; CI exactly [0.5,3.5] by construction. Not derived from specific sample or planning case C. Symmetric known-variance normal Wald illustration. NI H0 theta>=delta vs theta<delta, p_NI=Phi((x−delta)/s), least favorable boundary. Strict p<.025 corresponds to U<delta. Handle exact equality with numerical tolerance, not display rounding. Oracles s=.7653201854; at delta 3 p=.09566705 (not met), 3.5 p=.025 (boundary, not met), 5 p=.0000442877 (met), 8 p≈2.2553e−15 (met; never p=0). Two-sided zero test p≈.00896764: nominal evidence of increased mortality, not a separate prespecified confirmatory superiority test. NI is not equality, NI failure not evidence of inferiority beyond margin. CI exclusion is not impossibility. Whole-interval truth regions: theta>0 yes, theta<5 yes, theta<3 not established, theta>1 not established. For one fixed estimand and valid confidence set C, asserting a claim with truth set S only if C is contained in S protects against false assertions through coverage (if theta not in S, theta not in C). Not a posterior probability or license for selective reporting/multiple endpoints. Distinguish nominal interpretation from prespecified confirmatory testing.

**B. Exact hypothetical risks (NI-04):** same active joint consequences/preferences stipulated across worlds, no sampling uncertainty. World A untreated 20%, standard 10%, new 12%. World B untreated 13%, standard 10%, new 12%. Active contrast +2 pp unchanged. Toxicity standard 20%, new 5%, 15 fewer per 100. Retained fraction (p0−p_new)/(p0−p_std)=.8 and 1/3. Illustrative 50% absolute preservation permits loss .5*(p0−p_std)=5 vs 1.5 pp. Point-value rule met in A not B, no formal NI significance. Zero/negative historical benefit invalid for fraction. Pairwise choice invariant only under stipulated active outcomes/preferences; historical efficacy can matter if untreated is feasible alternative. The supporting calculations retain the earlier illustrative additive utility example: five toxicities disutility-equivalent to one death, known reduction 15/100 gives break-even delta=3, five/100 gives delta=1. Death-equivalent net benefit/100=15/5−theta; if toxicity gain known, opening estimate maps to +1, CI [−.5,+2.5]. Hypothetical weights not preference data/ethical endorsement; same horizon, no double counting. If ancillary benefit uncertain, need joint estimation and covariance/uncertainty; no post hoc confirmatory margin substitution. Decision depends on preferences, expected utility, risk and other alternatives, not solely CI crossing.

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

Use the independent locked project and its existing preview, final build, assembly, subtitle and verification commands. Advance every visual and caption on the measured 48 kHz speech clock. Keep the charcoal background, neutral interval, amber margin, direct labels, common scales and subtitle-safe lower fifth. Use the existing local voice and reserve about 2.5 seconds for each prediction in the opening and historical chapters.

## Six acceptance gates

- [x] G1. Check all three numerical domains in pure Python and independent base R. Use decoded picture measurements to check units, positions and motion.
- [x] G2. Inspect the three narrated prototypes before finishing the film. In the final cut, document when the opening question is heard, when the two predictions and answers occur, how feasibility differs from clinical value, and how the two treatment decisions differ. Record revisions.
- [x] G3. Run the locked regression suite and five 480p and five 1080p renders through normal assembly. Test retirement of the superseded preview clip and preservation of the preceding edition alongside existing freshness, staging, caption-content and frame-clock checks.
- [x] G4. Inspect decoded motion, all four cuts, caption clearance and the complete sequence at normal speed. Record the default and explicit paired scans of every final frame.
- [x] G5. Verify the intelligible delivered narration, transcript, SRT and VTT against the measured cues. Require at most one frame of audio/video drift and a 200 ms maximum caption-to-speech boundary offset. Captions may use up to two lines of 42 characters and 17 characters per second.
- [x] G6. Deliver both narrated 1920×1080, 30 fps H.264/AAC movies, subtitles, transcripts, ordered chapter indexes, contact sheets, checksums and fresh execution evidence. Record limitations and retain the prior edition for comparison.

## Sources

The distinction between replacement and an additional treatment option draws on [Tweed et al. (2024)](https://doi.org/10.1136/bmj-2023-078000). For historical efficacy, constancy and assay sensitivity, see [FDA, Non-Inferiority Clinical Trials to Establish Effectiveness, §§III.C–D](https://www.fda.gov/media/78504/download). Whole-interval claims follow [McCaskey and Rainey (2015)](https://www.carlislerainey.com/papers/meaningful.pdf). All figures and teaching examples are original and synthetic.
