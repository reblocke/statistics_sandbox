# Noninferiority: testing what matters

A person choosing treatment faces two different questions. How much relief might I lose by making fewer clinic visits? Would I make the same exchange for a lower chance of surviving the year? Two fictional trials put identical numbers behind those questions. The previous mortality-first cut is archived at `a9a6995`. The ten-chapter source is at `c12518f`. [Current verification](../VERIFICATION.md)

## Editorial brief

Start with a treatment advantage a patient can recognize. Standard knee care requires six scheduled visits and the new course requires two. A fictional panel values those four saved trips enough to accept a small increase in the chance of persistent, bothersome knee pain at four weeks. Before seeing the results, the panel specifies a limit of fewer than five additional people per 100 still in pain. First hold the trial result fixed and give both regimens two visits. The reason for accepting more pain disappears while the numerical verdict stays the same.

Then change the stakes. In a separate serious-illness trial, the new treatment saves the same four visits. The whole interval favors standard care for survival. A mortality protocol can specify what increase it aims to exclude. That choice supplies no clinical reason to accept the survival loss still supported by the data. Ordinary convenience seldom justifies a concession on survival. The film challenges noninferiority as a default for replacing effective care and keeps the valid knee-pain decision in view.

Aim for 3:15, allowing 3:00–3:30 at the established voice and tempo. Give the viewer time to answer the mortality question and to predict whether a change in untreated risk should alter a choice between two active treatments.

## Viewing order

| Stable ID | Time budget | What the viewer sees | Earlier design material |
|---|---:|---|---|
| NI-06 | 0:45 | Six visits versus two. Give the panel’s pain limit, the result, and then two visits for each course. Keep the pain evidence and cutoff still as the advantage disappears. | [NI-02](02-what-matters.md), [NI-06](06-derive-the-margin.md) |
| NI-03 | 0:40 | Introduce the separate mortality trial. Distinguish the +2 estimate, a compatible +3 excess and the +5 protocol cutoff. Move illustrative boundaries across the same survival evidence. | [NI-01](01-test-any-hypothesis.md), [NI-03](03-movable-null.md) |
| NI-04 | 0:35 | Move only untreated mortality. The rule reverses while the survival loss and travel savings stay fixed. A patient facing no treatment has a different choice. | [NI-04](04-historical-efficacy.md), [NI-07](07-regulatory-steelman.md) |
| NI-05 | 0:40 | Quadruple enrollment. Show how both the margin for 90% power and attainable interval half-width change. Ask whether that precision answers a clinical question. | [NI-05](05-feasibility-is-not-acceptability.md), [NI-09](09-design-for-precision.md) |
| NI-10 | 0:35 | Put both outcomes, their intervals and the shared saving side by side. Ask which choice each result supports and what would justify using a margin. | [NI-08](08-claims-across-interval.md), [NI-10](10-evidence-not-label.md) |

The linked tickets preserve the earlier storyboards and worked examples. This master and the five-entry manifest govern the current film. The shared teaching conventions come from the pinned [covariate-adjustment specification](https://github.com/reblocke/statistics_sandbox/blob/ceaaca159c881f0978125a7092951a852d1358a1/covariate_adjustment_video/tickets/00-master.md) and [trial-heterogeneity specification](https://github.com/reblocke/statistics_sandbox/blob/1738dafc106b5b164366eba1a2c7135b45092900/trial_heterogeneity_video/tickets/00-master.md).

## Locked statistical contract

Single canonical fixture and pure math functions reused in every render/caption. Internally use proportions for binomial variance, convert explicitly to pp for display/inference. Full precision for decisions, round display only. Keep the two trial estimates, exact historical worlds and prospective design calculations distinct.

**A. Two constructed trial estimates (NI-06/03/10).** Each estimates risk(new) − risk(standard) in percentage points (pp). The first counts bothersome knee pain at four weeks. The second counts all deaths by one year. They use independent estimator fixtures with identical values by design. Both have an estimate of +2 pp, SE = 1.5 / Φ⁻¹(.975) ≈ 0.7653201854 pp, and a symmetric normal 95% confidence interval of [+0.5, +3.5] pp. The visit count is part of each regimen. The panel’s +5 bound applies only to knee pain and depends on saving four visits. In the mortality trial the +5 cutoff comes from the protocol. The examples provide no mortality preference or empirical estimate of what real patients value.

For H₀ θ ≥ δ versus θ < δ, p = Φ((x − δ) / SE). The strict one-sided .025 rule requires the unrounded upper limit to fall below δ. At +3, +3.5, +5 and +8 pp, p is .09566705, .025, .0000442877 and approximately 2.2553 × 10⁻¹⁵. Equality fails the strict rule. The two-sided p against zero is .00896764. This nominal result and the interval favor standard care on each trial’s primary outcome. Only +5 was prespecified in the mortality trial. Three extra deaths per 100 is one possible increase compatible with its data. Any claim based on exclusion must hold across the whole interval for that estimand. Confidence coverage and prespecified confirmatory testing are separate issues.

**B. Exact hypothetical risks (NI-04).** World A mortality is 20% untreated, 10% with standard care and 12% on the new treatment. In World B only untreated mortality changes, to 13%. In both worlds, switching from standard to new adds two expected deaths per 100 people and saves four clinic visits per person. The earlier toxicity inputs remain available to reproduce the archived utility exercise. The retained fraction (p0−p_new)/(p0−p_std) is .8 and 1/3. The 50% preservation rule allows .5 × (p0−p_std), or losses of 5 and 1.5 pp. The rule passes in A and fails in B for the identical switch. These are exact point comparisons without sampling error. The retained fraction requires a positive historical benefit. Standard care offers better survival in both worlds. When the relevant alternative is no treatment, historical efficacy addresses a different decision. The earlier utility arithmetic in ticket NI-06 depends on a stipulated weight and supplies no preference evidence for this film.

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

Use the independent locked project and its existing preview, final build, assembly, subtitle and verification commands. Advance every visual and caption on the measured 48 kHz speech clock. Keep the charcoal background, neutral interval, amber margin, direct labels, common scales and subtitle-safe lower fifth. Use the existing local voice and reserve about 2.5 seconds for each prediction in the mortality and historical chapters.

## Six acceptance gates

- [x] G1. Independently verify both trial results, visit savings, historical reversal and planning calculations in Python and base R. Measure calendar tiles, the matched intervals, mortality marker and moving guide, active-treatment bars and planning distances in decoded pictures.
- [x] G2. Inspect the paired opening, historical and enrollment prototypes. Have a fresh viewer answer “What is this film arguing?” before giving follow-ups on the lost advantage, the mortality inference and what each number means. Revise if the viewer endorses switching on mortality because the test passed or takes five as the expected death toll.
- [x] G3. Pass the locked regression suite, build both resolutions independently of the companion films and verify the preceding editions by their saved hashes.
- [x] G4. Inspect the opening, question holds, controlled changes, closing comparison and all four cuts. Play the full cut at normal speed and run the default and explicit paired frame scans.
- [x] G5. Decode the delivered narration and inspect transcript, SRT, VTT and actual burned glyphs. Allow one frame of A/V drift, 200 ms per speech/caption boundary, two lines of 42 characters and 17 characters per second.
- [x] G6. Supply narrated clean and captioned 1080p30, sidecar captions, transcript, chapter index, review sheets and checked SHA-256 inventory. Record review responses, decisions, deviations and unresolved limitations.

## Sources

The distinction between replacement and an additional treatment option draws on [Tweed et al. (2024)](https://doi.org/10.1136/bmj-2023-078000). For historical efficacy, constancy and assay sensitivity, see [FDA, Non-Inferiority Clinical Trials to Establish Effectiveness, §§III.C–D](https://www.fda.gov/media/78504/download). Whole-interval claims follow [McCaskey and Rainey (2015)](https://www.carlislerainey.com/papers/meaningful.pdf). All figures and teaching examples are original and synthetic.
