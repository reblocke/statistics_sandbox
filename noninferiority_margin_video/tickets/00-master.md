# Noninferiority: testing what matters

This film follows a clinician reading one fictional randomized trial abstract. The preceding 3:22 cut is preserved at `3cdbf25`, the 5:17 cut at `24e0829`, the six-chapter cut at `c559e77` and the ten-chapter source at `c12518f`. The [verification report](../VERIFICATION.md) records the delivered edition.

## Editorial brief

What did calling this treatment noninferior teach us? The one-year mortality estimate favors standard care, and its confidence interval already shows that the new treatment met the protocol’s five-point margin. A reader still needs an independent reason to care about ruling out that loss. A clinically unjustified threshold can give the appearance that the trial has settled whether to switch. A decision worth making, including a regulatory decision, can give a test a purpose.

Use the same abstract conclusion and mortality interval in the first and last acts. State the problem in the opening. If people are expected to die more often on the new treatment, what justifies switching? Distinguish the estimate (+2), a possible increase inside the interval (+3), and the protocol cutoff (+5). Keep a deliberate pause for the choice of hypothesis and another for the historical comparison. Aim for 3:15, allowing 3:00–3:30 at the existing voice and tempo.

Use new minus standard for the one-year all-cause mortality risk difference. Positive values favor standard care for survival. Fatal toxicities already contribute to mortality. Show nonfatal toxicity as a separate outcome, including the stipulated 15 fewer serious nonfatal events per 100 in the historical worlds. Assign no patient preference or exchange rate. The reader should leave knowing that the test supplies no reason here to accept additional deaths.

## Viewing order

| Stable ID | Time budget | What the viewer should see or hear | Earlier design material |
|---|---:|---|---|
| NI-03 | 0:45 | Put the noninferiority claim beside the estimate and interval on frame one. Ask what it adds. Move +3, +5 and +8 across the fixed data. Ask which exclusion would matter. Only +5 was prespecified. | [NI-01](01-test-any-hypothesis.md), [NI-03](03-movable-null.md) |
| NI-06 | 0:30 | The whole interval favors standard care on survival. Mark +3 with an open circle inside the interval. Give only the +5 protocol margin a vertical line. Citing fewer nonfatal toxicities supplies no justification here for the excess deaths. | [NI-02](02-what-matters.md), [earlier NI-06 exercise](06-derive-the-margin.md) |
| NI-04 | 0:40 | Move the untreated bar from 20% to 13%. Keep the consequences of switching visible. Pause on the choice, then reveal the reversal of the historical rule. Qualify the argument when the alternative is no treatment. | [NI-04](04-historical-efficacy.md), [NI-07](07-regulatory-steelman.md) |
| NI-05 | 0:50 | Raise enrollment early and show what happens to the margin giving 90% power. Ask why smaller studies should permit more harm. Replace the margin with achievable precision for both sample sizes and ask whether the information is worth obtaining. | [NI-05](05-feasibility-is-not-acceptability.md), [NI-09](09-design-for-precision.md) |
| NI-10 | 0:30 | Rewrite the original abstract around the estimate and supported mortality losses. Report the estimate and interval either way. Close with “A hypothesis test cannot make an arbitrary boundary meaningful.” | [NI-08](08-claims-across-interval.md), [NI-10](10-evidence-not-label.md) |

The linked tickets preserve the earlier storyboards and worked examples. This master and the five-entry manifest govern the current film. The shared teaching conventions come from the pinned [covariate-adjustment specification](https://github.com/reblocke/statistics_sandbox/blob/ceaaca159c881f0978125a7092951a852d1358a1/covariate_adjustment_video/tickets/00-master.md) and [trial-heterogeneity specification](https://github.com/reblocke/statistics_sandbox/blob/1738dafc106b5b164366eba1a2c7135b45092900/trial_heterogeneity_video/tickets/00-master.md).

## Locked statistical contract

Single canonical fixture and pure math functions reused in every render/caption. Internally use proportions for binomial variance, convert explicitly to pp for display/inference. Full precision for decisions, round display only. Three separate domains must never be silently combined.

**A. Observed synthetic estimator-level result (NI-03/06/10):** theta = risk(new)−risk(standard), pp, positive worse. x=+2 pp; SE=s=1.5/z pp with z=Phi^−1(.975)=1.95996398454; CI exactly [0.5,3.5] by construction. Not derived from specific sample or planning case C. Symmetric known-variance normal Wald illustration. NI H0 theta>=delta vs theta<delta, p_NI=Phi((x−delta)/s), least favorable boundary. Strict p<.025 corresponds to U<delta. Handle exact equality with numerical tolerance, not display rounding. Oracles s=.7653201854; at delta 3 p=.09566705 (not met), 3.5 p=.025 (boundary, not met), 5 p=.0000442877 (met), 8 p≈2.2553e−15 (met; never p=0). Two-sided zero test p≈.00896764: nominal evidence of increased mortality, not a separate prespecified confirmatory superiority test. NI is not equality, NI failure not evidence of inferiority beyond margin. CI exclusion is not impossibility. Whole-interval truth regions: theta>0 yes, theta<5 yes, theta<3 not established, theta>1 not established. For one fixed estimand and valid confidence set C, asserting a claim with truth set S only if C is contained in S protects against false assertions through coverage (if theta not in S, theta not in C). Not a posterior probability or license for selective reporting/multiple endpoints. Distinguish nominal interpretation from prespecified confirmatory testing.

**B. Exact hypothetical risks (NI-04).** World A mortality is 20% untreated, 10% with standard care and 12% on the new treatment. In World B only untreated mortality changes, to 13%. In either world, switching from standard to new adds two expected deaths and avoids 15 serious nonfatal toxicities per 100 (20% versus 5% toxicity). Each outcome has its own unit. The retained fraction (p0−p_new)/(p0−p_std) is .8 and 1/3. The 50% preservation rule allows .5 × (p0−p_std), or losses of 5 and 1.5 pp. The rule passes in A and fails in B for the identical switch. These are exact point comparisons without sampling error. The retained fraction requires a positive historical benefit. Standard care offers better survival in both worlds. When the relevant alternative is no treatment, historical efficacy addresses a different decision. The earlier utility arithmetic in ticket NI-06 depends on a stipulated weight and supplies no preference evidence for this film.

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

- [x] G1. Reproduce the observed, historical and planning calculations in pure Python and independent base R. Measure the fixed interval, the open +3 effect marker, the +5 protocol line, fixed active-treatment bars and planning geometry in the decoded pictures.
- [x] G2. Inspect the three narrated prototypes. Give a fresh reviewer the assembled cut without the brief. First ask what the film argues and record their answer. Then ask what +2, +3 and +5 denote, what role nonfatal toxicity plays, and which treatment the evidence favors for survival. A reading that treats +3 as a patient preference or concludes that deaths are justified requires revision.
- [x] G3. Run the locked regression suite, render the ordered five-act film at both resolutions, and verify that the previous complete edition remains available.
- [x] G4. Inspect the opening, both question holds, the three controlled transformations, the four chapter cuts and the rewritten abstract. Play the full cut at normal speed and repeat the default and explicit paired frame scans.
- [x] G5. Verify delivered narration, transcript, SRT, VTT and actual burned glyphs. Require at most one frame of A/V drift, no caption/speech boundary offset over 200 ms, and at most two lines of 42 characters and 17 characters per second.
- [x] G6. Deliver clean and captioned narrated 1920×1080, 30 fps movies with caption files, transcript, chapter index, review sheets and checked SHA-256 inventory. Record the blind answers, decisions, deviations, checks and residual limitations.

## Sources

The distinction between replacement and an additional treatment option draws on [Tweed et al. (2024)](https://doi.org/10.1136/bmj-2023-078000). For historical efficacy, constancy and assay sensitivity, see [FDA, Non-Inferiority Clinical Trials to Establish Effectiveness, §§III.C–D](https://www.fda.gov/media/78504/download). Whole-interval claims follow [McCaskey and Rainey (2015)](https://www.carlislerainey.com/papers/meaningful.pdf). All figures and teaching examples are original and synthetic.
