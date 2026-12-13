# Editorial review of the question-led film

The first picture asks whether four randomized patients can give a more precise estimate. The archived 4:33.300 edition opened by asking whether transfusion raised hemoglobin. The new opening puts the nearly equal follow-up means (8.20 and 8.30 g/dL) beside the precision question. By 0:14.900, the groups’ starting values reveal a −1.00 g/dL difference. At 0:30.533 the covariate-adjustment heading stays readable as patient A’s segment moves. The original measurements remain on screen, and the signed deviations from forecast yield arm means of +0.95 and +0.05 g/dL. The adjusted difference is +0.90.

## Bias and precision

At 0:54.933 the question changes to whether a bad forecast can bias the comparison. Hiding outcomes leaves each patient’s forecast in place. Treating A/B produces a forecast gap of −1.0, and treating C/D produces +1.0. The other two complementary pairs also cancel. With equally likely assignments, all four outcomes observed, and forecasts and multiplier fixed, subtracting the gap preserves the mean across assignments.

At 1:32.233 the next question moves from that mean to precision. The hypothetical outcomes give each patient a +1.0 g/dL effect. The question stays visible while the patient table fades. At 1:50.233 the intact heading “Spread across assignments” takes its place, then the original A/B assignment reappears as a dot labeled −0.10. I verified all nine affected frames in both release MP4s against the repaired 480p prototype. At 2:14.700, A/C moves from +0.8 to +1.3, increasing its absolute error from 0.2 to 0.3. Across all six assignments the standard deviation falls from 0.65 to 0.18. Tripling the subtraction raises it to 1.33. These values agree with independent enumeration. For a learner check, ask how the A/C estimate can get farther from the truth while the spread across all six assignments falls.

## Enrollment and clinical use

The enrollment example labels balanced randomization, a continuous outcome, a common additive effect and an appropriately scaled baseline forecast. The forecast explains half the within-arm variance. All standard errors below use the original unadjusted trial as their reference.

| Elapsed time | Unadjusted total N / relative SE | Adjusted total N / relative SE |
| --- | --- | --- |
| 2:49.533 | 1,000 / 1.00 | 1,000 / 1.00 |
| 3:02.833 | 1,000 / 1.00 | 1,000 / 0.71 |
| 3:09.133 | 2,000 / 0.71 | 1,000 / 0.71 |

The equal-enrollment ratio clears as the unadjusted trial grows. In the separate sepsis trial a clinician or model forecasts 28-day mortality under usual care before assignment. The two illustrative risks are 10% for single-organ failure and 70% for frailty with multiorgan failure. At 3:37.900 the caption and leftward arrow show how to subtract the five-percentage-point forecast gap from the observed −1. At 3:42.000 the result appears as −6 points, six fewer deaths per 100. The following cues specify the forecasts and analysis in advance, the risk difference in all randomized patients, and a confidence interval suited to the estimator and randomization design.

## Closing, captions and sound

The 3:56.533 cut introduces another hypothetical trial, liberal versus restrictive transfusion. With sound off, the lower interval visibly contracts around zero while the upper interval holds still. Both are labeled as two-sided 95% confidence intervals. The unadjusted interval spans −1.20 to +1.20 g/dL and includes the prespecified +1.00 rise. The adjusted interval spans −0.85 to +0.85 and excludes it. Shapes, row labels, endpoints and explicit inclusion labels carry the comparison without color. The final picture holds the conclusion that smaller rises, zero and falls within the interval remain compatible.

I examined the last outgoing picture and first incoming picture at all four chapter cuts, including 2:44.733 into enrollment. The opening had native-rate A/V decoding with 17 pictures viewed, and its packet contents match the sealed re-export. The 65 caption cues occupy at most two lines, with up to 42 characters per line and 16.7 characters per second. Exact patient risks and the lower adjusted interval endpoint are conveyed visually. The final track measures −18.0 LUFS and −3.1 dBTP. Offline recognition recovered the revised “The forecast gap is five points” and “Subtract five from minus one.” The production playback receipt records a separate 1× decode of all 8,219 final frames with 92 ordered samples. Human audition and learner comprehension remain untested.

## Reviewed release

The films run 4:33.967 at 1920 × 1080, 30 frames/s. Each contains 8,219 pictures. The [frame index](observed-frames.json) identifies the archived comparison, superseded prototypes and release samples separately.

| Payload | SHA-256 |
| --- | --- |
| `covariate-adjustment.mp4` | `14ddd95aaf7b7cab72d46bf971b37ec83519aae9383b36f35e7cff6b009658a6` |
| `covariate-adjustment.captioned.mp4` | `8f8b2e87782cdf50b5bb55b368eac3054bfd63ab7a7f6445801441f26c72eeca` |
| AAC shared by both MP4s | `31992c7a20918fd147627dc564ad84e9faf92121c3440fbf3a27036f6f9c3435` |
