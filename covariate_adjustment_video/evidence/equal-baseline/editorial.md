# Editorial review of the equal-baseline film

The new opening makes the distinction between a treatment estimate and its precision visible in 31.3 seconds. Both arms start at a mean hemoglobin of 7.75 g/dL, although the four patients start at different values. At 0:07.200, the follow-up means are 8.75 and 7.75. Their difference, +1.00 g/dL, holds its position as each patient moves to the forecast-centered scale. Nine sampled frames gave identical pixel bounds for that label. The previous opening, reviewed in its 33.067-second clip at 1.6× speed, followed a −0.10 estimate that became +0.90. In the new cut, the viewer can follow what changes in precision while keeping track of one estimate.

At 0:14.900 the question switches to an intact method title. The caption says how far above or below forecast each patient finished. B is 0.2 g/dL below forecast and C is 0.2 above. The observed range narrows from 1.3 to 0.2 in transfusion and from 0.9 to 0.4 in usual care. These are ranges of two patient values within one draw. The next two chapters establish what happens to the treatment estimate across draws.

## Randomization and precision

The opening A/D assignment carries across the first cut. Treating A/B creates a fixed-forecast gap of −1.0, and reversing their assignments yields +1.0. Each pair and its reverse cancel under the stated equal probabilities. Subtracting a fixed multiple of this zero-mean gap preserves the mean randomized treatment contrast. The hypothetical table then shows both treatment outcomes for all four patients before returning to the one outcome observed per person.

I enumerated all six equally likely assignments from the displayed values. The mean estimate is +1.00 g/dL before and after adjustment. The exact randomization standard error falls from 0.6455 to 0.1826 g/dL, matching the on-screen 0.65 and 0.18. A/D stays at +1.00. At 1:14.367 the A/C estimate crosses the truth, increasing its absolute error from 0.2 to 0.3. A learner check could ask why the A/C estimate worsened while overall precision improved.

## Planning and clinical inference

The planning model states equal allocation, a continuous outcome, a common additive effect and an appropriately scaled baseline forecast. It separates within-arm outcome variance, variance of the treatment estimate at fixed N, and standard error. When baseline explains 50% of within-arm variance, the relative standard error falls to √0.50 ≈ 0.71. Both rows keep 1,000 patients through the question at 1:54.667. At 1:56.667, 2,000 unadjusted patients give the same modeled precision as 1,000 adjusted patients.

In the previous export, the planning table obscured the entire sepsis example. In both final MP4s, the last planning picture is at 1:58.367. The separate sepsis trial appears on a clear background at 1:58.400. A clinician or model supplies usual-care risk before randomization. Predicted mortality is 35% versus 30%, while observed mortality is 29% versus 30%. Subtracting +5 percentage points from −1 yields −6, or six fewer deaths per 100 patients. The film specifies the 28-day risk difference for all randomized patients and an interval suited to the estimator and design.

The muted ending identifies a separate liberal-versus-restrictive transfusion trial, 24-hour mean hemoglobin and a prespecified rise of +1.00 g/dL. The two estimates stay at zero as the lower interval contracts. The unadjusted two-sided 95% interval is −1.20 to +1.20 g/dL and includes the threshold. The adjusted interval is −0.85 to +0.85 and excludes it. Direct labels, endpoints and distinct point shapes carry the comparison without color. The held final sentence explains that smaller rises, zero and falls within the interval remain compatible.

## Viewing and sound

I inspected the outgoing and incoming pictures at 0:31.300, 0:51.767, 1:25.467 and 2:21.333. I compared 13 native-rate frame samples from the revised opening with 13 from the accelerated reference. The 45 caption cues use at most two lines and 42 characters per line, with a maximum of 17 characters per second. Offline speech recognition recovered the signed-deviation instruction, both standard errors, the enrollment comparison, six fewer deaths per 100, and both final interval endpoints. It confused some spoken patient letters. Their row labels and captions identify the affected assignments. The common mono audio measures −18.0 LUFS and −2.9 dBTP. Human listening and learner comprehension remain untested.

## Reviewed files

Both 1920 × 1080 files run 2:54.967 at 30 frames/s, with 5,249 pictures. The [frame index](observed-frames.json) records individual observations and the earlier editorial corrections.

| Payload | SHA-256 |
| --- | --- |
| `covariate-adjustment.mp4` | `5e91fa9f38238879e5bc1b0f9b8119a3eb71d6a0b6a54b7dd4757f7a6c6de68d` |
| `covariate-adjustment.captioned.mp4` | `a0b14b12c0fb5d715a498607fcf1b587b7ad97050160428270488ab8384517c9` |
| AAC shared by both films | `8cff7813db9f8004e91ee61d5f840322be7c778e5ceeff7e43d1b9c537784a1b` |
