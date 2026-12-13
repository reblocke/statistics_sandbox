# When could 1,000 participants give the precision of 2,000?

Suppose two individually randomized trials ask the same question about a continuous follow-up measurement. Both allocate half the participants to each arm and measure the outcome in everyone. In this illustration, treatment adds the same amount at every baseline value. The arms share a linear relationship between baseline and follow-up and have the same within-arm outcome variance.

Suppose the prespecified baseline predictor explains **half the within-arm variance** in follow-up. At the same sample size, adjustment then leaves about half the sampling variance in the treatment-effect estimate. Its standard error falls to about 71% of the unadjusted standard error, because standard error is the square root of variance. Individual patients still have the same observed outcomes.

| Analysis | Total participants | Participants per arm | Approximate variance of the estimated mean difference |
|---|---:|---:|---:|
| Compare the two follow-up means | 2,000 | 1,000 | 4σ² / 2,000 |
| Adjust for the baseline predictor | 1,000 | 500 | 4 × 0.5σ² / 1,000 |

Here σ² is the within-arm variance of individual outcomes before adjustment. The two expressions are equal, so these analyses have approximately the same precision. The calculation assumes the stated predictive performance in the trial population. Estimating the adjustment from finite data can cost precision, especially in small trials. [Borm, Fransen and Lemmens on sample size with baseline adjustment](https://pubmed.ncbi.nlm.nih.gov/17998077/)

The film’s sepsis example illustrates subtraction on the mortality risk-difference scale. To plan a mortality trial, the relevant quantities include arm risks, the prognostic information available at baseline, the chosen estimator, and the randomization design. The continuous-outcome calculation above applies to its own setting.

## What did the four patients contribute?

The prespecified forecast in the transfusion example is each patient's baseline hemoglobin. When A and B receive transfusion, the observed follow-up measurements exceed their forecasts by 1.1 and 0.8 g/dL. For C and D under usual care, the differences are +0.2 and −0.1 g/dL. Comparing the randomized groups gives 0.95 − 0.05 = +0.90 g/dL. Each patient contributes one observed outcome. An individual change from baseline can also reflect the course of illness or measurement variation.

Random assignment identifies the comparison of treatment strategies. With a fixed cohort, complete randomization and follow-up, consistency and no interference between patients, the observed difference in arm means is unbiased for the cohort's average effect of assignment. In this balanced trial each assignment and its equally probable reverse have opposite differences in mean baseline forecast. Subtracting a fixed multiple of that difference preserves the expected estimate, even if every patient's forecast is inaccurate.

The six moving dots are six estimates from the same four hypothetical patients. Write the observed difference as the true average effect plus the difference in forecasts plus the remaining error. A correction of size *w* leaves the remaining error and (1 − *w*) times the forecast difference. Those two components can point in opposite directions. The adjusted AC estimate moves farther from the truth even though the six estimates as a group have a smaller standard deviation. The film can draw the truth line because the example specifies both potential outcomes for each patient. The calculation of each estimate uses only observed outcomes and fixed forecasts.

The mean and standard deviation (SD) of the six equally likely estimates are shown below. All entries are in g/dL. In the AC draw, the onefold correction increases the distance from +1.0 even as the SD falls.

| Amount of the forecast gap subtracted | Mean estimate | SD across assignments | Estimate when A and C are treated |
|---|---:|---:|---:|
| None | +1.00 | 0.65 | +0.8 |
| Once | +1.00 | 0.18 | +1.3 |
| Three times | +1.00 | 1.33 | +2.3 |

## How would this work in a mortality trial?

Record usual-care risk forecasts using information available before treatment assignment. The film’s 10% and 70% forecasts illustrate two clinical presentations. The hypothetical 100-patient treatment and control arms have mean forecasts of 35% and 30% and observed mortality of 29% and 30%. The target is the difference in 28-day mortality risk across all randomized patients. The fixed-score estimate subtracts the five-percentage-point forecast gap from the observed difference of −1 percentage point.

Prespecify the prognostic measurements, target effect, estimator and confidence interval. A regression that learns its coefficients from trial outcomes can yield different coefficients under another assignment. Its finite-sample bias and confidence interval require their own justification given the estimator and randomization design. [Lin on regression adjustment in randomized experiments](https://doi.org/10.1214/12-AOAS583)

In the separate closing example both risk-difference estimates are zero. The 95% interval from −6 to +6 deaths per 100 includes the prespecified clinically important thresholds of ±5. The interval from −4.2 to +4.2 excludes effects of that size in either direction. It remains compatible with zero and with smaller benefits or harms.
