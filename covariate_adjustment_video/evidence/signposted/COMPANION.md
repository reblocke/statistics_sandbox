# When could 1,000 participants give the precision of 2,000?

Suppose two individually randomized trials ask the same question about a continuous follow-up measurement. Both allocate half the participants to each arm and measure the outcome in everyone. In this illustration, treatment adds the same amount at every baseline value. The arms share a linear relationship between baseline and follow-up and have the same within-arm outcome variance.

Let σ² be the within-arm variance of follow-up hemoglobin, and let R² be the fraction explained by an appropriately scaled baseline forecast in this trial population. With N participants in total, the unadjusted mean difference has variance 4σ²/N. Adjustment leaves approximately 4σ²(1 − R²)/N. The standard error is the square root of that variance.

| Within-arm variance explained | Variance left at the same N | Standard error left at the same N | Unadjusted enrollment giving the precision of 1,000 adjusted participants |
|---:|---:|---:|---:|
| 50% | 0.50 | √0.50 ≈ 0.71 | 2,000 |
| 75% | 0.25 | √0.25 = 0.50 | 4,000 |

To read the first row, start both trials at 1,000 participants. Adjustment halves the variance, so the adjusted standard error is about 71% as large. Doubling the unadjusted enrollment also halves its variance. The two standard errors now match. To halve the **standard error**, the variance must fall to one quarter, as in the second row. In general, matching the precision of an adjusted trial with N participants takes approximately N/(1 − R²) unadjusted participants under these assumptions. When the trial itself supplies the fitted coefficients, estimating them can cost precision, particularly in small samples. [Borm, Fransen and Lemmens on sample size with baseline adjustment](https://pubmed.ncbi.nlm.nih.gov/17998077/)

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

Record usual-care risk forecasts using information available before treatment assignment. The film’s 10% and 70% forecasts illustrate two clinical presentations. The hypothetical 100-patient treatment and control arms have mean forecasts of 35% and 30% and observed mortality of 29% and 30%. The target is the difference in 28-day mortality risk across all randomized patients. The arm difference in mean forecasts is 35% − 30% = +5 percentage points. The observed risk difference is 29% − 30% = −1 percentage point. Subtracting the forecast difference gives an adjusted estimate of −1 − (+5) = −6 percentage points.

Prespecify the prognostic measurements, target effect, estimator and confidence interval. A regression that learns its coefficients from trial outcomes can yield different coefficients under another assignment. Its finite-sample bias and confidence interval require their own justification given the estimator and randomization design. [Lin on regression adjustment in randomized experiments](https://doi.org/10.1214/12-AOAS583)

## Could the more liberal transfusion strategy raise mean hemoglobin by at least 1 g/dL?

The closing trial is a separate hypothetical comparison of liberal and restrictive transfusion strategies. Its prespecified question concerns a rise of at least 1.00 g/dL in mean hemoglobin at 24 hours, measured as liberal minus restrictive. Both point estimates are 0 g/dL.

The unadjusted two-sided 95% confidence interval runs from −1.20 to +1.20 g/dL. It includes +1.00. The adjusted interval runs from −0.85 to +0.85 g/dL. Its upper bound is below +1.00, so this interval excludes a rise of at least 1 g/dL. Smaller rises up to +0.85, zero and decreases down to −0.85 g/dL remain compatible with the data and analysis. The 1 g/dL mark belongs to this trial’s question.
