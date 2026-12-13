# When could 1,000 participants give the precision of 2,000?

Suppose two individually randomized trials ask the same question about a continuous follow-up measurement. Both allocate half the participants to each arm and measure the outcome in everyone. In this illustration, treatment adds the same amount at every baseline value. The arms share a linear relationship between baseline and follow-up and have the same within-arm outcome variance.

Suppose the prespecified baseline predictor explains **half the within-arm variance** in follow-up. At the same sample size, adjustment then leaves about half the sampling variance in the treatment-effect estimate. Its standard error falls to about 71% of the unadjusted standard error, because standard error is the square root of variance. Individual patients still have the same observed outcomes.

| Analysis | Total participants | Participants per arm | Approximate variance of the estimated mean difference |
|---|---:|---:|---:|
| Compare the two follow-up means | 2,000 | 1,000 | 4σ² / 2,000 |
| Adjust for the baseline predictor | 1,000 | 500 | 4 × 0.5σ² / 1,000 |

Here σ² is the within-arm variance of individual outcomes before adjustment. The two expressions are equal, so these analyses have approximately the same precision. The calculation assumes the stated predictive performance in the trial population. Estimating the adjustment from finite data can cost precision, especially in small trials. [Borm, Fransen and Lemmens on sample size with baseline adjustment](https://pubmed.ncbi.nlm.nih.gov/17998077/)

The film’s sepsis example illustrates subtraction on the mortality risk-difference scale. To plan a mortality trial, the relevant quantities include arm risks, the prognostic information available at baseline, the chosen estimator, and the randomization design. The continuous-outcome calculation above applies to its own setting.

## How this relates to the four patients

The four-patient example asks a different question. With those patients fixed, each of six possible assignments produces one treatment-effect estimate. The forecast difference averages to zero under randomization. A rule and weight fixed in advance therefore preserve the mean estimate, even with poor forecasts. Precision depends on how well the correction tracks the error in the unadjusted difference. Fitting coefficients to outcomes from the trial requires a justification for the fitted estimator and its uncertainty. [Lin on regression adjustment in randomized experiments](https://doi.org/10.1214/12-AOAS583)
