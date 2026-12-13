# Can adjustment help when the groups start alike?

The film opens on one possible draw of a four-patient transfusion trial. Patients A and D receive transfusion. B and C receive usual care. Each patient's baseline hemoglobin is their fixed forecast. Both groups average 7.75 g/dL at baseline.

| Randomized arm | Patients | Forecasts (g/dL) | Observed follow-up (g/dL) | Observed minus forecast (g/dL) |
|---|---|---|---|---|
| Transfusion | A, D | 7.0, 8.5 | 8.1, 9.4 | +1.1, +0.9 |
| Usual care | B, C | 7.5, 8.0 | 7.3, 8.2 | −0.2, +0.2 |

The follow-up means differ by 8.75 − 7.75 = +1.00 g/dL. The residual means differ by 1.00 − 0.00 = +1.00 g/dL. Subtracting the same average forecast from both sides preserves the contrast. Look within each arm, though. The two treated patients were 1.3 g/dL apart at follow-up and their residuals are 0.2 apart. The usual-care patients go from 0.9 apart to 0.4. Each patient's measured outcome and assigned group stay the same throughout.

### Which standard error?

In this invented cohort we know all four patients’ outcomes under both assignments. Under complete randomization, every pair has a one-in-six chance of receiving treatment. We can therefore calculate the **exact randomization standard error** by taking the population standard deviation of the six possible estimates. It falls from √(5/12) = 0.65 to √(1/30) = 0.18 g/dL. An investigator actually conducting the trial sees only the assigned outcome for each patient.

A second calculation uses just the opening draw. An illustrative estimated standard error for a difference in means is √(s²_treatment/2 + s²_control/2), using the sample variance in each two-person arm. From the observed outcomes it is √(5/8) = 0.79 g/dL. From the fixed-score residuals it is √(1/20) = 0.22 g/dL. Each arm variance is estimated with just one degree of freedom. These values illustrate the role of within-arm spread and would be a fragile basis for a confidence interval. The film uses the six-assignment calculation.

The distinction between a balanced **draw** and a balanced **design** matters. Suppose a design allowed only AD and BC to be treated. Every permitted assignment would have identical arm forecast means. Subtracting the forecast gap would then leave every estimate unchanged, so both estimators would have exactly the same randomization standard error under that design.

### Why can we subtract the gap?

Randomization identifies the comparison of strategies. With a fixed cohort, complete randomization and follow-up, consistency and no interference, the difference in arm means is unbiased for the cohort's average effect of assignment. Write the adjusted estimate as the raw estimate minus *w* times the difference in mean forecasts. For each draw in this balanced design, its equally likely reverse changes the sign of the forecast gap. The average gap is zero for any fixed forecasts. Any fixed *w* therefore preserves the expected estimate. Forecast quality and scale determine how much the six estimates spread out.

| Amount of the forecast gap subtracted | Mean estimate (g/dL) | Randomization SE (g/dL) | Estimate when A and C are treated (g/dL) |
|---|---:|---:|---:|
| None | +1.00 | 0.65 | +0.8 |
| Once | +1.00 | 0.18 | +1.3 |
| Three times | +1.00 | 1.33 | +2.3 |

The AC estimate moves farther from +1 under onefold subtraction even as the six estimates become less variable. Subtracting three times the gap overshoots and makes this estimator less precise than the raw comparison.

## When could 1,000 participants give the precision of 2,000?

Suppose two individually randomized trials ask the same question about a continuous follow-up measurement. Both allocate half the participants to each arm and measure the outcome in everyone. In this illustration, treatment adds the same amount at every baseline value. The arms share a linear relationship between baseline and follow-up and have the same within-arm outcome variance.

Why can the forecast help? Within either arm, the variance of the outcome has two parts. With X denoting baseline information and Y(z) the outcome under assignment z,

**Var(Y(z)) = Var(E[Y(z) | X]) + E[Var(Y(z) | X)].**

Patients enter with different expected outcomes. Even among patients with the same expected outcome, outcomes vary. Subtracting the correct conditional mean leaves that second part. For a linear projection the corresponding fitted and residual components are also uncorrelated. An arbitrary fixed score can leave more variation than the raw outcome.

Let σ² be the within-arm variance of follow-up hemoglobin, and let R² be the fraction explained by an appropriately scaled baseline forecast in this trial population. With N participants in total, the unadjusted mean difference has variance 4σ²/N. Adjustment leaves approximately 4σ²(1 − R²)/N. The standard error is the square root of that variance.

| Within-arm variance explained | Variance left at the same N | Standard error left at the same N | Unadjusted enrollment giving the precision of 1,000 adjusted participants |
|---:|---:|---:|---:|
| 50% | 0.50 | √0.50 ≈ 0.71 | 2,000 |
| 75% | 0.25 | √0.25 = 0.50 | 4,000 |

To read the first row, start both trials at 1,000 participants. Adjustment halves the variance, so the adjusted standard error is about 71% as large. Doubling the unadjusted enrollment also halves its variance. The two standard errors now match. To halve the **standard error**, the variance must fall to one quarter, as in the second row. In general, matching the precision of an adjusted trial with N participants takes approximately N/(1 − R²) unadjusted participants under these assumptions. When the trial itself supplies the fitted coefficients, estimating them can cost precision, particularly in small samples. [Borm, Fransen and Lemmens on sample size with baseline adjustment](https://pubmed.ncbi.nlm.nih.gov/17998077/)

The film’s sepsis example illustrates subtraction on the mortality risk-difference scale. To plan a mortality trial, the relevant quantities include arm risks, the prognostic information available at baseline, the chosen estimator, and the randomization design. The continuous-outcome calculation above applies to its own setting.

## How would this work in a mortality trial?

Record usual-care risk forecasts using information available before treatment assignment. For example, two patients could have usual-care risk forecasts of 10% and 70%. The hypothetical 100-patient treatment and control arms have mean forecasts of 35% and 30% and observed mortality of 29% and 30%. The target is the difference in 28-day mortality risk across all randomized patients. The arm difference in mean forecasts is 35% − 30% = +5 percentage points. The observed risk difference is 29% − 30% = −1 percentage point. Subtracting the forecast difference gives an adjusted estimate of −1 − (+5) = −6 percentage points.

Prespecify the prognostic measurements, target effect, estimator and confidence interval. A regression that learns its coefficients from trial outcomes can yield different coefficients under another assignment. Its finite-sample bias and confidence interval require their own justification given the estimator and randomization design. [FDA guidance on adjusting for covariates](https://www.fda.gov/media/148910/download) · [Lin on regression adjustment in randomized experiments](https://doi.org/10.1214/12-AOAS583)

## Could the more liberal transfusion strategy raise mean hemoglobin by at least 1 g/dL?

The closing trial is a separate hypothetical comparison of liberal and restrictive transfusion strategies. Its prespecified question concerns a rise of at least 1.00 g/dL in mean hemoglobin at 24 hours, measured as liberal minus restrictive. Both point estimates are 0 g/dL.

The unadjusted two-sided 95% confidence interval runs from −1.20 to +1.20 g/dL. It includes +1.00. The adjusted interval runs from −0.85 to +0.85 g/dL. Its upper bound is below +1.00, so this interval excludes a rise of at least 1 g/dL. Smaller rises up to +0.85, zero and decreases down to −0.85 g/dL remain compatible with the data and analysis. The 1 g/dL mark belongs to this trial’s question.
