# Why adjust for covariates in a randomized trial?

## 00:00:00.000 · Why did the estimate change sign?

We randomize four patients to transfusion or usual care. Mean follow-up hemoglobin in the transfusion arm is a tenth of a gram per deciliter lower.

That arm started a full gram lower.

Before randomization, we chose baseline hemoglobin to forecast follow-up under usual care.

Subtract that forecast gap. The adjusted estimate is plus zero point nine grams per deciliter.

The groups finished much closer together than their forecasts suggested. Both groups supplied the outcomes we used for the comparison. Why trust an adjustment that changes the sign of a randomized result?

## 00:00:44.200 · What cancels under randomization?

Set the measured outcomes aside. Keep just the four baseline forecasts. Each pair had the same chance of receiving transfusion.

With A and B treated, the forecast difference was minus one. What if the other two patients drew treatment?

The forecasts stay with the patients. The group means trade places. The difference becomes plus one. These two draws cancel on average.

Every draw here has an equally likely reverse. The next pair cancels too. The last pair has no forecast gap.

Even a poor forecast cancels as long as it stays fixed across assignments. Multiplying that gap by a fixed number still gives an average of zero.

Randomization gives us the treatment comparison. Across assignments, the observed difference averages to the mean effect of assignment for these four patients.

We follow all four. Each outcome corresponds to the patient's assignment, and one patient's assignment has no effect on another's outcome.

Subtracting a correction that averages to zero preserves that same mean. What happens to the spread of the estimates?

## 00:02:03.433 · How much do six estimates vary?

We can answer that exactly for these four invented patients. Each has two follow-up values, one with and one without transfusion. In our example, transfusion adds one gram per deciliter for every patient.

In a real trial we see only the outcome under the treatment assigned. Here we can work out the outcomes for all six draws. The vertical line marks the true average effect, plus one.

Start with our opening draw, A and B treated. The circle shows the observed difference, minus zero point one. Subtract the forecast gap and follow that draw to plus zero point nine. Here adjustment brings the estimate close to the truth.

Now give A and C the transfusion. The raw estimate is zero point eight. Their forecast gap is minus a half. Where will the correction put them?

The estimate crosses the true effect and lands at one point three. Its distance from the truth grew from two tenths to three tenths.

Add the remaining draws. Each dot in a row is equally likely. Equal estimates appear one above the other. Two estimates got closer, two went farther, and two stayed put.

At the two extremes, one transfusion group started lower and the other higher. Subtracting the forecast gaps pulls both extreme estimates toward the center.

Average all six estimates in either row. Both averages are exactly one. The unadjusted standard deviation is zero point six five. With adjustment, it falls to zero point one eight grams per deciliter. That spread tells us how sensitive our result is to who drew treatment.

## 00:03:57.500 · What if the correction is too large?

How much of the forecast gap should we subtract? Suppose the protocol had specified three times the gap. Keep the same patients, forecasts and assignments.

Watch the six adjusted estimates as we increase the correction. Four move farther out. The two draws with no forecast gap stay put.

The standard deviation is now one point three three grams per deciliter. That's wider than the original unadjusted spread. The average stays at plus one.

We gain precision when the forecast gap tracks the estimation error and we subtract it at a sensible scale. An irrelevant forecast can add noise too.

## 00:04:41.867 · From hemoglobin to mortality risk

Consider a randomized sepsis trial. The outcome is death by day twenty-eight. Before randomization, we choose a rule that uses age and baseline organ failure to forecast each patient's risk of death under usual care.

The average forecast is thirty-five percent in the treatment arm and thirty percent in control. By chance, the treatment arm starts five percentage points higher.

Now look at the deaths we observe in those same patients. Mortality is twenty-nine percent in treatment and thirty percent in control. The observed difference is minus one percentage point.

Subtract the forecast gap from the observed gap. Minus one minus five gives an adjusted difference of minus six percentage points.

The estimate favors treatment. Both randomized arms supplied the observed deaths. Their baseline risks tell us how much of a gap to expect under usual care.

## 00:05:43.900 · What changes with a fitted regression?

Suppose your trial protocol calls for regression adjustment. Which parts of that analysis would stay the same if you randomized again? In our example, each patient's prognostic score was fixed in advance. We also fixed how much of the score difference to subtract.

A trial can name the predictors and the regression in advance, then estimate the coefficients from the trial outcomes. A different assignment can reveal different outcomes for the same patients. The fitted coefficients can change with them.

The exact unbiasedness proof depended on keeping the scores and multiplier fixed. For a fitted regression, the justification depends on the estimator and design. Some methods rely on an approximation that improves with sample size.

For the sepsis trial, choose predictors measured before randomization. Specify how the analysis will estimate the difference in mortality risk across all randomized patients. Use a confidence interval that accounts for the estimator and the trial design.

## 00:06:55.700 · Which effects does the interval exclude?

Consider a separate mortality trial. Both analyses estimate zero difference in the risk of death between the treatment and control arms.

Suppose five fewer deaths per hundred patients would be an important benefit, and five additional deaths per hundred would meet our threshold for harm. Mark those thresholds before looking at the results.

The unadjusted ninety-five percent confidence interval runs from minus six to plus six percentage points.

With adjustment, the estimate is still zero. The adjusted confidence interval runs from minus four point two to plus four point two percentage points.

Which interval still allows five additional deaths per hundred treated?

The unadjusted interval includes that much harm. It also includes a benefit of the same size. The adjusted interval excludes effects that large in either direction. A smaller benefit, a smaller harm, and zero effect all remain compatible with the adjusted result.
