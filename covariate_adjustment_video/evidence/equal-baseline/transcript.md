# Why adjust for covariates in a randomized trial?

## 00:00:00.000 · Can precision improve when both groups start alike?

Randomize four patients to transfusion or usual care. If both arms start at the same mean, can we still gain precision?

The mean hemoglobin is one gram per deciliter higher in the transfusion arm.

Before the draw, we set each patient's forecast under usual care to their baseline value.

Set each forecast to zero. Keep how far above or below it the patient finished. This is covariate adjustment. Do the same for usual care. One finishes below forecast, one above.

Now the two adjusted values in each arm lie closer together. The treatment difference stays at one gram per deciliter.

## 00:00:31.300 · Why can we subtract a forecast gap?

Why subtract a gap in a fixed forecast that can be wrong? In a new draw, treating A and B puts the forecast gap at minus one.

Flip the groups and the gap is plus one.

Every draw and its reverse are equally likely, so the gaps average zero.

Randomization centers the raw estimate on the true cohort effect. Subtract a fixed multiple of that zero-mean gap, and it stays there.

## 00:00:51.767 · How much do the six estimates vary?

Here we can see both outcomes for each made-up patient. Transfusion adds one gram per deciliter for all four. In a real trial we see only the one for the treatment assigned.

One dot is one raw estimate. Each of the six draws is equally likely.

The standard deviation of all six is the exact standard error. Here it's point six five grams per deciliter.

Subtract each draw's forecast gap. A and D stay put. A and C actually move farther from the true effect.

Yet across all six, the standard error falls to point one eight grams per deciliter. Baseline helped us predict follow-up, so the same patients give a more precise estimate.

## 00:01:25.467 · How does explained variance change precision?

Set the four patients aside for this planning model. How does explained variance change precision? Take two new, balanced trials of a thousand patients each.

The whole bar shows how much patients in the same arm vary in their outcomes. The baseline forecast explains half. Half remains.

At the same trial size, compare the arm means of those residuals. The variance of the treatment estimate falls by half. Take the square root. Its standard error is about point seven one times what it was.

Hold the adjusted trial at a thousand. How many more patients must we add to the unadjusted trial? Now two thousand give the same precision as one thousand with the forecast.

In a sepsis trial, fix a clinician's or model's usual-care risk forecast before the draw.

Predicted risk is thirty-five versus thirty percent. Observed mortality is twenty-nine versus thirty percent.

The forecast gap is plus five. Subtract it from minus one. That leaves six fewer deaths per hundred.

Prespecify the risk difference at day twenty-eight for all randomized patients. Use an interval that fits the estimator and trial design.

## 00:02:21.333 · Could either analysis rule out a 1 g/dL rise?

In a new trial, suppose we compare liberal and restrictive transfusion.

The outcome is mean hemoglobin at twenty-four hours, liberal minus restrictive. Could either analysis rule out the prespecified rise of one gram per deciliter?

Both estimates sit at zero. We need the upper limit to answer the question about a rise.

The unadjusted two-sided ninety-five percent interval runs from minus one point two to plus one point two.

With adjustment, the endpoints are minus point eight five and plus point eight five.

The wide interval still crosses one. Only the adjusted analysis rules out a rise that large. A smaller rise, zero or a fall can still fit these data.
