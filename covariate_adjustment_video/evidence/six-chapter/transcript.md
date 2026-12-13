# Why adjust for covariates in a randomized trial?

## 00:00:00.000 · Same trial, opposite signs

In this randomized transfusion trial, the unadjusted hemoglobin difference is minus a tenth of a gram per deciliter.

With adjustment, it's plus nine tenths of a gram per deciliter.

Both analyses use the same outcomes. Why did the sign change?

## 00:00:18.600 · What did baseline hemoglobin predict?

Both arms supplied these outcomes.

By chance, the treated patients started one gram per deciliter lower.

Under usual care, who would you expect to finish lower?

We chose baseline hemoglobin as our usual-care forecast before the draw.

Subtract the forecast gap. That leaves a positive difference of nine tenths of a gram per deciliter.

What if our forecasts were wrong?

## 00:00:48.433 · Why does the correction cancel?

Hold the forecasts fixed. Each pair had the same chance of treatment. What happens to the forecast gap if we reverse the assignments?

The forecasts stay with the patients. The arm means trade places. Minus one becomes plus one. Their average is zero.

Every draw in this balanced trial has an equally likely reverse. The next pair cancels, too. The last pair has no gap.

Try arbitrary scores, fixed before randomization. With A and B treated, their group scores three points lower.

With C and D treated, the treated mean is three points higher. An unrelated score gap averages to zero, too. It can still add noise.

For hemoglobin, randomization makes the observed difference unbiased for the average effect of assignment in these four patients.

We follow all four. Each outcome corresponds to the treatment assigned, and one patient's assignment does not affect another's outcome.

We fixed the forecasting rule and its multiplier before randomization. Now subtract that multiple of the forecast gap from the observed difference. What happens to the mean of the treatment estimates?

The observed difference averages to the true effect. The correction averages to zero, so the adjusted estimate has the same mean. We can see what happens to its spread by trying all six assignments.

## 00:02:26.733 · What changes across six assignments?

For these four invented patients, we can specify both outcomes. Transfusion raises hemoglobin by one gram per deciliter in all four.

Give A and B the transfusion. In a real trial, we see just the outcome under each patient's assignment. Here we know the true average effect. The vertical line marks plus one.

Their unadjusted estimate is minus zero point one. Their lower starting hemoglobin predicted a gap in that direction. Follow the same draw to its adjusted estimate, plus zero point nine.

Now give A and C the transfusion. Their estimate is plus zero point eight. Subtract their forecast gap of minus a half. Adjustment carries the estimate past the truth to plus one point three. This time the error grows from two tenths to three tenths.

Add the four remaining treated pairs. Each assignment is equally likely. Each dot represents an estimate from one assignment of the same four patients. Where two assignments give the same estimate, the dots are stacked.

Two draws moved closer to the truth, two moved farther, and two stayed put. At both extremes, the baseline gap explains much of the error. Across all six assignments, both rows average exactly one. The unadjusted standard deviation is zero point six five. With adjustment, it falls to zero point one eight grams per deciliter.

Tripling the correction keeps the mean at one. The standard deviation rises to one point three three, wider than before adjustment. The correction was too large for the error.

## 00:04:17.567 · The same calculation in sepsis

Consider a randomized sepsis trial measuring mortality at twenty-eight days. Before assignment, we fix a score using age and organ failure at enrollment. It forecasts each patient's risk of death under usual care.

The average forecast is thirty-five percent in the treatment arm and thirty percent in control. By chance, the treatment group starts five percentage points higher.

Now count the deaths. Each group has a hundred patients. Twenty-nine die in treatment and thirty in control. The observed difference is minus one percentage point.

Follow the arrow from the forecast gap to the observed gap. Minus one minus five gives minus six percentage points.

The adjusted estimate favors treatment. Both randomized groups supplied the observed deaths. Imperfect forecasts can still track chance differences in prognosis.

## 00:05:18.867 · Which effects can the trial exclude?

Choose prognostic measurements taken before assignment. Keep the same target, the difference in mortality risk across all randomized patients.

Our proof kept the scores and their weights fixed. If a regression fits its weights to the trial outcomes, another assignment can give different weights. Use an interval justified for that estimator and randomization.

In a separate mortality trial, both analyses estimate zero difference.

Before seeing the results, clinicians chose five fewer deaths per hundred as an important benefit, and five more as important harm.

The unadjusted ninety-five percent interval spans minus six to plus six deaths per hundred.

With adjustment, the point estimate stays at zero. The interval now runs from minus four point two to plus four point two deaths per hundred.

The wider interval allows both an important benefit and important harm. The narrower interval excludes effects that large in either direction. A smaller benefit, a smaller harm, and zero all remain compatible with the data.
