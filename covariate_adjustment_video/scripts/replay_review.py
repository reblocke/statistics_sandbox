#!/usr/bin/env python3
"""Replay the quantitative, picture and sound checks for the installed edition."""

import argparse
from fractions import Fraction
from itertools import combinations
import math
from pathlib import Path
from statistics import mean, pvariance, variance
from tempfile import TemporaryDirectory
import time
import wave

import numpy as np

from covariate_adjustment.statistics import efficiency_examples, enumerate_assignments, trial

if __package__:
    from . import build
    from .check_intelligibility import delivered_ranges
    from .review_frames import frames, write_strip
else:
    import build
    from check_intelligibility import delivered_ranges
    from review_frames import frames, write_strip


REVIEW = build.BUILD / "review" / "replay"
CLEAN = build.OUT / f"{build.NAME}.mp4"
CAPTIONED = build.OUT / f"{build.NAME}.captioned.mp4"

# Each completed picture state corresponds to this authored beat and zero-based cue.
SEVEN_CHAPTER_REVEALS = {
    "01": [
        ("observed-arm-means", "observed", 1), ("observed-difference", "observed", 2),
        ("baseline-gap", "starting", 0), ("prespecified-forecast", "forecast", 0),
        ("adjusted-estimate", "correction", 1),
    ],
    "02": [
        ("negative-forecast-gap", "swap", 0), ("positive-forecast-gap", "reverse", 1),
        ("all-pairs-cancel", "pairs", 1), ("fixed-multiplier", "fixed", 1),
        ("observed-difference-target", "target", 1), ("same-mean-effect", "subtract", 0),
    ],
    "03": [
        ("potential-outcomes-true-effect", "world", 2), ("known-effect-reference-line", "axis", 2),
        ("ab-unadjusted", "ab", 1), ("ab-adjusted-closer", "ab", 2), ("ac-unadjusted", "ac", 0),
        ("ac-adjusted-farther", "ac_move", 0), ("six-equally-weighted-assignments", "others", 0),
        ("forecast-imbalance-explains-extremes", "extremes", 1), ("both-means-at-truth", "spread", 0),
        ("standard-deviations-on-common-scale", "spread", 2),
    ],
    "04": [
        ("triple-correction", "move", 0), ("triple-standard-deviation", "spread", 0),
        ("triple-mean-at-truth", "spread", 2),
    ],
    "05": [
        ("forecast-risk-difference", "forecast", 2), ("observed-risk-difference", "observe", 2),
        ("adjusted-risk-difference", "correct", 1), ("observed-trial-risks-retained", "interpret", 1),
    ],
    "06": [
        ("same-correction-rule-across-assignments", "fixed", 3),
        ("refitting-can-change-coefficients", "refit", 3),
        ("finite-sample-proof-boundary", "boundary", 1), ("prespecified-trial-analysis", "plan", 3),
    ],
    "07": [
        ("same-mortality-point-estimate", "trial", 0), ("benefit-threshold", "threshold", 0),
        ("harm-threshold", "threshold", 1), ("wide-confidence-limits", "wide", 1),
        ("narrow-confidence-limits", "narrow", 2), ("wide-interval-reaches-both-important-effects", "read", 1),
        ("narrow-interval-ends-inside-both-thresholds", "read", 2),
    ],
}

SIX_CHAPTER_REVEALS = {
    "01": [
        ("opening-unadjusted", "opening-raw", -1), ("opening-adjusted", "opening-adjusted", -1),
        ("same-four-observed-outcomes", "same-patients", 0),
    ],
    "02": [
        ("observed-arm-means", "observed", 0), ("baseline-gap", "baseline", 0),
        ("prespecified-forecast", "forecast", 0), ("forecast-to-observed-distance", "correct", 1),
        ("fixed-forecasts-for-reversal", "objection", 0),
    ],
    "03": [
        ("negative-forecast-gap", "swap", 0), ("positive-forecast-gap", "reverse", 1),
        ("pair-midpoint-zero", "reverse", 2), ("all-pairs-cancel", "pairs", 1),
        ("arbitrary-negative-gap", "arbitrary", 1), ("arbitrary-positive-gap", "reswap", 0),
        ("arbitrary-cancellation", "reswap", 1), ("observed-difference-target", "target", 1),
        ("design-assumptions", "conditions", 1), ("mean-adjusted-question", "subtract", 2),
        ("same-mean-effect", "answer", 1), ("six-possible-treated-pairs", "answer", 2),
    ],
    "04": [
        ("potential-outcomes-both-values", "world", 0), ("potential-outcomes-true-effect", "world", 1),
        ("one-outcome-observed-per-patient", "assigned", 1), ("known-effect-reference-line", "assigned", 2),
        ("ab-unadjusted", "ab", 0), ("ab-adjusted-closer", "ab", 2),
        ("ac-unadjusted", "ac", 0), ("ac-adjusted-farther", "ac", 2),
        ("ac-absolute-error-grows", "ac", 3), ("six-equally-weighted-assignments", "six", 1),
        ("stacked-tied-assignments", "six", 2), ("forecast-imbalance-explains-extremes", "spread", 1),
        ("both-means-at-truth", "spread", 2), ("unadjusted-standard-deviation", "spread", 3),
        ("standard-deviations-on-common-scale", "spread", 4),
        ("triple-correction", "triple", 0), ("triple-standard-deviation", "triple", 1),
    ],
    "05": [
        ("risk-rule-fixed-before-randomization", "trial", 2), ("forecast-risk-difference", "forecast", 2),
        ("observed-risk-difference", "observe", 2), ("forecast-to-observed-arrow", "correct", 0),
        ("adjusted-risk-difference", "correct", 1),
        ("observed-trial-risks-retained", "interpret", 1),
    ],
    "06": [
        ("baseline-predictors", "plan", 0), ("marginal-risk-target", "plan", 2),
        ("fixed-score-boundary", "fit", 0), ("coefficients-can-change", "fit", 2),
        ("design-based-interval", "fit", 3), ("same-mortality-point-estimate", "trial", 0),
        ("benefit-threshold", "threshold", 0), ("harm-threshold", "threshold", 1),
        ("wide-confidence-limits", "wide", 1), ("narrow-confidence-limits", "narrow", 2),
        ("wide-interval-reaches-both-important-effects", "read", 0),
        ("narrow-interval-ends-inside-both-thresholds", "read", 1),
    ],
}

INTUITION_FIRST_REVEALS = {
    "01": [
        ("observed-followup", "followup", 0), ("baseline-and-followup", "baseline", 0),
        ("forecast-fixed-before-draw", "forecast", 1), ("first-patient-recentered", "distance", 1),
        ("treated-recentered", "treated", 0), ("control-recentered", "control", 0),
        ("both-arms-recentered", "control", 0), ("residual-arm-means", "control", 1),
        ("adjusted-contrast", "adjusted", 0),
    ],
    "02": [
        ("fixed-forecasts", "fixed", 0), ("forecast-gap-minus-one", "first", 0),
        ("forecast-gap-plus-one", "reverse", 0), ("paired-midpoint-zero", "pairs", 0),
        ("other-pairs-cancel", "pairs", 0), ("fixed-scores-zero-average", "arbitrary", 0),
        ("raw-difference-target", "mean", 1), ("same-mean-after-subtraction", "subtract", 0),
    ],
    "03": [
        ("potential-outcomes-both-values", "world", 0), ("potential-outcomes-true-effect", "world", 1),
        ("one-outcome-observed-per-patient", "world", 2), ("six-equally-weighted-assignments", "pairs", 0),
        ("common-mean-reference", "pairs", 1), ("fixed-remaining-error", "parts", 0),
        ("signed-forecast-arrows", "parts", 1), ("onefold-standard-deviation", "once", 0),
        ("ac-absolute-error-grows", "once", 1), ("six-draws-contract", "once", 2),
        ("triple-direction-reversal", "triple", 0), ("triple-standard-deviation", "triple", 1),
        ("onefold-restored", "again", 0),
    ],
    "04": [
        ("half-within-arm-variance", "size", 1), ("equal-precision-sample-sizes", "size", 3),
        ("usual-care-forecasts-fixed", "prognosis", 1), ("low-illustrative-risk", "prognosis", 2),
        ("high-illustrative-risk", "prognosis", 3), ("forecast-risk-difference", "arms", 0),
        ("observed-risk-difference", "arms", 1), ("forecast-to-observed-arrow", "correct", 0),
        ("adjusted-risk-difference", "correct", 1),
    ],
    "05": [
        ("prespecified-marginal-risk", "plan", 1), ("estimator-specific-interval", "plan", 2),
        ("both-mortality-estimates-zero", "trial", 0), ("clinical-thresholds", "threshold", 0),
        ("wide-interval-crosses-thresholds", "wide", 0),
        ("interval-contracts-inside-thresholds", "narrow", 0), ("small-effects-and-zero-remain", "read", 1),
    ],
}

SIGNPOSTED_REVEALS = {
    "01": [
        ("precision-purpose", "followup", 0), ("observed-followup", "followup", 0),
        ("baseline-and-followup", "baseline", 0), ("forecast-fixed-before-draw", "forecast", 1),
        ("covariate-adjustment-named", "distance", 1), ("first-patient-recentered", "distance", 1),
        *build.RESIDUAL_SEQUENCE,
    ],
    "02": [
        ("bias-question", "fixed", 0), ("fixed-forecasts", "fixed", 1), ("forecast-gap-minus-one", "first", 0),
        ("forecast-gap-plus-one", "reverse", 0), ("paired-midpoint-zero", "pairs", 0),
        ("other-pairs-cancel", "pairs", 0), ("fixed-scores-zero-average", "arbitrary", 0),
        ("raw-difference-target", "mean", 1), ("same-mean-after-subtraction", "subtract", 0),
    ],
    "03": [("precision-question", "precision", 0), *INTUITION_FIRST_REVEALS["03"]],
    "04": [
        ("planning-question", "size", 0), ("both-trials-at-reference", "size", 1),
        ("half-within-arm-variance", "variance", 0), ("adjusted-standard-error-shrinks", "precision", 1),
        ("unadjusted-enrollment-grows", "enroll", 0), ("equal-precision-sample-sizes", "enroll", 1),
        ("death-baseline-question", "prognosis", 0), ("usual-care-forecasts-fixed", "prognosis", 1),
        ("low-illustrative-risk", "prognosis", 2), ("high-illustrative-risk", "prognosis", 3),
        ("forecast-risk-difference", "arms", 0), ("observed-risk-difference", "arms", 1),
        ("forecast-to-observed-arrow", "correct", 0), ("adjusted-risk-difference", "correct", 1),
        ("prespecified-forecasts", "plan", 0), ("prespecified-marginal-risk", "plan", 1),
        ("estimator-specific-interval", "plan", 2),
    ],
    "05": [
        ("separate-transfusion-trial", "trial", 0), ("prespecified-hemoglobin-rise", "question", 1),
        ("both-hemoglobin-estimates-zero", "zero", 0), ("wide-interval-includes-rise", "wide", 0),
        ("adjusted-interval-contracts", "narrow", 0), ("adjusted-interval-excludes-rise", "read", 0),
        ("smaller-rises-zero-and-falls", "read", 1),
    ],
}


REVEALS = {
    "01": [
        ("equal-baseline-question", "balanced", 0), ("equal-baseline-means", "balanced", 0),
        ("observed-arm-means", "observed", 0), ("raw-plus-one", "observed", 0),
        ("prespecified-forecast", "forecast", 0), ("treated-residuals", "recenter", 0),
        ("control-residuals", "recenter", 1), ("both-arms-recentered", "recenter", 1),
        ("within-arm-spread-contracts", "spread", 0), ("unchanged-plus-one", "spread", 1),
    ],
    "02": [
        ("allocation-switch-question", "draw", 0), ("different-ab-draw", "draw", 1),
        ("forecast-gap-minus-one", "draw", 1), ("forecast-gap-plus-one", "reverse", 0),
        ("paired-midpoint-zero", "cancel", 0), ("all-pairs-cancel", "cancel", 0),
        ("raw-difference-target", "preserve", 0), ("same-mean-after-subtraction", "preserve", 1),
    ],
    "03": [
        ("precision-question", "world", 0), ("potential-outcomes-both-values", "world", 0),
        ("potential-outcomes-true-effect", "world", 1), ("one-outcome-observed-per-patient", "world", 2),
        ("six-equally-weighted-assignments", "pairs", 0), ("common-mean-reference", "pairs", 0),
        ("raw-randomization-se", "raw", 0), ("six-adjusted-estimates", "adjust", 0),
        ("ad-stays-put", "adjust", 0), ("ac-absolute-error-grows", "adjust", 1),
        ("adjusted-randomization-se", "se", 0),
    ],
    "04": [
        ("planning-question", "size", 0), ("both-trials-at-reference", "size", 1),
        ("within-arm-outcome-variance", "variance", 0), ("half-within-arm-variance", "variance", 1),
        ("residual-to-estimate-variance", "precision", 0), ("adjusted-standard-error-shrinks", "precision", 1),
        ("unadjusted-enrollment-grows", "enroll", 1), ("equal-precision-sample-sizes", "enroll", 1),
        ("usual-care-forecasts-fixed", "prognosis", 0), ("forecast-risk-difference", "arms", 0),
        ("observed-risk-difference", "arms", 1), ("forecast-to-observed-arrow", "correct", 0),
        ("adjusted-risk-difference", "correct", 1), ("prespecified-marginal-risk", "plan", 0),
        ("estimator-specific-interval", "plan", 1),
    ],
    "05": SIGNPOSTED_REVEALS["05"],
}


def balanced_draw_oracle(patients, rows):
    """Check the realized AD draw, its plug-in SE, and the randomization law separately."""
    outcomes, residuals, forecasts = [], [], []
    for cohort in ("AD", "BC"):
        arm = [p for p in patients if p["id"] in cohort]
        y = [Fraction(p["y1" if cohort == "AD" else "y0"]) for p in arm]
        x = [Fraction(p["baseline"]) for p in arm]
        outcomes.append(y)
        forecasts.append(x)
        residuals.append([v - f for v, f in zip(y, x)])
    source_means = [mean(x) for x in forecasts]
    y_means = [mean(y) for y in outcomes]
    r_means = [mean(r) for r in residuals]
    if (source_means != [Fraction("7.75")] * 2 or y_means != [Fraction("8.75"), Fraction("7.75")]
            or r_means != [1, 0] or residuals != [[Fraction("1.1"), Fraction(".9")],
                                                   [Fraction("-.2"), Fraction(".2")]]):
        raise ValueError("The observed and residual means in AD differ from the displayed example.")
    plug_in = [sum(variance(arm) / len(arm) for arm in value) for value in (outcomes, residuals)]
    randomization = [pvariance(row[key] for row in rows.values()) for key in ("raw", "adjusted")]
    equal_draws = {k for k, row in rows.items() if row["forecast"] == 0}
    if (plug_in != [Fraction(5, 8), Fraction(1, 20)] or randomization != [Fraction(5, 12), Fraction(1, 30)]
            or equal_draws != {"AD", "BC"} or any(rows[k]["adjusted"] != rows[k]["raw"] for k in equal_draws)):
        raise ValueError("One-draw estimates and exact design-based variances disagree with the fixtures.")
    return {"treated": "AD", "usual_care": "BC", "arm_mean_forecasts": list(map(float, source_means)),
            "arm_mean_observed": list(map(float, y_means)), "arm_mean_residuals": list(map(float, r_means)),
            "treated_and_usual_care_residuals": [[float(r) for r in arm] for arm in residuals],
            "within_arm_ranges": {field: [float(max(arm) - min(arm)) for arm in values]
                                  for field, values in (("observed", outcomes), ("residual", residuals))},
            "raw_and_adjusted_contrasts": [float(mean(a) - mean(b)) for a, b in (outcomes, residuals)],
            "one_draw_estimated_variances": list(map(str, plug_in)), "one_draw_estimated_se": list(map(math.sqrt, plug_in)),
            "six_draw_exact_variances": list(map(str, randomization)), "six_draw_exact_se": list(map(math.sqrt, randomization)),
            "restricted_equal_forecast_design": sorted(equal_draws)}


def residual_and_error_oracle(patients, rows):
    """Compute the residuals and signed components directly from individual potential outcomes."""
    values = {p["id"]: tuple(Fraction(p[key]) for key in ("baseline", "y0", "y1")) for p in patients}
    truth = mean(y1 - y0 for _, y0, y1 in values.values())

    def residuals(group, weight):
        return {key: (y1 if key in group else y0) - weight * baseline
                for key, (baseline, y0, y1) in values.items()}

    def arm_means(group, per_patient):
        return (mean(v for key, v in per_patient.items() if key in group),
                mean(v for key, v in per_patient.items() if key not in group))

    opening = residuals("AB", 1)
    treated_mean, control_mean = arm_means("AB", opening)
    if (tuple(opening[key] for key in "ABCD"), treated_mean, control_mean) != (
        (Fraction("1.1"), Fraction(".8"), Fraction(".2"), Fraction("-.1")), Fraction(".95"), Fraction(".05")
    ):
        raise ValueError("The opening patient residuals or their group means differ from the fixture.")

    weights = {}
    variances = {0: Fraction(5, 12), Fraction(1, 2): Fraction(29, 240), 1: Fraction(1, 30), 3: Fraction(53, 30)}
    for weight, expected_variance in variances.items():
        production = {"".join(a.treated): a.v for a in enumerate_assignments(trial(), b=weight)}
        components, estimates = {}, []
        for group, row in rows.items():
            treated, control = arm_means(group, residuals(group, weight))
            estimate = treated - control
            once_treated, once_control = arm_means(group, residuals(group, 1))
            remaining = once_treated - once_control - truth
            predictable = (1 - weight) * row["forecast"]
            if (estimate != truth + remaining + predictable or estimate != row["raw"] - weight * row["forecast"]
                    or estimate != production[group]):
                raise ValueError(f"Signed error components disagree for allocation {group} at weight {weight}.")
            components[group] = {"remaining_error": str(remaining), "forecast_component": str(predictable),
                                 "error_from_truth": str(estimate - truth), "estimate": str(estimate)}
            estimates.append(estimate)
        variance = pvariance(estimates)
        if mean(estimates) != truth or variance != expected_variance:
            raise ValueError(f"The randomization mean or variance differs at weight {weight}.")
        weights[str(weight)] = {"rows": components, "mean": str(truth), "variance": str(variance),
                                "standard_deviation": math.sqrt(variance)}
    return {"opening_residuals": {"g_per_dL": {key: str(v) for key, v in opening.items()},
                                  "treated_mean": str(treated_mean), "control_mean": str(control_mean),
                                  "difference": str(treated_mean - control_mean)},
            "weights": weights}


def archived_mortality_intervals(interval):
    zero = Fraction(interval["estimate"])
    thresholds = tuple(map(Fraction, interval["thresholds"]))
    wide = tuple(map(Fraction, interval["unadjusted"]))
    narrow = tuple(map(Fraction, interval["adjusted"]))
    if (Fraction(interval["confidence_level"]) != Fraction("0.95") or zero != 0
            or thresholds != (-5, 5) or wide != (-6, 6)
            or narrow != (Fraction("-4.2"), Fraction("4.2"))
            or not wide[0] < thresholds[0] < narrow[0] < zero < narrow[1] < thresholds[1] < wide[1]):
        raise ValueError("The closing intervals must straddle zero and cross the thresholds as illustrated.")
    return {"central_estimate": int(zero), "important_thresholds": list(map(int, thresholds)),
            "unadjusted": list(map(int, wide)), "adjusted": list(map(float, narrow)),
            "confidence_level": interval["confidence_level"]}


def hemoglobin_interval_oracle(interval):
    estimate, rise = (Fraction(interval[k]) for k in ("estimate", "prespecified_rise"))
    wide, narrow = (tuple(map(Fraction, interval[k])) for k in ("unadjusted", "adjusted"))
    if (interval["followup_hours"], interval["outcome"], interval["units"], interval["strategies"],
        interval["sides"], Fraction(interval["confidence_level"])) != (
        24, "mean hemoglobin", "g/dL", ["liberal", "restrictive"], 2, Fraction("0.95")
    ):
        raise ValueError("The closing estimand or confidence level differs from the 24-hour transfusion example.")
    if ((estimate, rise) != (0, 1) or wide != (Fraction("-1.2"), Fraction("1.2"))
            or narrow != (Fraction("-.85"), Fraction(".85"))
            or not wide[0] < narrow[0] < estimate < narrow[1] < rise <= wide[1]):
        raise ValueError("The closing intervals must contain zero and exclude the prespecified rise only after adjustment.")
    # The intervals are illustrative. Their endpoints only license conclusions about values inside each interval.
    return {"outcome": interval["outcome"], "followup_hours": interval["followup_hours"],
            "strategies": interval["strategies"], "units": interval["units"], "sides": interval["sides"],
            "confidence_level": interval["confidence_level"], "estimate": float(estimate),
            "prespecified_rise": float(rise), "unadjusted": list(map(float, wide)), "adjusted": list(map(float, narrow)),
            "rise_in_unadjusted_interval": wide[0] <= rise <= wide[1],
            "rise_in_adjusted_interval": narrow[0] <= rise <= narrow[1],
            "adjusted_contains_zero": narrow[0] <= 0 <= narrow[1],
            "adjusted_contains_lower_values": narrow[0] < 0,
            "adjusted_contains_smaller_rises": 0 < narrow[1] < rise}


def clinical_arithmetic(*, edition=None):
    archived = edition == "intuition-first"
    source = f"evidence/{edition}/illustrations.json" if edition else "data/illustrations.json"
    illustrations = build.read_json(build.ROOT / source)
    example = illustrations["mortality_example"]
    individual = {p["presentation"]: 100 * Fraction(p["usual_care_risk"])
                  for p in example["illustrative_forecasts"]}
    arms = [example[name] for name in ("treatment", "control")]
    forecast = [100 * Fraction(arm["mean_prediction"]) for arm in arms]
    observed = [100 * Fraction(arm["deaths"], arm["patients"]) for arm in arms]
    forecast_gap, observed_gap = forecast[0] - forecast[1], observed[0] - observed[1]
    adjusted = observed_gap - forecast_gap
    if (individual != {"Single-organ failure": 10, "Frailty and multiorgan failure": 70}
            or example["window_days"] != 28 or forecast != [35, 30] or observed != [29, 30]
            or (forecast_gap, observed_gap, adjusted) != (5, -1, -6)):
        raise ValueError("The illustrative patients or trial risk differences differ from the clinical example.")
    design = illustrations["efficiency_examples"]
    adjusted_n = design["adjusted_n"]
    r_squared = Fraction(1, 2)
    if r_squared not in map(Fraction, design["r_squared"]):
        raise ValueError("The equal-precision example requires an explained variance fraction of one half.")
    # Equal allocation and common within-arm variance: sampling variance is proportional to residual variance / N.
    residual_fraction = 1 - r_squared
    unadjusted_n = adjusted_n / residual_fraction
    if (adjusted_n, unadjusted_n) != (1000, 2000):
        raise ValueError("The sample sizes for equal precision differ from the illustrative design.")
    result = {"individual_usual_care_risk_percent": {label: int(p) for label, p in individual.items()},
              "risk_difference_pp": {"forecast": int(forecast_gap), "observed": int(observed_gap), "adjusted": int(adjusted)},
              "closing_intervals": (archived_mortality_intervals(illustrations["mortality_intervals"]) if archived
                                    else hemoglobin_interval_oracle(illustrations["hemoglobin_intervals"])),
              "equal_precision_example": {"within_arm_variance_explained": str(r_squared),
                                          "remaining_variance_fraction": str(residual_fraction),
                                          "adjusted_n": adjusted_n, "unadjusted_n": int(unadjusted_n)}}
    if not archived:
        # Both strategies start from the same total N before adding patients to the unadjusted trial.
        settings = {}
        available = {Fraction(x) for x in design["r_squared"]}
        examples = {example.r_squared: example for example in efficiency_examples()}
        for explained, expected_n in ((r_squared, 2000), (Fraction(3, 4), 4000)):
            if explained not in available:
                raise ValueError(f"The equal-precision fixture is missing R squared = {explained}.")
            remaining_variance = 1 - explained
            se_ratio = math.sqrt(remaining_variance)
            unadjusted_n = adjusted_n / remaining_variance
            if (unadjusted_n != expected_n or Fraction(1, expected_n) != remaining_variance / adjusted_n
                    or (explained == Fraction(3, 4) and se_ratio != 0.5)):
                raise ValueError(f"The equal-precision calculation differs at R squared = {explained}.")
            shown = examples[explained]
            if (shown.adjusted_n != adjusted_n or shown.unadjusted_se_at(adjusted_n) != 1
                    or shown.size_ratio * shown.adjusted_n != expected_n or not math.isclose(shown.se_ratio, se_ratio)
                    or not math.isclose(shown.unadjusted_se_at(expected_n), se_ratio)):
                raise ValueError(f"The enrollment and standard-error calculations in the picture differ at R squared = {explained}.")
            settings[str(explained)] = {"remaining_variance_fraction": str(remaining_variance),
                                        "same_n_standard_error_ratio": se_ratio,
                                        "unadjusted_n_for_same_precision": int(unadjusted_n)}
        result["sample_size_comparison"] = {"adjusted_start_n": adjusted_n, "unadjusted_start_n": adjusted_n,
                                            "starting_unadjusted_se_relative_to_reference": 1, "settings": settings}
    return result


def arithmetic():
    """Enumerate the six contrasts independently of the production estimator."""
    source = Path("data/trial.json")
    patients = build.read_json(build.ROOT / source)["patients"]
    rows = {}
    for treated in combinations(range(len(patients)), 2):
        control = [i for i in range(len(patients)) if i not in treated]

        def difference(treatment_column, control_column):
            return mean(Fraction(patients[i][treatment_column]) for i in treated) - mean(
                Fraction(patients[i][control_column]) for i in control
            )

        raw = difference("y1", "y0")
        forecast = difference("baseline", "baseline")
        group = "".join(patients[i]["id"] for i in treated)
        rows[group] = {"forecast": forecast, "raw": raw, "adjusted": raw - forecast,
                       "triple": raw - 3 * forecast}

    columns = ("raw", "adjusted", "triple")
    for multiplier, column in zip((0, 1, 3), columns):
        actual = {"".join(a.treated): a.v for a in enumerate_assignments(trial(), b=multiplier)}
        if actual != {group: row[column] for group, row in rows.items()}:
            raise ValueError(f"The production estimates differ from enumeration at b={multiplier}.")
    means = [mean(row[key] for row in rows.values()) for key in columns]
    variances = [pvariance(row[key] for row in rows.values()) for key in columns]
    worse = [group for group, row in rows.items() if abs(row["adjusted"] - 1) > abs(row["raw"] - 1)]
    expected_variances = [Fraction(5, 12), Fraction(1, 30), Fraction(53, 30)]
    if means != [1, 1, 1] or variances != expected_variances or worse != ["AC", "BD"]:
        raise ValueError("The exact means, variances or worsening draws differ from the teaching fixture.")
    report = {
        "source": str(source), "rows": {group: {k: str(v) for k, v in row.items()} for group, row in rows.items()},
        "means": [int(v) for v in means], "variances": [str(v) for v in variances],
        "standard_deviations": [math.sqrt(v) for v in variances], "worse": worse,
    }
    retained = build.OUT / build.INPUTS
    index = build.OUT / "chapters.json"
    if (retained / "chapters.json").is_file():
        edition_rows = [{"chapter": item["id"], "title": item["title"]} for item in build.manifest(retained)]
    elif index.is_file():
        edition_rows = build.read_json(index)
    else:
        edition_rows = [{"chapter": item["id"], "title": item["title"]} for item in build.manifest()]
    edition = build.archived_edition(edition_rows)
    if edition in (None, "signposted", "intuition-first"):
        report.update(residual_and_error_oracle(patients, rows))
        report["clinical_examples"] = clinical_arithmetic(edition=edition)
    if edition is None:
        report["ab_draw_residuals"] = report.pop("opening_residuals")
        report["balanced_opening"] = balanced_draw_oracle(patients, rows)
    build.write_json(REVIEW / "statistical-oracle.json", report)


def release_chapters():
    """Use the installed edition's own markers, timings and reference WAVs."""
    snapshot = build.OUT / build.INPUTS
    if snapshot.is_dir():
        inputs = snapshot
        receipts = build.measured_chapters(snapshot)
    else:
        historical = build.read_json(build.ROOT / "evidence" / "6acde80" / "release.json")
        if build.file_sha256(CAPTIONED) != historical["captioned_mp4_sha256"]:
            raise ValueError("Missing release timing and WAVs. Rebuild with scripts/build.py build --decode.")
        inputs = build.BUILD
        receipts = [build.timing(item["chapter"]) for item in build.archived_chapter_index("6acde80")]
        if build.archived_edition(receipts) != "6acde80":
            raise ValueError("Working timing receipts do not belong to the reviewed seven-chapter film.")
    ranges = delivered_ranges(CAPTIONED, {row["chapter"]: row["title"] for row in receipts})
    for timing in receipts:
        chapter = timing["chapter"]
        start, end = ranges[chapter]
        if abs(end - start - timing["duration"]) > 0.0011:
            raise ValueError(f"Chapter {chapter} differs between the delivered movie and its timing receipt.")
        yield chapter, start, timing, inputs


def check_reveal_coverage(chapter, selected, marks, *, complete):
    names = [name for name, _, _ in selected]
    if len(set(names)) != len(names) or len({m["name"] for m in marks}) != len(marks):
        raise ValueError(f"Chapter {chapter} has a duplicate reveal mark or cue mapping.")
    wanted, rendered = set(names), {m["name"] for m in marks}
    if missing := wanted - rendered:
        raise ValueError(f"Chapter {chapter} did not render {sorted(missing)}.")
    if complete and (extra := rendered - wanted):
        raise ValueError(f"Chapter {chapter} has rendered marks without cue mappings: {sorted(extra)}.")


def reveals():
    rows = []
    chapters = list(release_chapters())
    previous = build.archived_edition([timing for _, _, timing, _ in chapters])
    reveal_map = {"intuition-first": INTUITION_FIRST_REVEALS, "signposted": SIGNPOSTED_REVEALS,
                  "six-chapter": SIX_CHAPTER_REVEALS, "6acde80": SEVEN_CHAPTER_REVEALS}.get(previous, REVEALS)
    if tuple(reveal_map) != tuple(chapter for chapter, _, _, _ in chapters):
        raise ValueError("The reveal map does not cover the installed chapters in order.")
    frame_zero = {("01", "observed-followup")}
    if previous == "signposted":
        frame_zero.update({("01", "precision-purpose"), ("02", "bias-question"), ("03", "precision-question")})
    if previous is None:
        frame_zero = {("01", "equal-baseline-question"), ("01", "equal-baseline-means"),
                      ("02", "allocation-switch-question"), ("03", "precision-question")}
    for chapter, start, timing, inputs in chapters:
        marks = build.read_json(inputs / "marks" / f"{chapter}-1080p.json")
        # The original seven-chapter review sampled only selected transitions.
        check_reveal_coverage(chapter, reveal_map[chapter], marks, complete=previous != "6acde80")
        mark_times = {entry["name"]: entry["time"] for entry in marks}
        cues = {beat["id"]: beat["cues"] for beat in timing["beats"]}
        by_frame = {}
        for name, beat, i in reveal_map[chapter]:
            when, cue = mark_times[name], cues[beat][i]
            if (chapter, name) in frame_zero:
                if when != 0:
                    raise ValueError(f"Chapter {chapter} must show {name} on its first frame.")
                desired = 0
            elif chapter == "01" and name in ("opening-unadjusted", "opening-adjusted"):
                # Both figures are deliberately visible together before their separate spoken cues.
                if not 0 <= when <= min(5, cue["end"]):
                    raise ValueError(f"The opening {name} missed its five-second visual deadline.")
                desired = when
            else:
                if not cue["start"] - 1 / build.FPS <= when <= cue["end"] + 1 / build.FPS:
                    raise ValueError(f"Chapter {chapter} reveal {name} falls outside its narration cue.")
                desired = min(when + 0.10, cue["end"] - 0.04)
            frame_number = math.ceil((desired - 0.002) * build.FPS)
            by_frame.setdefault(frame_number, []).append({
                "chapter": chapter, "reveal": name, "cue": cue["text"],
                "cue_seconds": [round(start + cue["start"], 3), round(start + cue["end"], 3)],
                "settled_seconds": round(start + when, 3),
            })
        points = [(n, [r["reveal"] for r in group]) for n, group in sorted(by_frame.items())]
        pictures = []
        for number, second, names, image in frames(CAPTIONED, start, points, "final"):
            pictures.append((number, second, names, image))
            for record in by_frame[number]:
                rows.append({**record, "decoded_frame_seconds": round(second, 3)})
        write_strip(REVIEW / f"reveals-{chapter}.jpg", pictures, chapter, 1)
    build.write_json(REVIEW / "reveal-timing.json", rows)


def rms_envelope(pcm):
    width = build.SAMPLE_RATE // 200  # 5 ms
    complete = len(pcm) // width
    blocks = pcm[:complete * width].reshape(complete, width).astype("float64")
    return np.sqrt(np.mean(np.square(blocks), axis=1))


def audio():
    actual = np.frombuffer(build.run([
        "ffmpeg", "-v", "error", "-i", CAPTIONED, "-map", "0:a:0", "-f", "s16le",
        "-ac", "1", "-ar", build.SAMPLE_RATE, "-",
    ], capture=True), dtype="<i2")
    rows = []
    for chapter, start, timing, inputs in release_chapters():
        wav = inputs / "audio" / f"{chapter}.wav"
        if not build.audio_matches_receipt(wav, timing):
            raise ValueError(f"Chapter {chapter} has a different reference WAV from its timing receipt.")
        with wave.open(str(wav), "rb") as source:
            pcm = np.frombuffer(source.readframes(source.getnframes()), dtype="<i2")
        offset = round(start * build.SAMPLE_RATE)
        for beat in timing["beats"]:
            for cue in beat["cues"]:
                left, right = cue["speech_start"], cue["speech_end"]
                first, last = round(left * build.SAMPLE_RATE), round(right * build.SAMPLE_RATE)
                expected = rms_envelope(pcm[first:last])
                delivered = rms_envelope(actual[offset + first:offset + last])
                if len(delivered) != len(expected) or len(expected) < 18:
                    raise ValueError(f"Chapter {chapter} has an incomplete speech window at {left}s.")
                corr = np.corrcoef(expected, delivered)[0, 1]
                lags = range(-8, 9)
                similarities = [np.corrcoef(expected[8:-8], delivered[8 + k:len(delivered) - 8 + k])[0, 1]
                                for k in lags]
                if not np.isfinite(corr) or not np.all(np.isfinite(similarities)):
                    raise ValueError(f"Chapter {chapter} has an unmeasurable speech window at {left}s.")
                best_lag = lags[int(np.argmax(similarities))] * 5
                rows.append({"chapter": chapter, "beat": beat["id"], "text": cue["text"],
                             "start": round(start + left, 3), "end": round(start + right, 3),
                             "rms_envelope_correlation": round(float(corr), 5), "best_lag_ms": best_lag})
    summary = {"scope": "final", "method": "5 ms RMS envelopes over each speech window, lag search ±40 ms.",
               "captioned_mp4_sha256": build.file_sha256(CAPTIONED), "cues": len(rows),
               "duration": len(actual) / build.SAMPLE_RATE,
               "min_corr": min(row["rms_envelope_correlation"] for row in rows),
               "max_abs_lag_ms": max(abs(row["best_lag_ms"]) for row in rows), "rows": rows}
    build.write_json(REVIEW / "final-all-cues.json", summary)


def playback():
    streams = build.probe(CLEAN)["streams"]
    video = next(stream for stream in streams if stream["codec_type"] == "video")
    sound = next(stream for stream in streams if stream["codec_type"] == "audio")
    if Fraction(video["avg_frame_rate"]) != build.FPS or sound["codec_name"] != "aac":
        raise ValueError("Native playback requires the final 30 fps picture and AAC narration.")
    digest = build.file_sha256(CLEAN)
    samples = REVIEW / f"playback-{digest[:12]}"
    samples.mkdir(exist_ok=True)
    frame_count = int(video["nb_frames"])
    step = 3 * build.FPS
    started = time.monotonic()
    with TemporaryDirectory(dir=samples) as scratch:
        build.run(["ffmpeg", "-nostdin", "-v", "error", "-xerror", "-re", "-i", CLEAN,
                   "-map", "0:v:0", "-vf", f"select=not(mod(n\\,{step})),scale=498:280:flags=area",
                   "-fps_mode", "passthrough", "-q:v", "3", Path(scratch) / "%04d.jpg",
                   "-map", "0:a:0", "-f", "null", "-"])
        elapsed = time.monotonic() - started
        pictures = sorted(Path(scratch).glob("*.jpg"))
        if len(pictures) != math.ceil(frame_count / step):
            raise ValueError("Incomplete native-rate playback.")
        for picture in pictures:
            picture.replace(samples / picture.name)
    build.write_json(REVIEW / "playback.json", {
        "movie": CLEAN.name, "movie_sha256": digest, "frames": frame_count,
        "media_seconds": float(video["duration"]), "playback_rate": 1,
        "decode_elapsed_seconds": round(elapsed, 2), "audio_codec": sound["codec_name"],
        "ordered_samples": len(pictures), "sample_interval_seconds": step / build.FPS,
        "samples_directory": samples.name,
    })


def prototype():
    source = [{"chapter": item["id"], "title": item["title"]} for item in build.manifest()]
    previous = build.archived_edition(source)
    count, stem = (4, "first-four") if previous in ("six-chapter", "6acde80") else (3, "first-three")
    chapters = build.CHAPTERS[:count]
    receipts = [build.timing(chapter) for chapter in chapters]
    frame_count = sum(row["frames"] for row in receipts)
    clean = REVIEW / f"{stem}.mp4"
    log = REVIEW / f"{stem}.log"
    with TemporaryDirectory(dir=REVIEW) as scratch:
        directory = Path(scratch)
        pictures = directory / "picture.ffconcat"
        voice = directory / "voice.ffconcat"
        metadata = directory / "chapters.ffmeta"
        picture_entries, voice_entries = [], []
        for chapter, receipt in zip(chapters, receipts):
            build.validated_render(chapter, "preview")
            wav = build.BUILD / "audio" / f"{chapter}.wav"
            if not build.audio_matches_receipt(wav, receipt):
                raise ValueError(f"Chapter {chapter} has stale preview narration.")
            picture_entries.extend([build.concat_entry(build.raw_video(chapter, "preview")),
                                    f"duration {receipt['frames'] / build.FPS:.9f}\n"])
            voice_entries.append(build.concat_entry(wav))
        build.write_text(pictures, "ffconcat version 1.0\n" + "".join(picture_entries))
        build.write_text(voice, "ffconcat version 1.0\n" + "".join(voice_entries))
        build.write_text(metadata, build.chapter_indexes(receipts)[2])
        build.mux(["-f", "concat", "-safe", "0", "-i", pictures, "-f", "concat", "-safe", "0", "-i", voice],
                  clean, build.audio_filters(frame_count), logs=log, chapter_meta=metadata)
    captioned = REVIEW / f"{stem}.captioned.mp4"
    build.burn_captions(clean, captioned, list(build.cue_list(receipts)), frame_count, build.SIZES["preview"], log)
    for movie in (clean, captioned):
        info = build.probe(movie)
        video = next(x for x in info["streams"] if x["codec_type"] == "video")
        sound = next(x for x in info["streams"] if x["codec_type"] == "audio")
        if (int(video["nb_frames"]) != frame_count or len(info["chapters"]) != len(chapters)
                or abs(float(sound["duration"]) - frame_count / build.FPS) > 1 / build.FPS):
            raise ValueError(f"Incomplete joined preview: {movie.name}")


if __name__ == "__main__":
    commands = {f.__name__: f for f in (arithmetic, reveals, audio, playback, prototype)}
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("check", choices=commands)
    args = parser.parse_args()
    with build.build_lock(build.BUILD):
        REVIEW.mkdir(parents=True, exist_ok=True)
        commands[args.check]()
    print(f"{args.check} outputs: {REVIEW}")
