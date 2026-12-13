"""Clinical trial planning, a baseline mortality forecast and the closing inference."""

from fractions import Fraction
from functools import partial

from manim import Create, DecimalNumber, FadeIn, FadeOut, RIGHT, Text, Transform, UpdateFromAlphaFunc, VGroup

from covariate_adjustment.statistics import efficiency_examples, hemoglobin_intervals, mortality_example
from covariate_adjustment.style import (
    ADJUSTED, BORDER, CONTROL, FORECAST, INK, LEFT_EDGE, MUTED, RAW, RIGHT_EDGE,
    TREATMENT, TRUTH, DifferenceAxis, NarratedScene, arrow, fmt, label, line, marker, p,
)


def section(title):
    return VGroup(label(title, LEFT_EDGE, 3.48, 31, MUTED, align="left"),
                  line(LEFT_EDGE, 3.13, RIGHT_EDGE, 3.13))


class PrecisionRow(VGroup):
    """Enrollment and estimated-effect SE, measured on the same ruler in both rows."""

    def __init__(self, axis, name, total_n, y, color, kind):
        super().__init__()
        self.axis, self.y = axis, y
        digit = partial(Text, font="Arial")
        self.enrollment = DecimalNumber(total_n, mob_class=digit, num_decimal_places=0,
                                        font_size=32, edge_to_fix=RIGHT, color=color).move_to(p(-2.46, y))
        self.se = DecimalNumber(1.0, mob_class=digit, num_decimal_places=2,
                                font_size=32, edge_to_fix=RIGHT, color=color).move_to(p(5.83, y))
        self.bar = line(axis.x(0), y, axis.x(1), y, color, 5)
        self.end = marker(kind, axis.x(1), y, 0.088)
        self.add(label(name, LEFT_EDGE, y, 32, color, align="left", bold=True),
                 self.enrollment, self.se, self.bar, self.end)

    def set_se(self, value):
        x = self.axis.x(value)
        self.bar.put_start_and_end_on(p(self.axis.x(0), self.y), p(x, self.y))
        self.end.move_to(p(x, self.y))
        self.se.set_value(value)


class MortalityRisk(NarratedScene):
    number = "04"

    def chapter(self):
        example = next(e for e in efficiency_examples() if e.r_squared == Fraction(1, 2))
        planning = section(self.timeline["title"])
        assumptions = VGroup(
            label("Balanced randomization   ·   Continuous outcome   ·   Common additive effect",
                  LEFT_EDGE, 2.76, 26, MUTED, align="left"),
            label("Appropriately scaled baseline forecast", LEFT_EDGE, 2.25, 29,
                  FORECAST, align="left"),
        )
        self.add(planning, assumptions)
        self.at("size")
        self.mark("planning-question")
        axis = DifferenceAxis(0, 1, (0, 0.5, 1), -1.28, left=-0.74, right=4.70)
        axis.add(label(f"Relative to unadjusted SE at N = {example.adjusted_n:,}",
                       1.98, -2.04, 28, MUTED))
        headings = VGroup(
            label("Analysis", LEFT_EDGE, 0.84, 27, MUTED, align="left"),
            label("Total N", -2.46, 0.84, 27, MUTED),
            label("Standard error (SE) of the estimated effect", -0.74, 0.84, 26, MUTED, align="left"),
            line(LEFT_EDGE, 0.54, RIGHT_EDGE, 0.54),
        )
        unadjusted = PrecisionRow(axis, "Unadjusted", example.adjusted_n, 0.09, RAW, "raw")
        adjusted = PrecisionRow(axis, "Adjusted", example.adjusted_n, -0.63, ADJUSTED, "adjusted")
        self.at("size", 1)
        self.show(headings, axis, unadjusted, adjusted)
        self.mark("both-trials-at-reference")

        left, right, y = 0.62, 4.7, 1.55
        explained_end = left + (right - left) * float(example.r_squared)
        variance = VGroup(
            label("Within-arm outcome variance explained", LEFT_EDGE, y, 26, MUTED, align="left"),
            line(left, y, right, y, CONTROL, 9), line(left, y, explained_end, y, FORECAST, 9),
            label(f"{fmt(100 * example.r_squared, 0)}%", 5.83, y, 32, FORECAST, bold=True),
        )
        self.at("variance")
        self.show(variance)
        self.mark("half-within-arm-variance")

        self.at("precision")
        variance_ratio = label(f"Effect-estimate variance ratio   {fmt(example.variance_ratio, 2)}",
                               RIGHT_EDGE, 2.25, 25, INK, align="right")
        se_ratio = label(f"SE ratio   √{fmt(example.variance_ratio, 2)} ≈ {fmt(example.se_ratio, 2)}",
                         RIGHT_EDGE, 2.25, 25, ADJUSTED, align="right")
        self.show(variance_ratio)
        self.at("precision", 1)
        self.swap(variance_ratio, se_ratio, duration=0.27)
        self.play(UpdateFromAlphaFunc(adjusted, lambda row, a:
                                     row.set_se(1 + a * (example.se_ratio - 1))), run_time=1.80)
        target_x = axis.x(example.se_ratio)
        target = line(target_x, axis.y + 0.07, target_x, 0.40, ADJUSTED, 2.2, dashed=True)
        self.show(target, duration=0.22)
        self.bring_to_front(adjusted, unadjusted)
        self.mark("adjusted-standard-error-shrinks")

        start_n = example.adjusted_n
        matched_n = int(start_n * example.size_ratio)

        def enroll(row, progress):
            # Equal allocation adds one patient per arm at each step.
            n = start_n + 2 * round((matched_n - start_n) * progress / 2)
            row.enrollment.set_value(n)
            row.set_se(example.unadjusted_se_at(n))

        self.at("enroll")
        self.play(FadeOut(se_ratio), run_time=0.20)
        self.play(UpdateFromAlphaFunc(unadjusted, enroll), run_time=1.50)
        self.mark("unadjusted-enrollment-grows")
        self.at("enroll", 1)
        self.mark("equal-precision-sample-sizes")
        sizes = VGroup(planning, assumptions, axis, headings, unadjusted, adjusted, variance, target)

        case = mortality_example()
        self.at("prognosis")
        clinical = section("Separate hypothetical sepsis trial   /   Death by day 28")
        risk_title = label("What could we use as a baseline forecast when the outcome is death?",
                           0, 2.38, 30, INK, bold=True)
        if risk_title.width > 12.60:
            risk_title.scale_to_fit_width(12.60)
        self.swap(sizes, VGroup(clinical, risk_title))
        self.mark("death-baseline-question")
        self.at("prognosis", 1)
        fixed = label("Clinician or model before randomization   ·   Two illustrative patients",
                      0, 1.66, 27, FORECAST)
        risk_axis = DifferenceAxis(0, 100, (0, 25, 50, 75, 100), -1.16, left=-0.96, right=5.50)
        risk_axis.add(label("Predicted 28-day mortality (%)", (risk_axis.left + risk_axis.right) / 2,
                            -1.99, 30, MUTED))
        self.show(fixed, risk_axis)
        self.mark("usual-care-forecasts-fixed")
        profiles = VGroup()
        for index, ((presentation, probability), row_y) in enumerate(zip(case.illustrative_forecasts, (0.68, -0.22))):
            self.at("prognosis", index + 2)
            x = risk_axis.x(probability * 100)
            guide = line(risk_axis.left, row_y, risk_axis.right, row_y, BORDER, 2.5)
            profile = VGroup(
                label(presentation, LEFT_EDGE, row_y, 29, INK, align="left"),
                guide, line(risk_axis.left, row_y, x, row_y, FORECAST, 5),
                marker("forecast", x, row_y, 0.105),
                label(f"{fmt(probability * 100, 0)}%", x, row_y + 0.32, 32, FORECAST, bold=True),
            )
            self.show(profile[0], guide, duration=0.25)
            self.play(Create(profile[2]), FadeIn(profile[3:]), run_time=0.65)
            self.mark(("low-illustrative-risk", "high-illustrative-risk")[index])
            profiles.add(profile)

        self.at("arms")
        self.play(FadeOut(VGroup(risk_title, fixed, risk_axis, profiles)), run_time=0.32)
        headings = VGroup(
            label("Randomized cohort", LEFT_EDGE, 2.60, 37, INK, align="left", bold=True),
            label("Deaths per 100 patients", RIGHT_EDGE, 2.60, 29, MUTED, align="right"),
            label("■  Treatment", -0.72, 2.10, 33, TREATMENT, bold=True),
            label("○  Control", 2.18, 2.10, 33, CONTROL, bold=True),
            label("Difference", 5.06, 2.10, 33, INK, bold=True),
            line(LEFT_EDGE, 1.76, RIGHT_EDGE, 1.76),
        )
        def risk_row(name, risks, difference, height, color):
            return VGroup(
                label(name, LEFT_EDGE, height, 33, color, align="left"),
                label(f"{fmt(risks[0] * 100, 0)}%", -0.72, height, 38, color),
                label(f"{fmt(risks[1] * 100, 0)}%", 2.18, height, 38, color),
                label(f"{fmt(difference * 100, 0, signed=True)} pp", 5.06, height, 39, color, bold=True),
            )

        forecast = risk_row("Mean baseline risk", case.predicted, case.d, 1.35, FORECAST)
        observed = risk_row("Observed mortality", case.observed, case.u, 0.62, RAW)
        ax = DifferenceAxis(-8, 8, (-8, -4, 0, 4, 8), -1.28, left=-5.45, right=5.45)
        ax.add(label("Treatment minus control (percentage points)", 0, -2.10, 30, MUTED))
        yf, xf, xo = -0.88, ax.x(case.d * 100), ax.x(case.u * 100)
        def endpoint(name, x, kind, color, align):
            outside = x + (0.19 if align == "left" else -0.19)
            return VGroup(line(x, ax.y, x, yf, color, 2.6, dashed=kind == "forecast"),
                          marker(kind, x, yf, 0.09), label(name, outside, yf, 31, color, align=align))
        self.show(headings, forecast, ax)
        forecast_end = endpoint("Forecast", xf, "forecast", FORECAST, "left")
        self.show(forecast_end)
        self.mark("forecast-risk-difference")
        self.at("arms", 1)
        observed_end = endpoint("Observed", xo, "raw", RAW, "right")
        self.show(observed, observed_end)
        self.mark("observed-risk-difference")
        self.at("correct", offset=0.24)
        change = arrow(xf, yf, xo, yf, ADJUSTED, 5.5)
        self.grow(change, duration=0.92)
        self.mark("forecast-to-observed-arrow")
        self.at("correct", 1, offset=0.22)
        self.show(label(f"Adjusted difference  {fmt(case.v * 100, 0)} pp",
                        0, -0.12, 39, ADJUSTED, bold=True))
        self.mark("adjusted-risk-difference")

        self.at("plan")
        timing = label("Prespecify forecasts and analysis", LEFT_EDGE, -0.76, 29, FORECAST, align="left")
        self.play(FadeOut(VGroup(ax, forecast_end, observed_end, change)), FadeIn(timing),
                  run_time=0.46)
        self.mark("prespecified-forecasts")
        self.at("plan", 1)
        self.show(label("Target the risk difference in all randomized patients",
                        LEFT_EDGE, -1.32, 29, INK, align="left"))
        self.mark("prespecified-marginal-risk")
        self.at("plan", 2)
        self.show(label("Use a confidence interval for this estimator and design",
                        LEFT_EDGE, -1.88, 29, INK, align="left"))
        self.mark("estimator-specific-interval")


class ClinicalInterpretation(NarratedScene):
    number = "05"

    def chapter(self):
        case = hemoglobin_intervals()
        liberal, restrictive = case.strategies
        trial = section(f"Separate hypothetical trial   /   {liberal.capitalize()} vs {restrictive} transfusion")
        outcome = label(f"{case.outcome.capitalize()} at {case.followup_hours} hours",
                        LEFT_EDGE, 2.72, 32, INK, align="left", bold=True)
        confidence = label(f"Two-sided {fmt(case.confidence_level * 100, 0)}% confidence intervals",
                           RIGHT_EDGE, 2.72, 27, MUTED, align="right")
        self.add(trial, outcome, confidence)
        self.at("trial")
        self.mark("separate-transfusion-trial")

        axis = DifferenceAxis(-1.5, 1.5, (-1.5, -1, -0.5, 0, 0.5, 1, 1.5),
                              -1.15, left=-3.65, right=5.91)
        units = label(f"{liberal.capitalize()} minus {restrictive} transfusion ({case.units})",
                      axis.x(0), -1.99, 30, MUTED)
        raw_y, adjusted_y = 0.83, -0.32
        names = VGroup(label("Unadjusted", LEFT_EDGE, raw_y, 32, RAW, align="left", bold=True),
                       label("Adjusted", LEFT_EDGE, adjusted_y, 32, ADJUSTED, align="left", bold=True))
        self.at("question")
        self.show(axis, units, names)
        threshold_x = axis.x(case.prespecified_rise)
        threshold = VGroup(
            line(threshold_x, axis.y + 0.08, threshold_x, 1.58, TRUTH, 2.9, dashed=True),
            label("Prespecified rise", threshold_x, 2.26, 27, TRUTH, bold=True),
            label(f"{fmt(case.prespecified_rise, 2, signed=True)} {case.units}",
                  threshold_x, 1.76, 27, TRUTH, bold=True),
        )
        self.at("question", 1)
        self.show(threshold)
        self.mark("prespecified-hemoglobin-rise")

        zero = axis.x(case.estimate)
        raw_dot = marker("raw", zero, raw_y, 0.103)
        adjusted_dot = marker("adjusted", zero, adjusted_y, 0.094)
        zero_guide = VGroup(line(zero, axis.y + 0.08, zero, 1.50, MUTED, 2, dashed=True),
                            label(f"Both at {fmt(case.estimate, 2)}", zero, 1.72,
                                  27, MUTED, bold=True))
        self.at("zero")
        self.show(zero_guide, raw_dot, adjusted_dot)
        self.mark("both-hemoglobin-estimates-zero")

        def interval(bounds, y, color):
            low, high = (axis.x(value) for value in bounds)
            return VGroup(line(low, y, high, y, color, 5.4),
                          line(low, y - 0.133, low, y + 0.133, color, 3.3),
                          line(high, y - 0.133, high, y + 0.133, color, 3.3))

        def endpoints(bounds, y, color, *, adjusted=False):
            low, high = bounds
            # Align the positive labels away from the nearby +1.00 reference.
            return VGroup(
                label(fmt(low, 2, signed=True), axis.x(low), y + 0.32, 29, color, bold=True),
                label(fmt(high, 2, signed=True), axis.x(high) + (0.10 if adjusted else -0.10),
                      y + 0.32, 29, color, align="right" if adjusted else "left", bold=True),
            )

        self.at("wide")
        wide = interval(case.unadjusted, raw_y, RAW)
        wide_ends = endpoints(case.unadjusted, raw_y, RAW)
        includes = label(f"Includes {fmt(case.prespecified_rise, 2, signed=True)}",
                         LEFT_EDGE, raw_y - 0.37, 26, MUTED, align="left")
        self.grow(*wide, duration=0.69)
        self.show(wide_ends, includes, duration=0.30)
        self.bring_to_front(raw_dot)
        self.mark("wide-interval-includes-rise")

        self.at("narrow")
        moving = wide.copy().set_color(ADJUSTED)
        self.add(moving)
        self.play(Transform(moving, interval(case.unadjusted, adjusted_y, ADJUSTED)),
                  run_time=0.55)
        self.bring_to_front(adjusted_dot)
        self.play(Transform(moving, interval(case.adjusted, adjusted_y, ADJUSTED)),
                  run_time=1.24)
        self.show(endpoints(case.adjusted, adjusted_y, ADJUSTED, adjusted=True), duration=0.28)
        self.mark("adjusted-interval-contracts")
        self.at("read")
        self.show(label(f"Excludes {fmt(case.prespecified_rise, 2, signed=True)}",
                        LEFT_EDGE, adjusted_y - 0.38, 26, ADJUSTED, align="left"))
        self.mark("adjusted-interval-excludes-rise")
        self.at("read", 1)
        compatible = label("Smaller rises, zero and falls remain compatible", LEFT_EDGE, 2.16,
                           27, INK, align="left")
        self.show(compatible)
        self.mark("smaller-rises-zero-and-falls")
