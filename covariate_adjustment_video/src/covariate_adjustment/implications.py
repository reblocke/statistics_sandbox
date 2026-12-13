"""Clinical trial planning, a baseline mortality forecast and the closing inference."""

from fractions import Fraction
from functools import partial

from manim import (
    Create, DecimalNumber, FadeIn, FadeOut, Rectangle, RIGHT, Text, Transform,
    TransformFromCopy, UpdateFromAlphaFunc, VGroup,
)

from covariate_adjustment.statistics import efficiency_examples, hemoglobin_intervals, mortality_example
from covariate_adjustment.style import (
    ADJUSTED, BG, BORDER, CONTROL, FORECAST, INK, LEFT_EDGE, MUTED, RAW, RIGHT_EDGE,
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
            label("Separate planning model   ·   Equal allocation   ·   Continuous outcome",
                  LEFT_EDGE, 2.82, 26, MUTED, align="left"),
            label("Common additive effect   ·   Appropriately scaled baseline forecast",
                  LEFT_EDGE, 2.42, 26, MUTED, align="left"),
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

        # Both variance rows use fractions of their respective unadjusted variances.
        # Their bar lengths therefore compare proportions at fixed N.
        left, right, source_y, destination_y = -0.59, 6.04, 1.89, 1.36
        split = left + (right - left) * float(example.r_squared)
        gap = 0.055

        def band(start, end, y, color):
            return Rectangle(width=end - start, height=0.40, stroke_width=0,
                             fill_color=color, fill_opacity=1).move_to(p((start + end) / 2, y))

        source_label = label("Within-arm outcome variance", LEFT_EDGE, source_y,
                             26, MUTED, align="left")
        whole = band(left, right, source_y, CONTROL)
        whole_value = label("100%", (left + right) / 2, source_y, 24, BG, bold=True)
        self.at("variance")
        self.show(source_label, whole, whole_value)
        self.mark("within-arm-outcome-variance")

        predicted = band(left, split, source_y, CONTROL)
        residual = band(split, right, source_y, CONTROL)
        predicted_label = label(f"Predicted  {fmt(100 * example.r_squared, 0)}%",
                                (left + split) / 2 - gap, source_y, 24, BG, bold=True)
        residual_label = label(f"Residual  {fmt(100 * example.variance_ratio, 0)}%",
                               (split + right) / 2 + gap, source_y, 24, BG, bold=True)
        self.at("variance", 1)
        self.remove(whole, whole_value)
        self.add(predicted, residual)
        self.play(predicted.animate.shift(p(-gap, 0)).set_fill(FORECAST),
                  residual.animate.shift(p(gap, 0)).set_fill(ADJUSTED), run_time=0.70)
        self.show(predicted_label, residual_label, duration=0.22)
        self.mark("half-within-arm-variance")
        partition = VGroup(source_label, predicted, residual, predicted_label, residual_label)

        destination_label = label(f"Estimate variance at N = {example.adjusted_n:,}",
                                  LEFT_EDGE, destination_y, 25, MUTED, align="left")
        destination_track = Rectangle(width=right - left, height=0.40, stroke_color=BORDER,
                                      stroke_width=2).move_to(p((left + right) / 2, destination_y))
        residual_end = left + (right - split)
        remaining = band(left, residual_end, destination_y, ADJUSTED)
        remaining_value = label(f"{fmt(100 * example.variance_ratio, 0)}% of original",
                                (left + residual_end) / 2, destination_y, 24, BG, bold=True)
        self.at("precision")
        self.show(destination_label, destination_track, duration=0.22)
        self.play(TransformFromCopy(residual, remaining), run_time=0.83)
        self.show(remaining_value, duration=0.20)
        self.mark("residual-to-estimate-variance")

        root = label(f"SE   √{fmt(example.variance_ratio, 2)} ≈ {fmt(example.se_ratio, 2)}",
                     (residual_end + right) / 2, destination_y, 24, ADJUSTED, bold=True)
        self.at("precision", 1)
        self.play(FadeOut(destination_track), FadeIn(root), run_time=0.23)
        self.play(UpdateFromAlphaFunc(adjusted, lambda row, a:
                                     row.set_se(1 + a * (example.se_ratio - 1))), run_time=1.38)
        fixed_n_variance = VGroup(destination_label, remaining, remaining_value, root)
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
        self.play(FadeOut(fixed_n_variance), run_time=0.20)
        self.at("enroll", 1)
        self.play(UpdateFromAlphaFunc(unadjusted, enroll), run_time=1.50)
        self.mark("unadjusted-enrollment-grows")
        self.mark("equal-precision-sample-sizes")
        sizes = VGroup(planning, assumptions, axis, headings, unadjusted, adjusted, partition, target)

        case = mortality_example()
        self.at("prognosis")
        clinical = section("Separate hypothetical sepsis trial   /   Death by day 28")
        risk_title = label("Forecast each patient’s risk of death under usual care",
                           0, 2.02, 34, INK, bold=True)
        fixed = label("Clinician or model   ·   Before randomization", 0, 1.24, 29, FORECAST)
        self.remove(sizes)
        self.add(clinical)
        self.show(risk_title, fixed)
        self.mark("usual-care-forecasts-fixed")

        self.at("arms")
        self.play(FadeOut(VGroup(risk_title, fixed)), run_time=0.27)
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
        target_risk = label("Prespecify the 28-day risk difference in all randomized patients",
                            LEFT_EDGE, -0.84, 29, INK, align="left")
        self.play(FadeOut(VGroup(ax, forecast_end, observed_end, change)), FadeIn(target_risk),
                  run_time=0.43)
        self.mark("prespecified-marginal-risk")
        self.at("plan", 1)
        self.show(label("Use a confidence interval for this estimator and trial design",
                        LEFT_EDGE, -1.49, 29, INK, align="left"))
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
        question = label(self.timeline["title"], LEFT_EDGE, 2.16, 26, INK, align="left")
        self.show(question, threshold)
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
        self.remove(question)
        self.show(compatible)
        self.mark("smaller-rises-zero-and-falls")
