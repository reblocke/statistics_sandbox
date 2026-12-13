"""Clinical trial planning, a baseline mortality forecast and the closing inference."""

from fractions import Fraction

from manim import Create, FadeIn, FadeOut, Transform, VGroup

from covariate_adjustment.statistics import efficiency_examples, mortality_example, mortality_intervals
from covariate_adjustment.style import (
    ADJUSTED, BORDER, CONTROL, FORECAST, INK, LEFT_EDGE, MUTED, RAW, RIGHT_EDGE,
    TREATMENT, TRUTH, DifferenceAxis, NarratedScene, arrow, fmt, label, line, marker,
)


def section(title):
    return VGroup(label(title, LEFT_EDGE, 3.48, 31, MUTED, align="left"),
                  line(LEFT_EDGE, 3.13, RIGHT_EDGE, 3.13))


class MortalityRisk(NarratedScene):
    number = "04"

    def chapter(self):
        example = next(e for e in efficiency_examples() if e.r_squared == Fraction(1, 2))
        planning = section("Trial planning   /   Balanced continuous-outcome example")
        variation = label("Variation in follow-up hemoglobin within each arm", 0, 2.42, 39, INK, bold=True)
        left, right, y = -5.48, 5.48, 1.67
        middle = left + float(example.r_squared) * (right - left)
        total = line(left, y, right, y, CONTROL, 13)
        self.add(planning, variation, total)
        self.at("size", 1, offset=0.25)
        explained = line(left, y, middle, y, FORECAST, 13)
        split = line(middle, y - 0.16, middle, y + 0.16, INK, 2.8)
        shares = VGroup(label(f"{fmt(example.r_squared * 100, 0)}% explained at baseline",
                              (middle + left) / 2, 1.18, 32, FORECAST),
                        label("Remaining variation", (middle + right) / 2, 1.18, 32, CONTROL))
        self.grow(explained, duration=0.77)
        self.show(split, shares)
        self.mark("half-within-arm-variance")

        n_adjusted = example.adjusted_n
        n_raw = int(n_adjusted * example.size_ratio)
        x0, full_width = -2.80, 7.05
        size_title = label("Enrollment for approximately equal precision", LEFT_EDGE, 0.36, 35,
                           INK, align="left", bold=True)
        yt, yb = -0.34, -1.04
        def enrollment(name, size, height, color):
            end = x0 + full_width * size / n_raw
            return VGroup(label(name, LEFT_EDGE, height, 36, color, align="left"),
                          line(x0, height, end, height, color, 11),
                          label(f"{size:,}", end + 0.18, height, 37, color, align="left", bold=True))

        adjusted = enrollment("Adjusted", n_adjusted, yt, ADJUSTED)
        unadjusted = enrollment("Unadjusted", n_raw, yb, RAW)
        setting = label("Common additive effect and an appropriately scaled baseline forecast",
                        0, -1.84, 30, MUTED)
        self.at("size", 2)
        self.show(size_title, setting)
        self.play(FadeIn(adjusted[0]), Create(adjusted[1]), FadeIn(adjusted[2]), run_time=0.75)
        self.at("size", 3, offset=0.28)
        self.play(FadeIn(unadjusted[0]), Create(unadjusted[1]), FadeIn(unadjusted[2]), run_time=0.86)
        self.mark("equal-precision-sample-sizes")
        sizes = VGroup(planning, variation, total, explained, split, shares, size_title,
                       setting, adjusted, unadjusted)

        case = mortality_example()
        self.at("prognosis")
        clinical = section("Separate hypothetical sepsis trial   /   Death by day 28")
        risk_title = label("What is this patient’s risk under usual care?", 0, 2.33, 41, INK, bold=True)
        self.swap(sizes, VGroup(clinical, risk_title))
        self.at("prognosis", 1)
        fixed = label("Enrolling clinician’s forecast before randomization", 0, 1.66, 34, FORECAST)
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
        self.at("prognosis", 4)
        model = label("Clinician or prediction model   ·   Two illustrative patients", 0, 1.66, 33, FORECAST)
        self.swap(fixed, model)

        self.at("arms")
        self.play(FadeOut(VGroup(risk_title, model, risk_axis, profiles)), run_time=0.32)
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
        self.show(endpoint("Forecast", xf, "forecast", FORECAST, "left"))
        self.mark("forecast-risk-difference")
        self.at("arms", 1)
        self.show(observed, endpoint("Observed", xo, "raw", RAW, "right"))
        self.mark("observed-risk-difference")
        self.at("correct", offset=0.24)
        change = arrow(xf, yf, xo, yf, ADJUSTED, 5.5)
        self.grow(change, duration=0.92)
        self.mark("forecast-to-observed-arrow")
        self.at("correct", 1, offset=0.22)
        self.show(label(f"Adjusted difference  {fmt(case.v * 100, 0)} pp",
                        0, -0.12, 39, ADJUSTED, bold=True))
        self.mark("adjusted-risk-difference")


class ClinicalInterpretation(NarratedScene):
    number = "05"

    def chapter(self):
        plan = section("Sepsis trial   /   Analysis plan")
        self.add(plan)
        rules = VGroup()
        for index, (heading, detail) in enumerate((
            ("Timing", "Fix the forecasts before assignment"),
            ("Target contrast", "Risk difference in all randomized patients"),
            ("Uncertainty", "Interval for this estimator and design"),
        )):
            self.at("plan", index)
            y = 1.85 - index * 1.10
            row = VGroup(label(heading, LEFT_EDGE, y, 31, FORECAST, align="left", bold=True),
                         label(detail, -2.35, y, 32, INK, align="left"),
                         line(LEFT_EDGE, y - 0.54, RIGHT_EDGE, y - 0.54))
            self.show(row)
            rules.add(row)
            if index:
                self.mark(("prespecified-marginal-risk", "estimator-specific-interval")[index - 1])

        self.at("trial")
        case = mortality_intervals()
        trial = section(f"Separate hypothetical mortality trial   /   {fmt(case.confidence_level * 100, 0)}% confidence intervals")
        self.swap(VGroup(plan, rules), trial)
        ax = DifferenceAxis(-8, 8, (-8, -6, -4, -2, 0, 2, 4, 6, 8), -1.26, left=-4.27, right=6.09)
        units = label("Treatment minus control (deaths per 100 patients)", 0, -1.97, 33, MUTED)
        zero = ax.x(case.estimate)
        raw_y, adjusted_y = 0.82, -0.28
        ref = line(zero, ax.y + 0.08, zero, 1.48, MUTED, 2.2, dashed=True)
        raw_dot = marker("raw", zero, raw_y, 0.10)
        adjusted_dot = marker("adjusted", zero, adjusted_y, 0.09)
        rows = VGroup(label("Unadjusted", LEFT_EDGE, raw_y, 32, RAW, align="left", bold=True),
                      label("Adjusted", LEFT_EDGE, adjusted_y, 32, ADJUSTED, align="left", bold=True))
        self.show(ax, units, ref, rows)
        self.at("trial", 0, offset=2.25)
        self.show(raw_dot, adjusted_dot)
        self.mark("both-mortality-estimates-zero")

        self.at("threshold")
        for bound, title, relation in zip(case.thresholds, ("Important benefit", "Important harm"), ("≤", "≥")):
            x = ax.x(bound)
            threshold = VGroup(
                line(x, ax.y + 0.075, x, 1.48, TRUTH, 2.7, dashed=True),
                label(f"{title}\n{relation} {fmt(bound, 0, signed=True)} per 100",
                      x, 1.97, 30, TRUTH, bold=True),
            )
            self.show(threshold, duration=0.38)
        self.mark("clinical-thresholds")

        def interval(bounds, height, color):
            lo, hi = (ax.x(bound) for bound in bounds)
            return VGroup(line(lo, height, hi, height, color, 5.7),
                          line(lo, height - 0.13, lo, height + 0.13, color, 3.4),
                          line(hi, height - 0.13, hi, height + 0.13, color, 3.4))

        def values(bounds, height, digits, color):
            return VGroup(*(label(fmt(bound, digits, signed=True), ax.x(bound), height + 0.31, 32,
                                  color, bold=True) for bound in bounds))

        self.at("wide")
        wide = interval(case.unadjusted, raw_y, RAW)
        wide_values = values(case.unadjusted, raw_y, 0, RAW)
        self.grow(*wide, duration=0.69)
        self.show(wide_values, duration=0.30)
        self.bring_to_front(raw_dot)
        self.mark("wide-interval-crosses-thresholds")

        self.at("narrow")
        moving = wide.copy().set_color(ADJUSTED)
        self.add(moving)
        self.play(Transform(moving, interval(case.unadjusted, adjusted_y, ADJUSTED)),
                  VGroup(wide, wide_values).animate.set_opacity(0.58), run_time=0.63)
        self.bring_to_front(adjusted_dot)
        self.play(Transform(moving, interval(case.adjusted, adjusted_y, ADJUSTED)), run_time=1.29)
        self.show(values(case.adjusted, adjusted_y, 1, ADJUSTED), duration=0.30)
        self.mark("interval-contracts-inside-thresholds")
        self.at("read", 1)
        inference = label("Smaller effects and zero remain compatible", 0, 2.78, 32,
                          INK, bold=True)
        self.show(inference)
        self.mark("small-effects-and-zero-remain")
