"""Clinical application, the fitted-regression boundary and interval interpretation."""

from manim import Create, FadeIn, FadeOut, Indicate, VGroup

from covariate_adjustment.statistics import mortality_example, mortality_intervals
from covariate_adjustment.style import (
    ADJUSTED, CONTROL, FORECAST, INK, LEFT_EDGE, MUTED, RAW, TREATMENT,
    TRUTH, DifferenceAxis, NarratedScene, arrow, box, fmt, header, label,
    line, marker,
)


def node(words, x, y, width, *, color=INK, height=0.83, size=33):
    caption = label(words, x, y, size, color, bold=True)
    caption.scale(min(1, (width - 0.28) / caption.width, (height - 0.14) / caption.height))
    return VGroup(box(x, y, width, height, border=color), caption)


def at_number(scene, beat, index, fraction):
    """Place a numerical reveal within its spoken cue using the measured audio clock."""
    cue = scene.beats[beat]["cues"][index]
    start, end = cue["speech_start"], cue["speech_end"]
    scene.advance(start + fraction * (end - start), beat)


class MortalityRisk(NarratedScene):
    number = "05"

    def chapter(self):
        case = mortality_example()
        self.add(header(self.timeline["title"], "Hypothetical sepsis trial  /  28-day mortality"))

        self.at("trial")
        destination = node("Risk of death by day 28\nunder usual care", 3.13, 0.43, 5.50, height=1.26)
        self.show(destination)
        self.at("trial", 1)
        age = node("Age at enrollment", -3.94, 1.05, 4.44, color=FORECAST)
        organ = node("Baseline organ failure", -3.94, -0.19, 4.44, color=FORECAST)
        self.show(age, organ)
        self.at("trial", 2)
        paths = VGroup(
            line(-1.71, 1.05, -0.77, 0.43, FORECAST, 3),
            line(-1.71, -0.19, -0.77, 0.43, FORECAST, 3),
            arrow(-0.77, 0.43, 0.30, 0.43, FORECAST),
        )
        fixed = label("Scoring rule fixed before randomization", 0, -1.12, 35, FORECAST)
        self.grow(*paths)
        self.show(fixed)
        self.mark("risk-rule-fixed-before-randomization")

        x_name, x_treat, x_control, x_delta = -6.07, -0.98, 1.91, 5.15
        headings = VGroup(
            label("■  Treatment", x_treat, 1.78, 33, TREATMENT, bold=True),
            label("○  Control", x_control, 1.78, 33, CONTROL, bold=True),
            label("Difference", x_delta, 1.78, 33, INK, bold=True),
            line(-6.12, 1.43, 6.12, 1.43),
            line(-6.12, 0.58, 6.12, 0.58),
            line(-6.12, -0.27, 6.12, -0.27),
        )

        def row(name, risks, difference, y, color):
            return VGroup(
                label(name, x_name, y, 35, color, align="left"),
                label(f"{fmt(risks[0] * 100, 0)}%", x_treat, y, 44, color),
                label(f"{fmt(risks[1] * 100, 0)}%", x_control, y, 44, color),
                label(f"{fmt(difference * 100, 0, signed=True)} pp", x_delta, y, 42, color),
            )

        predicted = row("Baseline forecast", case.predicted, case.d, 1.04, FORECAST)
        observed = row("Observed mortality", case.observed, case.u, 0.18, RAW)

        self.at("forecast")
        self.play(FadeOut(VGroup(age, organ, paths, destination, fixed)), run_time=0.26)
        self.show(headings, predicted[0])
        at_number(self, "forecast", 0, 0.41)
        self.show(predicted[1], duration=0.26)
        at_number(self, "forecast", 1, 0.06)
        self.show(predicted[2], duration=0.26)
        at_number(self, "forecast", 2, 0.63)
        self.show(predicted[3], duration=0.26)
        self.mark("forecast-risk-difference")

        self.at("observe")
        self.show(observed[0])
        at_number(self, "observe", 1, 0.20)
        self.show(observed[1], duration=0.26)
        at_number(self, "observe", 1, 0.63)
        self.show(observed[2], duration=0.26)
        at_number(self, "observe", 2, 0.45)
        self.show(observed[3], duration=0.26)
        self.mark("observed-risk-difference")

        self.at("correct")
        ax = DifferenceAxis(-8, 8, (-8, -4, 0, 4, 8), -1.39, left=-5.59, right=5.59,
                            caption="Treatment minus control (percentage points)")
        xf, xo = ax.x(case.d * 100), ax.x(case.u * 100)
        y = -0.90
        marks = VGroup(
            line(xf, ax.y, xf, y, FORECAST, 2.7, dashed=True),
            line(xo, ax.y, xo, y, RAW, 2.7),
            marker("forecast", xf, ax.y), marker("raw", xo, ax.y),
            label(f"Forecast {fmt(case.d * 100, 0, signed=True)}", xf + 0.14, y, 31,
                  FORECAST, align="left"),
            label(f"Observed {fmt(case.u * 100, 0)}", xo - 0.14, y, 31, RAW, align="right"),
        )
        self.show(ax, marks)
        at_number(self, "correct", 0, 0.16)
        signed_change = arrow(xf, y, xo, y, ADJUSTED, 5)
        self.grow(signed_change, duration=0.80)
        self.mark("forecast-to-observed-arrow")
        result = label(f"{fmt(case.v * 100, 0)} pp", (xf + xo) / 2, -0.57, 40,
                       ADJUSTED, bold=True)
        at_number(self, "correct", 1, 0.60)
        self.show(result, duration=0.24)
        self.mark("adjusted-risk-difference")
        self.at("interpret", 1)
        self.play(Indicate(observed[:3], color=RAW, scale_factor=1.025), run_time=0.79)
        self.mark("observed-trial-risks-retained")


class ClinicalInterpretation(NarratedScene):
    number = "06"

    def chapter(self):
        first_title = header("How will you analyze the trial?", "Sepsis  /  Before looking at outcomes")
        self.add(first_title)
        left = node("Age and organ failure\nat enrollment", -3.82, 0.28, 4.20,
                    color=FORECAST, height=1.16)
        self.at("plan")
        self.show(left)
        self.mark("baseline-predictors")
        self.at("plan", 1)
        target = label("28-day mortality risk difference", 0, 1.72, 40, INK, bold=True)
        population = label("All randomized patients", 0, 1.13, 30, MUTED)
        self.show(target)
        self.at("plan", 2)
        self.show(population)
        self.mark("marginal-risk-target")

        self.at("fit")
        fixed = node("Fixed scores and weight", 3.58, 0.28, 4.45, color=FORECAST)
        connector = arrow(-1.62, 0.28, 1.26, 0.28, FORECAST, 3.3)
        self.grow(connector, duration=0.4)
        self.show(fixed, duration=0.36)
        self.mark("fixed-score-boundary")

        self.at("fit", 1)
        fit_a = node("Weights from draw A", 3.64, 0.22, 4.4, color=ADJUSTED, height=0.70)
        fit_b = node("Weights from draw B", 3.64, -0.80, 4.4, color=ADJUSTED, height=0.70)
        path_a = arrow(-1.62, 0.28, 1.34, 0.22, ADJUSTED, 3.2)
        path_b = arrow(-1.62, 0.28, 1.34, -0.80, ADJUSTED, 3.2)
        self.play(FadeOut(connector), FadeOut(fixed), run_time=0.25)
        self.grow(path_a, duration=0.4)
        self.show(fit_a, duration=0.29)
        self.at("fit", 2)
        self.grow(path_b, duration=0.4)
        self.show(fit_b, duration=0.29)
        self.mark("coefficients-can-change")
        self.at("fit", 3)
        uncertainty = label("Confidence interval for this estimator and trial design",
                            0, -1.73, 34, INK)
        self.show(uncertainty)
        self.mark("design-based-interval")

        self.at("trial")
        previous = VGroup(first_title, left, target, population, path_a, path_b, fit_a, fit_b, uncertainty)
        case = mortality_intervals()
        title = header(self.timeline["title"],
                       f"Separate hypothetical mortality trial  /  {fmt(case.confidence_level * 100, 0)}% confidence intervals")
        self.play(FadeOut(previous), FadeIn(title), run_time=0.4)
        ax = DifferenceAxis(-8, 8, (-8, -6, -4, -2, 0, 2, 4, 6, 8), -1.27,
                            left=-4.21, right=6.15)
        caption = label("Mortality risk difference (deaths per 100, treatment minus control)",
                        0, -1.99, 31, MUTED)
        zero_x = ax.x(case.estimate)
        lo, hi = (ax.x(t) for t in case.thresholds)
        raw_y, adjusted_y = 0.72, -0.30
        centers = VGroup(
            line(zero_x, ax.y + 0.08, zero_x, 1.40, MUTED, 2.3, dashed=True),
            marker("raw", zero_x, raw_y, 0.09), marker("adjusted", zero_x, adjusted_y, 0.09),
            label("Unadjusted", LEFT_EDGE, raw_y, 35, RAW, align="left", bold=True),
            label("Adjusted", LEFT_EDGE, adjusted_y, 35, ADJUSTED, align="left", bold=True),
        )
        self.show(ax, caption)
        at_number(self, "trial", 0, 0.76)
        self.show(centers, duration=0.28)
        self.mark("same-mortality-point-estimate")
        for cue, x, title, bound, sign in (
            (0, lo, "Important benefit", case.thresholds[0], "≤"),
            (1, hi, "Important harm", case.thresholds[1], "≥"),
        ):
            self.at("threshold", cue)
            threshold = VGroup(
                line(x, ax.y + 0.07, x, 1.44, TRUTH, 2.7, dashed=True),
                label(f"{title}\n{sign} {fmt(bound, 0, signed=True)} deaths per 100",
                      x - 0.30 if cue == 0 else x + 0.20, 1.91, 31, TRUTH, bold=True),
            )
            self.show(threshold)
            self.mark(("benefit", "harm")[cue] + "-threshold")

        def half_interval(y, bound, color, places):
            x = ax.x(bound)
            path = VGroup(line(zero_x, y, x, y, color, 5.3),
                          line(x, y - 0.12, x, y + 0.12, color, 3.3))
            endpoint = label(fmt(bound, places, signed=True), x, y + 0.30, 34, color, bold=True)
            return path, endpoint

        for beat, limits, y, color, places, anchors in (
            ("wide", case.unadjusted, raw_y, RAW, 0, ((0, 0.79), (1, 0.20))),
            ("narrow", case.adjusted, adjusted_y, ADJUSTED, 1, ((1, 0.73), (2, 0.08))),
        ):
            for bound, (cue, fraction) in zip(limits, anchors):
                at_number(self, beat, cue, fraction)
                path, endpoint = half_interval(y, bound, color, places)
                self.play(Create(path[0]), Create(path[1]), FadeIn(endpoint), run_time=0.42)
            self.bring_to_front(centers)
            self.mark(beat + "-confidence-limits")

        self.at("read")
        self.grow(line(hi, raw_y, ax.x(case.unadjusted[1]), raw_y, TRUTH, 7),
                  line(ax.x(case.unadjusted[0]), raw_y, lo, raw_y, TRUTH, 7), duration=0.60)
        self.mark("wide-interval-reaches-both-important-effects")
        self.at("read", 1)
        inside = line(ax.x(case.adjusted[0]), adjusted_y, ax.x(case.adjusted[1]),
                      adjusted_y, ADJUSTED, 7)
        self.grow(inside, duration=0.65)
        self.bring_to_front(centers)
        self.mark("narrow-interval-ends-inside-both-thresholds")
