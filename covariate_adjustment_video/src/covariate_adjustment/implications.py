"""Clinical application, the fitted-regression boundary and interval interpretation."""

from manim import Create, FadeIn, FadeOut, Indicate, VGroup

from covariate_adjustment.statistics import mortality_example, mortality_intervals
from covariate_adjustment.style import (
    ADJUSTED, BORDER, CONTROL, FORECAST, INK, LEFT_EDGE, MUTED, RAW, TREATMENT,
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
        self.at("correct", 1)
        signed_change = arrow(xf, y, xo, y, ADJUSTED, 5)
        self.grow(signed_change, duration=0.80)
        result = label(f"{fmt(case.v * 100, 0)} pp", (xf + xo) / 2, -0.57, 40,
                       ADJUSTED, bold=True)
        at_number(self, "correct", 1, 0.60)
        self.show(result, duration=0.24)
        self.mark("adjusted-risk-difference")
        self.at("interpret", 1)
        self.play(Indicate(observed[:3], color=RAW, scale_factor=1.025), run_time=0.79)
        self.mark("observed-trial-risks-retained")


class Rigor(NarratedScene):
    number = "06"

    def chapter(self):
        self.add(header(self.timeline["title"], "Regression adjustment  /  Repeating random assignment"))
        x_plan, x_draw, x_fit = -4.66, -0.18, 4.35
        upper, lower = 0.90, -0.30
        headings = VGroup(*(
            label(title, x, 1.91, 32, MUTED, bold=True)
            for title, x in (("Before assignment", x_plan), ("Possible draw", x_draw),
                             ("Adjustment", x_fit))
        ))
        protocol = node("Same trial plan", x_plan, 0.30, 3.22, color=FORECAST)
        draws = VGroup(node("Assignment A", x_draw, upper, 3.06),
                       node("Assignment B", x_draw, lower, 3.06))
        split = VGroup(
            arrow(-3.00, 0.38, -1.76, upper, MUTED, 3),
            arrow(-3.00, 0.22, -1.76, lower, MUTED, 3),
        )
        converge = VGroup(
            arrow(1.42, upper, 2.35, 0.44, MUTED, 3),
            arrow(1.42, lower, 2.35, 0.14, MUTED, 3),
        )
        fixed = node("Same patient scores", x_fit, 0.30, 3.86, color=FORECAST)
        all_fixed = node("Same scores\nand multiplier", x_fit, 0.30, 3.86,
                         color=FORECAST, height=1.05)
        self.at("fixed")
        self.show(headings, protocol)
        self.at("fixed", 1)
        self.grow(*split)
        self.show(draws)
        self.at("fixed", 2)
        self.grow(*converge)
        self.show(fixed)
        self.at("fixed", 3)
        self.swap(fixed, all_fixed)
        self.mark("same-correction-rule-across-assignments")

        self.at("refit")
        prespecified = node("Predictors and\nregression model", x_plan, 0.30, 3.22,
                            color=FORECAST, height=1.11)
        self.play(FadeOut(all_fixed), FadeOut(converge), run_time=0.31)
        self.swap(protocol, prespecified)
        self.at("refit", 1)
        refit_paths = VGroup(
            arrow(1.43, upper, 2.35, upper, MUTED, 3),
            arrow(1.43, lower, 2.35, lower, MUTED, 3),
        )
        fits = VGroup(node("Fit to outcomes A", x_fit, upper, 3.85, color=ADJUSTED),
                      node("Fit to outcomes B", x_fit, lower, 3.85, color=ADJUSTED))
        self.grow(*refit_paths)
        self.show(fits)
        self.at("refit", 3)
        fit_note = label("The fitted coefficients can vary across assignments.",
                         0, -1.43, 35, ADJUSTED, bold=True)
        self.show(fit_note)
        self.mark("refitting-can-change-coefficients")

        self.at("boundary")
        picture = VGroup(headings, prespecified, split, draws, refit_paths, fits, fit_note)
        self.play(FadeOut(picture), run_time=0.30)
        rule = label("Fixed scores and multiplier", LEFT_EDGE, 1.40, 39, FORECAST,
                     align="left", bold=True)
        exact = label("Exactly unbiased in the randomized example", LEFT_EDGE, 0.75, 36,
                      INK, align="left")
        self.show(rule, exact)
        self.at("boundary", 1)
        divider = line(LEFT_EDGE, 0.21, 6.23, 0.21, BORDER)
        fitted = label("Regression fitted to trial outcomes", LEFT_EDGE, -0.35, 39,
                       ADJUSTED, align="left", bold=True)
        inference = label("Justification depends on the estimator and trial design",
                          LEFT_EDGE, -1.00, 36, INK, align="left")
        self.show(divider, fitted, inference)
        self.mark("finite-sample-proof-boundary")

        self.at("plan")
        self.play(FadeOut(VGroup(rule, exact, divider, fitted, inference)), run_time=0.32)
        rows = (
            ("Predictors", "Prognostic measurements at baseline"),
            ("Target", "28-day risk difference in all randomized patients"),
            ("Uncertainty", "Confidence interval for this estimator and design"),
        )
        for (name, detail), cue, y in zip(rows, (0, 1, 3), (1.31, 0.21, -0.89)):
            if cue:
                self.at("plan", cue)
            self.show(line(LEFT_EDGE, y + 0.48, 6.25, y + 0.48),
                      label(name, LEFT_EDGE, y, 38, FORECAST if cue == 0 else INK,
                            align="left", bold=True),
                      label(detail, -3.14, y, 32, INK, align="left"))
        self.mark("prespecified-trial-analysis")


class ValueOfPrecision(NarratedScene):
    number = "07"

    def chapter(self):
        case = mortality_intervals()
        self.add(header(self.timeline["title"],
                        f"Separate hypothetical mortality trial  /  {fmt(case.confidence_level * 100, 0)}% confidence intervals"))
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
        self.at("trial")
        self.show(ax, caption)
        at_number(self, "trial", 0, 0.76)
        self.show(centers, duration=0.28)
        self.mark("same-mortality-point-estimate")
        thresholds = []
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
            thresholds.append(threshold)
            self.mark(("benefit", "harm")[cue] + "-threshold")

        def half_interval(y, bound, color, places):
            x = ax.x(bound)
            path = VGroup(line(zero_x, y, x, y, color, 5.3),
                          line(x, y - 0.12, x, y + 0.12, color, 3.3))
            endpoint = label(fmt(bound, places, signed=True), x, y + 0.30, 34, color, bold=True)
            return path, endpoint

        for beat, limits, y, color, places, anchors in (
            ("wide", case.unadjusted, raw_y, RAW, 0, ((1, 0.16), (1, 0.34))),
            ("narrow", case.adjusted, adjusted_y, ADJUSTED, 1, ((1, 0.73), (2, 0.08))),
        ):
            for bound, (cue, fraction) in zip(limits, anchors):
                at_number(self, beat, cue, fraction)
                path, endpoint = half_interval(y, bound, color, places)
                self.play(Create(path[0]), Create(path[1]), FadeIn(endpoint), run_time=0.42)
            self.bring_to_front(centers)
            self.mark(beat + "-confidence-limits")

        self.at("ask")
        self.play(Indicate(thresholds[1][1], color=TRUTH, scale_factor=1.045), run_time=0.72)
        self.mark("read-harm-threshold")
        self.at("read")
        self.grow(line(hi, raw_y, ax.x(case.unadjusted[1]), raw_y, TRUTH, 7), duration=0.50)
        self.at("read", 1)
        self.grow(line(ax.x(case.unadjusted[0]), raw_y, lo, raw_y, TRUTH, 7), duration=0.50)
        self.mark("wide-interval-reaches-both-important-effects")
        self.at("read", 2)
        inside = line(ax.x(case.adjusted[0]), adjusted_y, ax.x(case.adjusted[1]),
                      adjusted_y, ADJUSTED, 7)
        self.grow(inside, duration=0.72)
        self.bring_to_front(centers)
        self.mark("narrow-interval-ends-inside-both-thresholds")
