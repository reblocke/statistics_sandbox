"""Repeated trial estimates and their expected sampling variation."""

from manim import FadeIn, GrowFromPoint, LaggedStart, VMobject, VGroup
import numpy as np

from trial_heterogeneity.model import (
    SAMPLING, SAMPLING_MODEL, SAMPLING_SE, Estimate, estimator_draws, pair_probabilities,
)
from trial_heterogeneity.style import (
    AMBER, COMMON, EFFECT_CAPTION, INK, LEFT, MUTED, NULL, RAW,
    ForestRow, NarratedScene, bracket, dot, fmt, label, mortality_axis,
    panel, point, prompt, rule,
)


class SamplingDistribution:
    def __init__(self):
        axis = self.axis = mortality_axis(y=-.75, left=-5.33, right=6.03)
        axis.add(label(EFFECT_CAPTION, (axis.left+axis.right)/2, -1.47,
                       37, INK, max_width=11.86))
        truth = SAMPLING_MODEL.mean
        self.references = VGroup(
            axis.guide(truth, 1.82, color=COMMON, dash=.105),
            axis.guide(0, 1.82),
            label(f"True effect  {fmt(truth)} pp", axis.x(truth)-1.30,
                  2.10, 39, COMMON, bold=True),
            label("No effect", axis.x(0)+.54, 2.10, 37, MUTED),
        )
        self.density_axis = VGroup(
            rule(axis.left, axis.y, axis.left, self.density_y(.25), NULL),
            label("Density", axis.left, 2.10, 36, MUTED, align="left"),
        )
        for density in (.10, .20):
            y = self.density_y(density)
            self.density_axis.add(rule(axis.left-.065, y, axis.left+.065, y, NULL),
                                  label(f"{density:.2f}", axis.left-.11, y, 34, MUTED, align="right"))
        self.curve = VMobject(color=COMMON, stroke_width=4.0).set_points_as_corners([
            point(axis.x(x), self.density_y(SAMPLING_MODEL.pdf(x)))
            for x in np.linspace(axis.low, axis.high, 180)
        ])

    def density_y(self, density):
        return self.axis.y + 10.1 * density


def estimate_dots(axis, estimates):
    """Stack only the y positions to keep nearby estimates distinct."""
    placed = []
    items = []
    for estimate in estimates:
        x = axis.x(estimate)
        level = 0
        blocked = {other_level for other_x, other_level in placed if abs(x-other_x) < .186}
        while level in blocked:
            level += 1
        placed.append((x, level))
        items.append(dot(x, axis.y+.19+level*.193, RAW, radius=.071))
    return items


class TH02(NarratedScene):
    number = "02"

    def chapter(self):
        self.title("Hypothetical sepsis trials  ·  Repeating one protocol")
        chart = SamplingDistribution()
        axis = chart.axis
        truth = SAMPLING_MODEL.mean
        draws = estimator_draws()
        dots = estimate_dots(axis, draws[:SAMPLING["shown"]])
        self.add(axis, chart.references)
        self.mark("fixed-underlying-effect")

        outlet = point(-1.96, 1.04)
        protocol = VGroup(
            panel(-4.20, 1.04, 4.02, 1.26),
            label("Same trial protocol", -4.20, 1.31, 39, INK, bold=True, max_width=3.68),
            rule(-2.19, 1.04, outlet[0], outlet[1], RAW, 3.0),
        )
        sampling = label("Enroll and randomize", -4.20, .81, 34, MUTED, max_width=3.71)
        self.at(1, 1)
        self.show(protocol)
        self.at(1, 2)
        self.show(sampling)
        self.at(1, 3)
        dot_key = label("One dot = one trial estimate", 0, -2.03, 41, INK, bold=True)
        self.play(GrowFromPoint(dots[0], outlet), FadeIn(dot_key), run_time=1.05)
        self.mark("one-protocol-one-trial-estimate")
        self.at(1, 4)
        question = prompt("Where will the next estimate land?")
        self.swap(dot_key, question)
        self.mark("predict-the-next-estimate")

        self.at(2)
        self.hide(question, duration=.20)
        self.play(GrowFromPoint(dots[1], outlet), run_time=.90)
        self.mark("second-trial-same-protocol")
        self.at(2, 0, offset=1.65)
        self.play(LaggedStart(*(GrowFromPoint(item, outlet) for item in dots[2:]), lag_ratio=.14),
                  run_time=2.16)
        self.mark("sixteen-trial-estimates")
        self.at(2, 1)
        self.show(dot_key, duration=.30)
        self.at(2, 2)
        self.hide(protocol, sampling, dot_key, *dots[1:], duration=.31)
        self.show(chart.density_axis, duration=.26)
        self.draw(chart.curve, duration=.66)
        self.mark("sampling-density")
        self.at(2, 3)
        ruler = VGroup(
            bracket(axis.x(truth-SAMPLING_SE), axis.x(truth), .95, RAW, height=.085),
            label("One standard error", axis.x(truth-SAMPLING_SE)-.17, 1.23, 38, INK, align="right"),
            label(f"{fmt(SAMPLING_SE, 2)} pp", axis.x(truth-SAMPLING_SE)-.17, .68,
                  37, MUTED, align="right"),
        )
        self.show(ruler)
        self.mark("one-standard-error")
        self.at(3)
        estimate = Estimate(draws[0], SAMPLING_SE)
        interval = ForestRow(axis, estimate, -2.00)
        caption = label("First trial’s 95% CI", LEFT+.11, -2.00, 41, INK, align="left", bold=True)
        self.hide(dots[0], duration=.18)
        self.show(caption, interval.estimate_dot, duration=.30)
        self.draw(interval.interval, duration=.48)
        self.at(3, 1)
        half_width = label("Half-width ≈ 2 SE", axis.x(estimate.interval[1])+.31,
                           -2.00, 37, INK, align="left", max_width=4.35)
        self.show(half_width)
        self.mark("one-confidence-interval")

        self.at(4)
        self.hide(*self.body(), duration=.27)
        power = SAMPLING["power"]
        conditions = label(f"Two independent trials  ·  {power:.0%} power per trial",
                           0, 1.66, 44, INK, bold=True, max_width=12.1)
        self.show(conditions, duration=.30)
        self.at(4, 1)
        outcome = label("Exactly one trial rejects the no-effect hypothesis",
                        0, .80, 43, INK, max_width=11.95)
        self.show(outcome)
        self.at(4, 1, offset=2.10)
        probabilities = pair_probabilities(power)
        chance = probabilities[1] + probabilities[2]
        readout = label(f"{chance:.0%} of pairs", 0, -.12, 70, AMBER, bold=True)
        miss = 1 - power
        calculation = label(f"{power:.0%} × {miss:.0%} + {miss:.0%} × {power:.0%}",
                            0, -1.05, 43, MUTED)
        self.show(readout, calculation)
        self.mark("discordance-at-equal-power")
