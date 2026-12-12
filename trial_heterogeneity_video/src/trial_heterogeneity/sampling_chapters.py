"""Repeated trial estimates and their expected sampling variation."""

from manim import FadeIn, LaggedStart, VMobject, VGroup
import numpy as np

from trial_heterogeneity.model import (
    SAMPLING, SAMPLING_MODEL, SAMPLING_SE, Estimate, estimator_draws, pair_probabilities,
)
from trial_heterogeneity.style import (
    AMBER, COMMON, EFFECT_CAPTION, INK, LEFT, MUTED, NULL, RAW,
    ForestRow, NarratedScene, bracket, dot, fmt, label, mortality_axis,
    point, prompt, rule,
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


class TH03(NarratedScene):
    number = "03"

    def chapter(self):
        self.title("Synthetic sepsis trials  ·  Repeated experiments")
        chart = SamplingDistribution()
        axis = chart.axis
        truth = SAMPLING_MODEL.mean
        draws = estimator_draws()
        dots = estimate_dots(axis, draws[:SAMPLING["shown"]])
        dot_key = label("One dot = one trial estimate", 0, -2.03, 41, INK, bold=True)
        self.add(axis, dot_key, dots[0])
        self.mark("repeated-estimates-opening")
        self.play(LaggedStart(*(FadeIn(item) for item in dots[1:4]), lag_ratio=.55), run_time=1.0)
        self.at(1, 1)
        self.play(LaggedStart(*(FadeIn(item) for item in dots[4:8]), lag_ratio=.55), run_time=1.25)
        self.at(1, 2)
        self.play(FadeIn(chart.references),
                  LaggedStart(*(FadeIn(item) for item in dots[8:12]), lag_ratio=.55), run_time=1.25)
        self.at(1, 3)
        self.play(LaggedStart(*(FadeIn(item) for item in dots[12:]), lag_ratio=.45), run_time=1.25)
        self.mark("sixteen-trial-estimates")
        self.at(1, 5)
        question = prompt("How far might these estimates spread?")
        self.hide(dot_key, duration=.15)
        self.show(question, duration=.32)
        self.mark("sampling-spread-question")

        self.at(2)
        self.hide(question, *dots, duration=.30)
        self.show(chart.density_axis, duration=.26)
        self.draw(chart.curve, duration=.66)
        self.mark("sampling-density")
        self.at(2, 1)
        ruler = VGroup(
            bracket(axis.x(truth-SAMPLING_SE), axis.x(truth), .95, RAW, height=.085),
            label("One standard error", axis.x(truth-SAMPLING_SE)-.17, 1.23, 38, INK, align="right"),
            label(f"{fmt(SAMPLING_SE, 2)} pp", axis.x(truth-SAMPLING_SE)-.17, .68,
                  37, MUTED, align="right"),
        )
        self.show(ruler)
        self.mark("one-standard-error")
        self.at(2, 2)
        estimate = Estimate(draws[0], SAMPLING_SE)
        interval = ForestRow(axis, estimate, -2.00)
        caption = label("One trial’s 95% CI", LEFT+.11, -2.00, 41, INK, align="left", bold=True)
        self.show(interval, caption)
        self.at(2, 3)
        half_width = label("Half-width ≈ 2 SE", axis.x(estimate.interval[1])+.31,
                           -2.00, 37, INK, align="left", max_width=4.35)
        self.show(half_width)
        self.mark("one-confidence-interval")

        self.at(3)
        self.hide(*self.body(), duration=.27)
        power = SAMPLING["power"]
        conditions = label(f"Two independent trials  ·  {power:.0%} power per trial",
                           0, 1.66, 44, INK, bold=True, max_width=12.1)
        self.show(conditions, duration=.30)
        self.at(3, 1)
        outcome = label("Exactly one trial rejects the no-effect hypothesis",
                        0, .80, 43, INK, max_width=11.95)
        self.show(outcome)
        self.at(3, 2)
        probabilities = pair_probabilities(power)
        chance = probabilities[1] + probabilities[2]
        readout = label(f"{chance:.0%} of pairs", 0, -.12, 70, AMBER, bold=True)
        miss = 1 - power
        calculation = label(f"{power:.0%} × {miss:.0%} + {miss:.0%} × {power:.0%}",
                            0, -1.05, 43, MUTED)
        self.show(readout, calculation)
        self.mark("discordance-at-equal-power")
