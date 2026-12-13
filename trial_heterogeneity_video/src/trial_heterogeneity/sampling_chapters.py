"""Repeat a fixed trial, then use one real interval to calibrate a standard error."""

from manim import Create, FadeIn, FadeOut, GrowFromPoint, LaggedStart, VMobject, VGroup
import numpy as np

from trial_heterogeneity.model import (
    SAMPLING, SAMPLING_MODEL, SAMPLING_SE, Z, Estimate, estimator_draws, pair_probabilities,
)
from trial_heterogeneity.style import (
    AMBER, COMMON, EFFECT_CAPTION, INK, LEFT, MUTED, NULL, RAW,
    NarratedScene, bracket, ci_path, dot, fmt, label, mortality_axis, point, rule,
)


def rejection_regions(axis):
    """Show both critical values on the estimate scale, with a distinct central line style."""
    cutoff = Z * SAMPLING_SE
    ends = [axis.left, axis.x(-cutoff), axis.x(cutoff), axis.right]
    labels = ["Significant", "Nonsignificant", "Significant"]
    pieces = VGroup()
    for index, name in enumerate(labels):
        left, right = ends[index:index+2]
        color = MUTED if index == 1 else AMBER
        pieces.add(rule(left+.02, 1.43, right-.02, 1.43, color, 3.4,
                        dash=.055 if index == 1 else None),
                   label(name, (left+right)/2, 1.78, 39, color, max_width=right-left-.16))
    for x in ends[1:3]:
        pieces.add(rule(x, axis.y, x, 1.52, NULL, 2.0, dash=.065))
    return pieces


def estimate_dots(axis, estimates):
    """Stack dots without changing any estimate's horizontal position."""
    placed, items = [], []
    for estimate in estimates:
        x = axis.x(estimate)
        level = 0
        blocked = {other_level for other_x, other_level in placed if abs(x-other_x) < .18}
        while level in blocked:
            level += 1
        placed.append((x, level))
        items.append(dot(x, axis.y+.16+level*.184, RAW, radius=.076))
    return items


class TH03(NarratedScene):
    number = "03"

    def chapter(self):
        axis = mortality_axis(y=-.38, left=-5.92, right=5.92)
        axis.add(label(EFFECT_CAPTION, 0, -1.19, 39, INK))
        truth = SAMPLING_MODEL.mean
        fixed = label(f"True effect   {fmt(truth)} percentage points", LEFT, 3.22,
                      48, COMMON, align="left", bold=True)
        design = label("Same population, protocol and sample size",
                       LEFT, 2.60, 38, MUTED, align="left")
        reference = axis.guide(truth, 1.01, color=COMMON, dash=.11)
        truth_label = label(f"True {fmt(truth)}", axis.x(truth)-.12, 1.02,
                            37, COMMON, align="right")
        self.add(axis)
        self.show(fixed, reference, truth_label)
        self.at(1, 1)
        self.show(design)
        self.mark("one-fixed-effect-and-protocol")

        draws = estimator_draws()[:SAMPLING["shown"]]
        dots = estimate_dots(axis, draws)
        outlet = point(axis.left+.79, .87)
        key = label("One dot = one independent trial", 0, -1.91, 40, INK)
        self.at(1, 2)
        self.play(GrowFromPoint(dots[0], outlet), FadeIn(key), run_time=.80)
        self.mark("first-independent-trial")
        self.at(2)
        regions = rejection_regions(axis)
        self.show(regions)
        self.play(LaggedStart(*(GrowFromPoint(d, outlet) for d in dots[1:3]), lag_ratio=.68),
                  run_time=1.46)
        self.mark("first-three-outside-same-boundary")
        self.at(2, 1, offset=2.30)
        self.play(GrowFromPoint(dots[3], outlet), run_time=1.12)
        x, y = dots[3].get_center()[:2]
        fourth = VGroup(rule(x+.08, y+.08, x+.70, y+.48, AMBER),
                        label("Trial 4", x+.78, y+.49, 35, AMBER, align="left"))
        self.show(fourth, duration=.30)
        self.mark("fourth-trial-inside")
        self.at(2, 2, offset=1.60)
        self.play(FadeOut(fourth),
                  LaggedStart(*(GrowFromPoint(d, outlet) for d in dots[4:]), lag_ratio=.14),
                  run_time=1.85)
        self.mark("sixteen-unselected-trials")

        power = SAMPLING["power"]
        _, first_only, second_only, _ = pair_probabilities(power)
        power_note = label(f"Each independent trial has {power:.0%} power",
                           LEFT, 2.60, 39, MUTED, align="left")
        split = label(f"{first_only+second_only:.0%} of pairs give one significant result",
                      0, -1.99, 44, AMBER, bold=True, max_width=12.1)
        self.at(3)
        self.hide(key, design, duration=.21)
        self.show(power_note, duration=.27)
        self.at(3, 1)
        self.show(split)
        self.mark("model-probability-for-a-pair")

        self.at(4)
        self.hide(regions, power_note, split, truth_label, duration=.34)
        curve = VMobject(color=COMMON, stroke_width=3.8).set_points_as_corners([
            point(axis.x(x), axis.y + 9.40 * SAMPLING_MODEL.pdf(x))
            for x in np.linspace(axis.low, axis.high, 200)
        ])
        curve_label = label("Expected distribution", axis.x(truth)-1.53, 1.53,
                            37, MUTED, align="right")
        self.play(Create(curve), FadeIn(curve_label), run_time=.80)
        self.mark("expected-spread-of-estimates")
        self.at(4, 1)
        ruler_y = .94
        ruler = bracket(axis.x(truth), axis.x(truth+SAMPLING_SE), ruler_y, AMBER)
        se_label = label(f"1 standard error = {fmt(SAMPLING_SE, 2)} pp",
                         axis.x(truth+SAMPLING_SE)+.18, ruler_y, 39, AMBER, align="left",
                         max_width=5.20)
        self.show(ruler, se_label)
        self.mark("sampling-standard-error")

        self.at(4, 2)
        est = Estimate(draws[0], SAMPLING_SE)
        interval_y = .28
        interval = ci_path(axis, est, interval_y, RAW)
        name = label("First trial’s 95% CI", LEFT+.10, interval_y, 39, INK, align="left")
        delta = point(axis.x(est.value)-axis.x(truth), 0)
        self.play(*(FadeOut(item) for item in [curve, curve_label, reference, *dots[1:]]),
                  dots[0].animate.move_to(point(axis.x(est.value), interval_y)),
                  ruler.animate.shift(delta), se_label.animate.shift(delta), FadeIn(name),
                  run_time=.78)
        self.play(Create(interval), run_time=.72)
        half_width = bracket(axis.x(est.value), axis.x(est.interval[1]), 1.70, RAW)
        half_label = label(f"95% half-width = {Z:.2f} SE",
                           axis.x(est.interval[1])+.18, 1.70, 39, INK, align="left",
                           max_width=4.85)
        self.at(4, 3)
        self.show(half_width, half_label, duration=.55)
        self.mark("first-trial-interval-and-ruler")
