"""Repeated-estimator draws, sampling uncertainty, and two-trial rejection decisions."""

from manim import DOWN, Create, FadeIn, FadeOut, GrowFromEdge, LaggedStart, Rectangle, VMobject, VGroup
import numpy as np

from trial_heterogeneity.model import (
    AXES, SAMPLING, SAMPLING_MODEL, SAMPLING_SE, Z, Estimate, density_histogram,
    estimator_draws, pair_probabilities, rejection_probabilities,
)
from trial_heterogeneity.style import (
    AMBER, BG, COMMON, EFFECT_CAPTION, INK, LEFT, MUTED, NULL, RAW, RIGHT,
    ForestRow, NarratedScene, bracket, dot, fmt, label, mortality_axis, panel,
    point, prompt, rule,
)


class SamplingDistribution:
    """One literal risk-difference scale and a fixed density scale in both chapters."""

    def __init__(self):
        axis = self.axis = mortality_axis(y=-.75, left=-5.33, right=6.03)
        axis.add(label(EFFECT_CAPTION, (axis.left+axis.right)/2, -1.47, 37, INK,
                       max_width=11.86))
        truth = SAMPLING_MODEL.mean
        self.references = VGroup(
            axis.guide(truth, 1.82, color=COMMON, dash=.105),
            axis.guide(0, 1.82),
            label(f"True effect  {fmt(truth)} pp", axis.x(truth)-1.30, 2.10, 39, COMMON, bold=True),
            label("No effect", axis.x(0)+.54, 2.10, 37, MUTED),
        )
        self.density_axis = VGroup(
            rule(axis.left, axis.y, axis.left, self.density_y(.25), NULL),
            label("Density", axis.left, 2.10, 36, MUTED, align="left"),
        )
        for value in (.10, .20):
            y = self.density_y(value)
            self.density_axis.add(rule(axis.left-.065, y, axis.left+.065, y, NULL),
                                  label(f"{value:.2f}", axis.left-.11, y, 34, MUTED, align="right"))
        self.curve = VMobject(color=COMMON, stroke_width=4.0).set_points_as_corners(
            self.boundary(axis.low, axis.high)
        )

    def density_y(self, density):
        return self.axis.y + 10.1 * density

    def boundary(self, low, high):
        return [point(self.axis.x(x), self.density_y(SAMPLING_MODEL.pdf(x)))
                for x in np.linspace(low, high, 180)]

    def histogram(self, draws):
        axis = self.axis
        edges, densities = density_histogram(draws, *AXES["mortality"], SAMPLING["bin_width"])
        bars = []
        for low, high, density in zip(edges, edges[1:], densities):
            if density == 0:
                continue
            height = self.density_y(density)-axis.y
            bars.append(
                Rectangle(width=axis.x(high)-axis.x(low), height=height,
                          fill_color=RAW, fill_opacity=.24, stroke_color=RAW,
                          stroke_width=1.25, stroke_opacity=.67)
                .move_to(point((axis.x(low)+axis.x(high))/2, axis.y+height/2))
            )
        return VGroup(*bars)

    def rejection_tail(self, low, high):
        axis = self.axis
        coords = [point(axis.x(low), axis.y), *self.boundary(low, high),
                  point(axis.x(high), axis.y), point(axis.x(low), axis.y)]
        return VMobject(color=AMBER, fill_color=AMBER, fill_opacity=.36, stroke_width=0
                        ).set_points_as_corners(coords)


def first_estimate_dots(axis, estimates):
    """Stack only the y positions to keep nearby dots distinct."""
    last = []
    items = []
    for estimate in estimates:
        x = axis.x(estimate)
        level = 0
        blocked = {other_level for other_x, other_level in last if abs(x-other_x) < .186}
        while level in blocked:
            level += 1
        last.append((x, level))
        items.append(dot(x, axis.y+.19+level*.193, RAW, radius=.071))
    return items


class TH03(NarratedScene):
    number = "03"

    def chapter(self):
        self.title("Synthetic sepsis trials  ·  Repeated experiments")
        chart = SamplingDistribution()
        axis = chart.axis
        truth = SAMPLING_MODEL.mean

        protocol = VGroup(
            panel(0, .16, 12.06, 2.65),
            label("Same trial protocol", 0, 1.07, 47, INK, bold=True),
            rule(-5.72, .73, 5.72, .73),
            label("Eligibility, comparator, sample size, and analysis",
                  0, .35, 40, INK, max_width=11.38),
            label("28-day mortality by assigned group", 0, -.22, 39, MUTED),
        )
        known = label(f"True risk difference  {fmt(truth)} pp  ·  Known in this example",
                      0, 2.12, 43, COMMON, bold=True, max_width=12.2)
        independent = label("New patients and independent assignment in each trial",
                            0, -.79, 39, MUTED, max_width=11.4)
        self.show(known)
        self.at(1, 1)
        self.show(protocol)
        self.at(1, 2)
        self.show(independent)
        self.mark("fixed-protocol-and-effect")
        self.at(1, 3)
        question = prompt("What pattern would the results make?")
        self.show(question)
        self.mark("repetition-question")

        self.at(2)
        self.hide(known, protocol, independent, question)
        dot_key = label("One dot = one trial estimate", 0, -2.01, 43, INK, bold=True)
        self.show(axis, chart.references, dot_key)
        draws = estimator_draws()
        dots = first_estimate_dots(axis, draws[:SAMPLING["shown"]])
        self.play(LaggedStart(*(FadeIn(item) for item in dots[:4]), lag_ratio=.60), run_time=1.52)
        self.at(2, 1)
        self.play(LaggedStart(*(FadeIn(item) for item in dots[4:10]), lag_ratio=.62), run_time=2.05)
        self.at(2, 2)
        self.play(LaggedStart(*(FadeIn(item) for item in dots[10:]), lag_ratio=.62), run_time=2.05)
        self.mark("first-consecutive-trial-estimates")
        self.at(2, 3)
        bars = chart.histogram(draws)
        count = label(f"{len(draws)} simulated estimates  ·  Histogram area = 1",
                      0, -2.02, 40, INK, bold=True)
        self.play(*(FadeOut(item) for item in dots), FadeOut(dot_key), FadeIn(count), run_time=.37)
        self.play(FadeIn(chart.density_axis),
                  LaggedStart(*(GrowFromEdge(item, DOWN) for item in bars), lag_ratio=.10),
                  run_time=1.02)
        self.mark("normalized-sampling-histogram")

        self.at(3)
        self.draw(chart.curve, duration=.77)
        self.mark("theoretical-sampling-density")
        self.at(3, 1)
        ruler = VGroup(
            bracket(axis.x(truth-SAMPLING_SE), axis.x(truth), .95, RAW, height=.085),
            label("One standard error", axis.x(truth-SAMPLING_SE)-.17, 1.23, 38, INK, align="right"),
            label(f"{fmt(SAMPLING_SE, 2)} pp", axis.x(truth-SAMPLING_SE)-.17, .68,
                  37, MUTED, align="right"),
        )
        self.show(ruler)
        self.mark("one-se-on-sampling-density")
        self.at(3, 2)
        trial = Estimate(draws[0], SAMPLING_SE)
        ci = ForestRow(axis, trial, -2.00)
        ci_label = label("One trial’s 95% CI", LEFT+.11, -2.00, 41, INK, align="left", bold=True)
        self.play(FadeOut(count), FadeIn(ci), FadeIn(ci_label), run_time=.48)
        self.at(3, 3)
        half_label = label("Half-width ≈ 2 SE",
                           axis.x(trial.interval[1])+.31, -2.00, 37, INK, align="left",
                           max_width=RIGHT-axis.x(trial.interval[1])-.39)
        self.show(half_label)
        self.mark("sampling-se-versus-one-ci")

        self.at(4, 1)
        self.hide(*bars, ruler, ci, ci_label, half_label)
        conclusion = label("Sampling uncertainty predicts the spread of estimates",
                           0, -2.02, 42, INK, bold=True, max_width=12.25)
        self.show(conclusion)
        self.mark("shared-sampling-curve-for-replication")


ROOT_X = -5.49
ROOT_Y = .20
FIRST_X = -2.65
SECOND_X = 1.56
NODE_WIDTH = 3.12
FIRST_YS = (1.09, -.70)
SECOND_YS = (1.52, .66, -.27, -1.13)


def trial_branch(x, y, outcome, probability):
    return VGroup(
        panel(x, y, NODE_WIDTH, .61),
        label(outcome, x-NODE_WIDTH/2+.17, y, 38, INK, align="left"),
        label(f"{probability:.0%}", x+NODE_WIDTH/2-.17, y, 38, INK, align="right", bold=True),
    )


class ProbabilityTree:
    """Branch factors refer to trials; leaves refer to whole pairs."""

    def __init__(self, power):
        p_no = 1-power
        self.leaves = pair_probabilities(power)
        self.factors = ((power, power), (power, p_no), (p_no, power), (p_no, p_no))
        self.headings = VGroup(label("First trial rejects?", FIRST_X, 2.12, 42, INK,
                                     bold=True, max_width=3.60),
                               label("Second trial rejects?", SECOND_X, 2.12, 42, INK,
                                     bold=True, max_width=3.60))
        self.pair_heading = label("All pairs", 5.14, 2.12, 42, INK, bold=True)
        self.root = VGroup(dot(ROOT_X, ROOT_Y, RAW, .084),
                           label("Pair", ROOT_X-.12, ROOT_Y+.35, 37, MUTED))
        self.first_paths = tuple(
            rule(ROOT_X, ROOT_Y, FIRST_X-NODE_WIDTH/2, y, NULL, 3.2)
            for y in FIRST_YS)
        self.first_nodes = tuple(
            trial_branch(FIRST_X, y, decision, chance)
            for y, decision, chance in zip(FIRST_YS, ("Yes", "No"), (power, p_no)))
        self.second_paths = tuple(
            rule(FIRST_X+NODE_WIDTH/2, FIRST_YS[index//2], SECOND_X-NODE_WIDTH/2, y, NULL, 3.2)
            for index, y in enumerate(SECOND_YS))
        self.second_nodes = tuple(
            trial_branch(SECOND_X, y, "Yes" if index % 2 == 0 else "No", self.factors[index][1])
            for index, y in enumerate(SECOND_YS))
        self.leaf_labels = tuple(
            label(f"{first:.0%} × {second:.0%} = {probability:.0%}", RIGHT-.03, y,
                  37, INK, align="right", max_width=3.05)
            for (first, second), probability, y in zip(self.factors, self.leaves, SECOND_YS)
        )

    def highlight(self, index):
        return VGroup(
            rule(FIRST_X+NODE_WIDTH/2, FIRST_YS[index//2], SECOND_X-NODE_WIDTH/2,
                 SECOND_YS[index], AMBER, 4.6),
            node_outline(SECOND_X, SECOND_YS[index]),
        )


def node_outline(x, y):
    return panel(x, y, NODE_WIDTH, .61, edge=AMBER, fill=BG).set_fill(opacity=0)


class TH04(NarratedScene):
    number = "04"

    def chapter(self):
        self.title("Probability of rejection  ·  Fixed effect and independent trials")
        chart = SamplingDistribution()
        axis = chart.axis
        self.add(axis, chart.density_axis, chart.references, chart.curve)
        self.mark("same-sampling-density")

        self.at(1, 1)
        limit = Z*SAMPLING_SE
        left_prob, right_prob = rejection_probabilities(SAMPLING_MODEL.mean, SAMPLING_SE)
        left_tail = chart.rejection_tail(axis.low, -limit).set_z_index(-1)
        right_tail = chart.rejection_tail(limit, axis.high).set_z_index(-1)
        cutoffs = VGroup(
            rule(axis.x(-limit), axis.y, axis.x(-limit), chart.density_y(SAMPLING_MODEL.pdf(-limit)),
                 AMBER, 3.2),
            rule(axis.x(limit), axis.y, axis.x(limit), axis.y+.26, AMBER, 3.2),
        )
        tail_labels = VGroup(
            label("Left tail", -3.40, 1.50, 40, AMBER, bold=True),
            label(f"Below {fmt(-limit, 2)} pp", -3.40, .94, 38, INK),
            label("Right tail", 4.44, 1.50, 40, AMBER, bold=True),
            label(f"Above {fmt(limit, 2, signed=True)} pp", 4.44, .94, 38, INK),
            label(f"≈ {round(right_prob*1_000_000)} in a million", 4.44, .40, 36, MUTED),
            rule(axis.x(limit), axis.y+.26, 3.86, .11, AMBER, 2.4),
        )
        self.show(left_tail, right_tail, cutoffs, tail_labels)
        self.mark("both-literal-rejection-tails")
        self.at(1, 2)
        power = label(f"≈ {left_prob+right_prob:.0%} power at the true effect",
                      0, -2.03, 43, INK, bold=True)
        self.show(power)
        self.mark("two-sided-power")

        self.at(2)
        self.hide(*self.body())
        tree = ProbabilityTree(SAMPLING["power"])
        fixed = label("Fixed treatment effect  ·  Independent trials with equal power",
                      0, -2.04, 39, MUTED, max_width=12.34)
        self.show(tree.root, tree.headings[0], fixed)
        self.at(2, 1)
        self.play(*(Create(path) for path in tree.first_paths), *(FadeIn(item) for item in tree.first_nodes),
                  run_time=.68)
        self.mark("first-rejection-branches")
        self.at(2, 2)
        question = prompt("In what fraction of pairs will exactly one trial reject?")
        self.hide(fixed, duration=.18)
        self.show(question, duration=.32)
        self.mark("pair-discordance-question")

        self.at(3)
        self.hide(question)
        self.play(FadeIn(tree.headings[1]), FadeIn(tree.pair_heading),
                  *(Create(path) for path in tree.second_paths),
                  *(FadeIn(item) for item in tree.second_nodes), run_time=.82)
        self.mark("second-rejection-branches")
        for cue, index in enumerate((0, 3, 1, 2), start=1):
            self.at(3, cue)
            self.show(tree.leaf_labels[index])
        self.mark("four-joint-probabilities")
        self.at(3, 5)
        discordant = (tree.highlight(1), tree.highlight(2))
        discordance = tree.leaves[1]+tree.leaves[2]
        summary = label(f"Exactly one rejects   {tree.leaves[1]:.0%} + {tree.leaves[2]:.0%} = {discordance:.0%}",
                        0, -2.03, 46, AMBER, bold=True)
        self.show(*discordant, summary)
        self.mark("unconditional-discordance")

        self.at(4)
        self.hide(tree.first_paths[1], tree.first_nodes[1], *tree.second_paths[2:],
                  *tree.second_nodes[2:], tree.pair_heading, *tree.leaf_labels, *discordant, summary)
        conditional_heading = label("First trial rejected", 5.04, 2.12, 38, INK,
                                    bold=True, max_width=2.65)
        self.show(conditional_heading)
        self.at(4, 1)
        conditional = tree.leaves[1]/SAMPLING["power"]
        fraction = label(f"{conditional:.0%}", 5.11, SECOND_YS[1], 54, AMBER, bold=True)
        statement = label("The second trial can fail to reject even when the first rejected",
                          0, -2.04, 39, INK, max_width=12.33)
        self.show(tree.highlight(1), fraction, statement)
        self.mark("conditional-on-first-rejection")
        self.at(4, 2)
        conclusion = label("Different verdicts can arise with one underlying effect",
                           0, -2.04, 42, INK, bold=True, max_width=12.25)
        self.hide(statement, duration=.18)
        self.show(conclusion, duration=.32)
