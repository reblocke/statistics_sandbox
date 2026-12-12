"""Separate trial planning from the opening observed result."""

from manim import Dot, FadeIn, FadeOut, Polygon, Transform, ValueTracker, VGroup, VMobject
import numpy as np

from .fixtures import (
    PLANNING, PLANNING_EQUAL_EFFECT, PLANNING_N, PLANNING_SIZES, PLANNING_TRUE_LOSS,
    PRECISION_TARGET, PRESPECIFIED_EXAMPLE_MARGIN,
)
from .calculations import ALPHA, PP, TARGET_POWER
from .observed import trial_display
from .style import (
    AMBER, EDGE, GUIDE, INK, MUTED, NEW, PLANNING_DOMAIN, NarratedScene, DifferenceAxis,
    arrow, bracket, fmt, header, label, lerp_position, line,
    panel, point, prompt,
)

DESIGN = "Planning example  ·  10% risk per arm"
POWER_PCT = f"{PP*TARGET_POWER:.0f}%"
PLAN_MARGIN = PRESPECIFIED_EXAMPLE_MARGIN


def size_card(n, *, reverse_visible=True):
    x = 4.20
    box = panel(x, .12, 4.13, 3.12)
    rows = VGroup(
        box,
        label(f"{n:,} per arm", x, 1.21, 48, bold=True, width=3.72),
        label("95% CI half-width", x, .65, 32, MUTED, width=3.82),
        label(f"{fmt(PLANNING.half_width(n), 2)} pp", x, .10, 46, bold=True),
    )
    if reverse_visible:
        margin = PLANNING.margin_for_power(n, PLANNING_EQUAL_EFFECT)
        rows.add(line(2.40, -.25, 6.0, -.25),
                 label(f"{POWER_PCT} power margin", x, -.57, 32, MUTED, width=3.78),
                 label(f"{fmt(margin, 2)} pp", x, -1.04, 46, AMBER, bold=True))
    return rows


class SamplingPlot:
    def __init__(self):
        self.axis = DifferenceAxis(
            domain=PLANNING_DOMAIN, ticks=(-12, -8, -4, 0, 4, 8, 12),
            span=(-5.88, 1.70), y=-1.14,
        )
        mid = sum(self.axis.span)/2
        self.fixed = VGroup(
            self.axis,
            self.axis.zero_guide(top=.68),
            label("Sampling distribution", -5.87, 1.78, 40, bold=True, align="left"),
            label("Possible estimates (pp)", mid, -2.14, 36, MUTED),
        )

    def distribution(self, n, *, show_margin=True, shade=True):
        axis = self.axis

        def xy(value):
            density = PLANNING.density(value, n, PLANNING_EQUAL_EFFECT)
            return point(axis.x(value), axis.y + (1.88/.63)*density)

        xs = np.linspace(*axis.domain, num=161)
        curve = VMobject(color=NEW, stroke_width=4).set_points_as_corners([xy(x) for x in xs])
        width = PLANNING.half_width(n)
        anticipated = bracket(axis.x(-width), axis.x(width), -1.81, height=.07, width=3.2)
        result = VGroup(curve, anticipated)
        if not show_margin:
            return result
        margin = PLANNING.margin_for_power(n, PLANNING_EQUAL_EFFECT)
        mx = axis.x(margin)
        result.add(line(mx, axis.y, mx, .73, AMBER, 3.2, dashed=True),
                   label("Margin", mx+.09, .98, 36, AMBER, align="left", width=1.34))
        if shade:
            cutoff = PLANNING.estimate_cutoff(n, margin)
            left = np.linspace(axis.domain[0], cutoff, num=120)
            area = Polygon(
                point(axis.span[0], axis.y), *[xy(x) for x in left], point(axis.x(cutoff), axis.y),
                stroke_width=0, fill_color=NEW, fill_opacity=.27,
            ).set_z_index(-1)
            pos = axis.x(cutoff)
            result.add(area, line(pos, axis.y, pos, .73, INK, 3),
                       label("Cutoff", pos-.09, .98, 36, align="right", width=1.34))
        return result


def power_note():
    return VGroup(
        label(f"{POWER_PCT} left of cutoff", 4.20, -1.74, 37, NEW),
        label(f"True loss 0 pp  ·  α = {ALPHA:.3f}", 4.20, -2.15, 34, MUTED, width=4.22),
    )


def gap_axis(y):
    return DifferenceAxis(domain=PLANNING_DOMAIN, span=(-4.95, 4.95), y=y,
                          ticks=(-12, 12))


def gap_diagram(axis, truth, null, *, ni=False):
    y = axis.y
    truth_x, null_x = axis.x(truth), axis.x(null)
    segment = bracket(truth_x, null_x, y+.27, NEW, height=.075, width=4)
    gap = label(f"{fmt(abs(null-truth))} pp", (truth_x+null_x)/2, y+.51, 36, NEW, bold=True)
    end = f"Margin {fmt(null, signed=True)}" if ni else "Zero"
    return VGroup(
        segment, gap,
        Dot(point(truth_x, y), color=NEW, radius=.073),
        line(null_x, y, null_x, y+.19, AMBER, 3.4, dashed=True),
        label(f"Assumed {fmt(truth, signed=True)}", truth_x-.10, y-.33, 34, MUTED, align="right"),
        label(end, null_x+.18, y-.33, 34, AMBER, align="left"),
    )


def sizing_flow():
    return VGroup(
        label("Design from a justified loss", -6.10, 1.57, 47, bold=True, align="left"),
        label("Margin + expected effect", -4.35, .91, 39, width=3.51),
        arrow(-2.44, .91, -1.83, .91),
        label("Target power", -.03, .91, 40),
        arrow(1.82, .91, 2.44, .91),
        label("Required sample", 4.40, .91, 40, width=3.60),
    )


def budget_flow():
    return VGroup(
        label("Design within a recruitment limit", -6.10, -.24, 47, bold=True, align="left"),
        label("Available sample", -4.40, -.89, 40, width=3.42),
        arrow(-2.56, -.89, -2.03, -.89),
        label("Achievable precision", -.03, -.89, 40, width=3.68),
        line(2.12, -.89, 2.83, -.89, AMBER, 3, dashed=True),
        line(2.39, -.77, 2.56, -1.01, AMBER, 3),
        line(2.39, -1.01, 2.56, -.77, AMBER, 3),
        label("Acceptable loss", 4.58, -.89, 39, MUTED, width=3.27),
    )


class Feasibility(NarratedScene):
    def chapter(self):
        self.add(header("Sample size and the margin it can support", DESIGN))
        plot = SamplingPlot()
        n = PLANNING_N
        card = size_card(n, reverse_visible=False)
        sampled = plot.distribution(n, show_margin=False)
        self.at("planning", 1)
        self.show(plot.fixed, card[:2])
        self.at("planning", 3)
        self.show(sampled[0])
        self.at("planning", 4)
        self.show(sampled[1], *card[2:])
        self.mark("design-thousand-half-width")

        self.at("power", 2)
        full_card = size_card(n)
        with_margin = plot.distribution(n, shade=False)
        self.show(*full_card[4:], *with_margin[2:])
        self.mark("reverse-margin-thousand")
        self.at("power", 3)
        note = power_note()
        with_power = plot.distribution(n)
        self.show(*with_power[4:], note)
        shown = VGroup(*sampled, *with_margin[2:], *with_power[4:])
        card = VGroup(*card, *full_card[4:])
        self.mark("area-left-of-estimator-cutoff")

        for cue, new_n in ((0, 250), (2, 4000)):
            self.at("n_changes", cue)
            tracker = ValueTracker(n)
            dynamic = plot.distribution(n)
            dynamic.add_updater(
                lambda current: current.become(plot.distribution(round(tracker.get_value())))
            )
            self.remove(shown, *shown)
            self.add(dynamic)
            next_card = size_card(new_n)
            self.play(tracker.animate.set_value(new_n), FadeOut(card), run_time=.80)
            dynamic.clear_updaters()
            self.remove(dynamic, tracker)
            shown = plot.distribution(new_n)
            self.add(shown)
            self.show(next_card, seconds=.40)
            card = next_card
            n = new_n
            self.mark(f"n-{n}-width-and-reverse-margin")

        self.at("n_changes", 3)
        question = prompt("Would patients accept a different loss?", y=-2.05)
        bottom_graph_label = plot.fixed[-1]
        self.play(FadeOut(note), FadeOut(bottom_graph_label), FadeOut(shown[1]),
                  FadeIn(question), run_time=.42)
        self.mark("feasibility-question")

        self.at("gap", 0)
        card_thousand = size_card(PLANNING_N)
        back = plot.distribution(PLANNING_N)
        self.hide(question, card, seconds=.22)
        self.play(Transform(shown, back), run_time=.48)
        self.show(card_thousand, seconds=.25)
        self.add(bottom_graph_label)
        self.mark("back-to-thousand")
        top_axis = gap_axis(y=.93)
        bottom_axis = gap_axis(y=-.84)
        top_gap = gap_diagram(top_axis, -4, 0)
        top = VGroup(label("Superiority", -6.08, 1.62, 47, bold=True, align="left"),
                     top_axis, top_gap)
        self.swap(VGroup(plot.fixed, shown, card_thousand), top)
        self.mark("superiority-distance")

        self.at("gap", 1)
        ni_label = label("Noninferiority", -6.08, -.13, 47, bold=True, align="left")
        self.show(ni_label, bottom_axis)
        self.at("gap", 2)
        equal = PLANNING_EQUAL_EFFECT
        ni_gap = gap_diagram(bottom_axis, equal, PLAN_MARGIN, ni=True)
        size = label(f"{PLANNING.n_for_power(PLAN_MARGIN, equal):,} per arm", 4.86, -1.94, 40, bold=True)
        fixed_v = label("Same variance proxy", -4.19, -1.94, 35, MUTED)
        self.show(ni_gap, size, fixed_v)
        self.mark("ni-distance-under-equal-effect")
        self.at("gap", 3)
        smaller_gap = gap_diagram(bottom_axis, PLANNING_TRUE_LOSS, PLAN_MARGIN, ni=True)
        larger_n = label(f"{PLANNING.n_for_power(PLAN_MARGIN, PLANNING_TRUE_LOSS):,} per arm",
                         4.86, -1.94, 40, bold=True)
        self.hide(ni_gap[1], ni_gap[4], size, seconds=.22)
        self.play(Transform(ni_gap[0], smaller_gap[0]), Transform(ni_gap[2], smaller_gap[2]),
                  run_time=.47)
        self.show(smaller_gap[1], smaller_gap[4], larger_n, seconds=.28)
        self.mark("ni-distance-under-anticipated-loss")

        self.at("direction", 0)
        self.play(*[FadeOut(obj) for obj in self.mobjects[1:]], run_time=.4)
        self.show(budget_flow())
        self.at("direction", 1)
        self.show(sizing_flow())
        self.mark("which-direction-justifies-the-loss")


class PrecisionCurve:
    def __init__(self):
        self.span_x = (-5.50, .69)
        self.span_y = (-1.42, 1.41)
        self.domain_x = (250, 4000)
        self.domain_y = (0, 6)
        y, top = self.span_y
        start, stop = self.span_x
        self.axes = VGroup(
            line(start, y, stop, y, GUIDE),
            line(start, y, start, top, GUIDE),
            label("95% CI half-width (pp)", -2.38, 1.78, 41, bold=True),
            label("Participants per arm", -2.38, -2.13, 35, MUTED),
        )
        for n in (250, 1000, 2000, 3000, 4000):
            x = self.x(n)
            self.axes.add(line(x, y, x, y-.08, GUIDE, 2),
                          label(f"{n:,}", x, y-.30, 34, MUTED))
        for width in (0, 2, 4, 6):
            yp = self.y(width)
            self.axes.add(label(str(width), start-.45, yp, 35, MUTED, align="right"))
            if width:
                self.axes.add(line(start, yp, stop, yp, EDGE, 1.3))
        ns = np.linspace(*self.domain_x, num=151).round().astype(int)
        self.curve = VMobject(color=NEW, stroke_width=4.5).set_points_as_corners(
            [point(self.x(n), self.y(PLANNING.half_width(int(n)))) for n in ns],
        )

    def x(self, value):
        return lerp_position(value, self.domain_x, self.span_x)

    def y(self, value):
        return lerp_position(value, self.domain_y, self.span_y)

    def entry(self, n, row_y):
        h = PLANNING.half_width(n)
        x = self.x(n)
        val = self.y(h)
        glyph_mid = 4.02
        return VGroup(
            Dot(point(x, val), radius=.071, color=NEW),
            line(x, self.span_y[0], x, val, NEW, 1.8, dashed=True),
            label(f"{n:,}", 1.64, row_y, 35, MUTED, align="left"),
            bracket(glyph_mid-h*.26, glyph_mid+h*.26, row_y, INK, height=.073, width=3.1),
            Dot(point(glyph_mid, row_y), radius=.050, color=INK),
            label(fmt(h, 2), 6.23, row_y, 39, bold=True, align="right"),
        )


def sizing_table():
    required = PLANNING.n_for_precision(PRECISION_TARGET)
    precision = VGroup(
        panel(-3.17, .23, 5.97, 2.80),
        label("Precision", -3.17, 1.18, 51, bold=True),
        label(f"{PRECISION_TARGET:g} pp half-width", -3.17, .56, 45),
        label(f"{required:,} per arm", -3.17, -.21, 54, bold=True),
        label("Anticipated 95% confidence interval", -3.17, -.83, 35, MUTED, width=5.50),
    )
    ni_power = VGroup(
        panel(3.17, .23, 5.97, 2.80),
        label("NI power", 3.17, 1.18, 51, bold=True),
        label(f"{POWER_PCT} at true difference 0", 3.17, .60, 41, MUTED, width=5.43),
        line(.52, .22, 5.82, .22),
    )
    for y, delta in ((-.14, PLAN_MARGIN), (-.72, PRECISION_TARGET)):
        n = PLANNING.n_for_power(delta, PLANNING_EQUAL_EFFECT)
        ni_power.add(
            label(f"{delta:g} pp margin", .55, y, 37, align="left", width=2.53),
            label(f"{n:,} per arm", 5.79, y, 41, bold=True, align="right", width=2.59),
        )
    return precision, ni_power


class Precision(NarratedScene):
    def chapter(self):
        heading = header("Design for precision", DESIGN)
        self.add(heading)
        n = PLANNING_N
        h = PLANNING.half_width(n)
        axis = DifferenceAxis(
            domain=PLANNING_DOMAIN, span=(-5.64, 5.64), y=-.65,
            ticks=(-12, -8, -4, 0, 4, 8, 12), caption="Possible mortality difference estimate (pp)",
        )
        half = bracket(axis.x(-h), axis.x(h), .34, INK, height=.13)
        initial = VGroup(
            axis, axis.zero_guide(), half, Dot(point(axis.x(0), .34), color=INK, radius=.08),
            label("Illustrative 95% CI around a possible estimate", 0, 1.63, 45, bold=True),
            label(f"±{fmt(h, 2)} pp at {n:,} per arm", 0, .88, 45),
        )
        self.at("starting", 2)
        self.show(axis, initial[1], initial[4])
        self.at("starting", 4)
        self.show(half, initial[3], initial[5])
        self.at("starting", 5)
        question = prompt("Would doubling cut the width in half?")
        self.show(question)
        self.mark("precision-prediction")

        self.at("curve", 0)
        graph = PrecisionCurve()
        entries = [graph.entry(value, y) for value, y in zip(PLANNING_SIZES[1:], (1.00, .32, -.36, -1.04))]
        column = VGroup(
            label("n/arm", 1.54, 1.66, 34, MUTED, align="left", width=1.43),
            label("95% CI", 3.90, 1.66, 34, MUTED, width=1.54),
            label("h (pp)", 6.22, 1.66, 34, MUTED, align="right"),
        )
        self.swap(VGroup(initial, question), VGroup(graph.axes, graph.curve, column, entries[1]))
        self.mark("precision-curve-at-thousand")
        self.at("curve", 1)
        self.show(entries[2], entries[3])
        self.mark("twice-and-four-times")
        self.at("curve", 4)
        self.show(entries[0])
        self.mark("four-interval-widths")

        self.at("compare", 0)
        precision, ni = sizing_table()
        self.swap(VGroup(graph.axes, graph.curve, column, *entries), precision)
        self.at("compare", 2)
        self.show(ni)
        self.mark("two-different-design-objectives")

        self.at("objective", 0)
        objective = VGroup(
            label("Estimate the 1-year mortality difference", 0, 1.47, 53, bold=True),
            label(f"Anticipated 95% CI half-width  ·  {fmt(h, 2)} pp", 0, .73, 52),
            label(f"{n:,} per arm  ·  10% risks  ·  normal approximation", 0, -.07, 40, MUTED),
            label("Realized width can differ", 0, -.78, 40, MUTED),
        )
        self.swap(VGroup(precision, ni), objective)
        self.mark("report-feasible-precision")

        self.at("decision", 0)
        unresolved = label("Would this precision narrow a consequential uncertainty?",
                           0, -1.72, 45, bold=True, width=12.2)
        self.show(unresolved)
        self.mark("information-value")
        self.at("decision", 3)
        observed_heading = header("Return to the trial result", "Synthetic trial estimate  ·  1-year mortality")
        actual, zero, result = trial_display()
        self.play(FadeOut(VGroup(heading, objective, unresolved)),
                  FadeIn(VGroup(observed_heading, actual, zero, result)),
                  run_time=.55)
        self.mark("back-to-observed")
