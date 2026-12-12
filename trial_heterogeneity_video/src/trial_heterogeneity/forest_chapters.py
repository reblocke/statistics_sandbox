"""The fitted common effect and the two-collection dispersion comparison."""

from manim import RIGHT, Circle, Create, FadeIn, Transform, VMobject, VGroup
import numpy as np

from trial_heterogeneity.model import AXES, COLLECTIONS, chi_square_density, fit_common_effect, vote_counts
from trial_heterogeneity.style import (
    AMBER, COMMON, EFFECT_CAPTION, INK, MUTED, NULL, RAW, DifferenceAxis, ForestPlot,
    NarratedScene, bracket, diamond, dot, fmt, label, point, prompt, rule,
)


COMPACT_ROWS = (1.16, .685, .21, -.265, -.74)
FITS = {name: fit_common_effect(trials) for name, trials in COLLECTIONS.items()}


def compact_collection(name, side):
    left, right, id_x = (-5.72, -.56, -6.22) if side == "left" else (.81, 5.97, .35)
    axis = DifferenceAxis(AXES["mortality"], (-20, -10, 0, 10), -.90,
                          left=left, right=right, tick_size=32)
    return ForestPlot(axis, COLLECTIONS[name], COMPACT_ROWS, id_x, radius=.070)


def panel_compare():
    plot_a = compact_collection("A", "left")
    plot_b = compact_collection("A", "right")
    guides = VGroup()
    for name, plot in (("A", plot_a), ("B", plot_b)):
        top = plot.ys[0] + .22
        guides.add(plot.axis.guide(FITS[name].estimate.value, top, color=COMMON, dash=.105),
                   plot.axis.guide(0, top))
    keys = VGroup(
        label("Collection A", -3.66, 2.19, 44, INK, bold=True),
        label("Collection B", 3.66, 2.19, 44, INK, bold=True),
        label("0 = no effect", 0, 2.19, 33, MUTED, max_width=2.69),
        label(EFFECT_CAPTION, 0, -1.53, 34, INK),
        rule(0, -.97, 0, 1.82),
    )
    return plot_a, plot_b, guides, keys


def vote_summary():
    benefit, no_rejection, _ = vote_counts(COLLECTIONS["A"])
    trial_se = COLLECTIONS["A"][0].se
    summary = label(
        f"Both sets  ·  {benefit} reject for benefit  ·  {no_rejection} do not reject  ·  Trial SE {fmt(trial_se, 1)} pp",
        0, -2.06, 37, INK, bold=True, max_width=12.30,
    )
    fits = []
    for name, x in (("A", -3.45), ("B", 3.45)):
        fit = FITS[name].estimate
        fits.append(label(f"Fitted mean {fmt(fit.value)} pp  ·  SE {fmt(fit.se, 2)} pp",
                          x, 1.67, 35, COMMON, max_width=5.66))
    return VGroup(summary, *fits)


def departure_ruler(plot, fit, color):
    """Show the first trial's departure with a tick for each full SE."""
    axis = plot.axis
    value, mean = plot.trials[0].value, fit.estimate.value
    units = abs(fit.residuals[0])
    y = plot.ys[0]
    ruler_y = y + .20
    estimate_x = axis.x(value)
    ruler = VGroup(
        bracket(estimate_x, axis.x(mean), ruler_y, color, height=.058),
        Circle(radius=.126, color=color, stroke_width=2.5).move_to(point(estimate_x, y)),
    )
    step = (value-mean) / units
    ticks = VGroup()
    for unit in range(1, int(units)+1):
        x = axis.x(mean + unit*step)
        ticks.add(rule(x, ruler_y-.07, x, ruler_y+.07, INK, 2.5))
    return ruler, ticks


def q_reference():
    maximum = .20
    axis = DifferenceAxis(AXES["q"], (0, 4, 8, 12, 16, 20, 24, 28, 32), -.94,
                          left=-5.41, right=6.10, caption="Cochran’s Q", signed=False)
    df = FITS["A"].df
    top = axis.y + 2.33

    def height(q):
        return axis.y + (top-axis.y) * chi_square_density(q, df) / maximum

    def boundary(low, high):
        return [point(axis.x(q), height(q)) for q in np.linspace(low, high, 251)]

    curve = VMobject(color=COMMON, stroke_width=4.4)
    curve.set_points_as_corners(boundary(axis.low, axis.high))
    y_axis = VGroup(rule(axis.left, axis.y, axis.left, top, NULL),
                    label("Density", axis.left, 1.66, 35, MUTED, align="left"))
    for value in (.10, .20):
        y = axis.y + (top-axis.y) * value / maximum
        y_axis.add(rule(axis.left-.075, y, axis.left+.075, y, NULL),
                   label(f"{value:.2f}", axis.left-.11, y, 33, MUTED, align="right"))
    heading = label(f"Common-effect reference  ·  χ² with {df} degrees of freedom",
                    0, 2.08, 41, INK, bold=True, max_width=12.30)
    areas, markers = {}, {}
    for name, color in (("A", RAW), ("B", AMBER)):
        q = FITS[name].q
        x = axis.x(q)
        tail = VMobject(color=color, stroke_width=0, fill_color=color, fill_opacity=.29)
        tail.set_points_as_corners([point(x, axis.y), *boundary(q, axis.high),
                                   point(axis.x(axis.high), axis.y), point(x, axis.y)])
        areas[name] = tail.set_z_index(-1)
        mark = dot(x, axis.y+.06, color, .080) if name == "A" else diamond(x, axis.y+.06, color)
        marker_top = height(q) if name == "A" else axis.y+.37
        markers[name] = VGroup(mark, rule(x, axis.y+.14, x, marker_top, color, 2.4))
    return VGroup(axis, y_axis, heading), curve, areas, markers


def tail_readout(name, x, color, decimals):
    fit = FITS[name]
    mark = dot(0, 0, color, .080) if name == "A" else diamond(0, 0, color)
    words = label(f"{name}  ·  Q = {fmt(fit.q, 1)}", 0, 0, 40, color, bold=True)
    header = VGroup(mark, words).arrange(RIGHT, buff=.15).move_to(point(x, 1.31))
    return VGroup(
        header,
        label(f"{100*fit.tail:.{decimals}f}%", x, .68, 46, INK, bold=True),
        label("at or above", x, .11, 35, MUTED),
    )


class TH04(NarratedScene):
    number = "04"

    def chapter(self):
        self.title("Constructed sepsis trials")
        plot_a, plot_b, guides, keys = panel_compare()
        votes, fit_a, fit_b = vote_summary()
        plots = (guides, keys, plot_a.group, plot_b.group, fit_a, fit_b)
        self.add(*plots)
        self.mark("two-identical-collections")

        self.at(1, 3)
        spread = compact_collection("B", "right")
        self.play(*(Transform(old, new) for old, new in zip(plot_b.rows, spread.rows)), run_time=2.8)
        self.mark("intervals-travel-with-estimates")
        self.at(1, 5)
        self.show(votes)
        self.mark("same-votes-fits-and-precision")

        self.at(2, 0)
        question = prompt("Which spread is harder to reconcile with one effect?", y=-2.08, height=.54)
        self.swap(votes, question)
        self.mark("consider-the-two-spreads")
        self.at(2, 1)
        residuals = VGroup(plot_a.residuals(FITS["A"].estimate.value),
                           spread.residuals(FITS["B"].estimate.value))
        self.hide(question, duration=.26)
        self.draw(residuals, duration=.70)
        self.mark("departures-from-each-fitted-line")

        self.at(2, 2)
        result = spread.trials[0]
        mean = FITS["B"].estimate.value
        distance = abs(result.value-mean)
        units = abs(FITS["B"].residuals[0])
        ruler, ticks = departure_ruler(spread, FITS["B"], AMBER)
        departure_note = label(f"Study 1 in B  ·  {fmt(distance)} pp from the fitted line",
                               0, -2.06, 40, AMBER, bold=True)
        self.hide(residuals, duration=.24)
        self.play(Create(ruler), FadeIn(departure_note), run_time=.62)
        self.mark("eight-point-departure")

        self.at(2, 3)
        se_note = label(f"Each ruler step is one SE ({fmt(result.se, 1)} pp)",
                        0, -2.06, 40, INK, bold=True)
        self.hide(departure_note, duration=.22)
        self.show(ticks, se_note, duration=.28)
        self.mark("ruler-in-standard-error-units")
        self.at(2, 4)
        quotient = label(f"{fmt(distance)} pp ÷ {fmt(result.se, 1)} pp = {fmt(units, 1)} standard errors",
                         0, -2.06, 41, AMBER, bold=True)
        self.swap(se_note, quotient)
        self.mark("three-point-two-standard-errors")

        self.at(2, 5)
        fit = FITS["A"]
        a_distance = abs(plot_a.trials[0].value-fit.estimate.value)
        a_units = abs(fit.residuals[0])
        a_ruler, a_ticks = departure_ruler(plot_a, fit, RAW)
        a_points = label(f"A  ·  {fmt(a_distance)} pp from the fit", -3.30, -2.06, 38, RAW, bold=True)
        a_measure = label(f"A  ·  {fmt(a_distance)} pp ({fmt(a_units, 1)} SE)", -3.30, -2.06, 38, RAW, bold=True)
        b_measure = label(f"B  ·  {fmt(distance)} pp ({fmt(units, 1)} SE)", 3.30, -2.06, 38, AMBER, bold=True)
        self.hide(quotient, duration=.21)
        self.show(a_ruler, a_points, b_measure, duration=.39)
        self.at(2, 6)
        self.show(a_ticks, duration=.24)
        self.swap(a_points, a_measure)
        self.mark("A-and-B-standardized-departures")

        self.at(3)
        self.hide(ruler, ticks, a_ruler, a_ticks, a_measure, b_measure, duration=.28)
        squared = label("Square each distance in standard error units", 0, -2.06, 39, INK, bold=True)
        self.play(FadeIn(residuals), FadeIn(squared), run_time=.52)
        self.at(3, 1)
        q_words = label("Cochran’s Q is the sum of the squared distances", 0, -2.06, 40, INK, bold=True)
        self.swap(squared, q_words)
        self.mark("sum-of-squared-departures")

        a_total, b_total = (label(f"Q = {fmt(FITS[name].q, 1)}", x, -2.06, 48, color, bold=True)
                            for name, x, color in (("A", -3.30, RAW), ("B", 3.30, AMBER)))
        self.at(3, 2)
        self.swap(q_words, a_total)
        self.at(3, 3)
        self.show(b_total)
        self.mark("two-Q-totals")

        self.at(4)
        base, curve, areas, markers = q_reference()
        self.hide(*self.body(), duration=.25)
        self.show(base, duration=.28)
        self.draw(curve, duration=.90)
        self.mark("common-effect-reference-density")
        self.at(4, 1)
        assumptions = label("Independent normal estimates  ·  Known sampling variances",
                            0, -2.06, 37, MUTED, max_width=12.30)
        self.show(assumptions)
        self.mark("normal-model-assumptions-and-four-df")

        self.at(4, 4)
        a_note = tail_readout("A", .72, RAW, 1)
        self.add(areas["A"])
        self.show(markers["A"], a_note)
        self.mark("A-upper-tail-area")
        self.at(4, 5)
        b_note = tail_readout("B", 4.60, AMBER, 5)
        b_note.add(label("Tail too small to see", 4.60, -.33, 32, MUTED, max_width=3.54))
        self.add(areas["B"])
        self.show(markers["B"], b_note)
        self.mark("B-upper-tail-area")

        self.at(5)
        self.hide(*self.body(), duration=.30)
        self.show(*plots, a_total, b_total, duration=.42)
        self.mark("the-spread-that-needs-explaining")
