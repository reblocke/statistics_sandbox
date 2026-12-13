"""The fitted common effect and the two-collection dispersion comparison."""

from manim import Create, FadeIn, LaggedStart, RIGHT, Transform, TransformFromCopy, VGroup, VMobject
import numpy as np

from trial_heterogeneity.model import (
    AXES, COLLECTIONS, FIXTURE, Estimate, chi_square_density, common_effect_replications,
    density_histogram, fit_common_effect, standardized_distance, vote_counts,
)
from trial_heterogeneity.style import (
    AMBER, BG, COMMON, EFFECT_CAPTION, INK, LEFT, MUTED, NULL, RAW, RIGHT as SAFE_RIGHT,
    DifferenceAxis, ForestPlot, ForestRow, NarratedScene, bracket, diamond, dot, fmt, label,
    point, prompt, rule,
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


# The same horizontal Q scale carries the two individual deposits, the histogram and the curve.
Q_DENSITY_SCALE = 9.5
SIM_ROWS = (1.29, .96, .63, .30, -.03)


def q_axis():
    return DifferenceAxis(AXES["q"], (0, 4, 8, 12, 16, 20, 24, 28, 32), -1.48,
                          left=-5.47, right=6.04, signed=False,
                          caption="Cochran’s Q for one five-trial collection")


def histogram(axis, values):
    edges, density = density_histogram(values, axis.low, axis.high, FIXTURE["collection_simulation"]["bin_width"])
    bars = VGroup()
    for left, right, value in zip(edges, edges[1:], density):
        x0, x1 = axis.x(left), axis.x(right)
        top = axis.y + Q_DENSITY_SCALE * value
        bar = VMobject(stroke_color=BG, stroke_width=1.0, fill_color=MUTED, fill_opacity=.68)
        bar.set_points_as_corners([point(x0, axis.y), point(x0, top), point(x1, top),
                                   point(x1, axis.y), point(x0, axis.y)])
        bars.add(bar)
    return bars.set_z_index(-2)


def density_scale(axis):
    vertical = VGroup(rule(axis.left, axis.y, axis.left, axis.y + .30 * Q_DENSITY_SCALE, NULL),
                      label("Density", axis.left+.07, 1.61, 33, MUTED, align="left"))
    for value in (.10, .20, .30):
        y = axis.y + value * Q_DENSITY_SCALE
        vertical.add(rule(axis.left-.06, y, axis.left+.06, y, NULL),
                     label(f"{value:.2f}", axis.left-.10, y, 32, MUTED, align="right"))
    return vertical


def q_reference(axis):
    df = FITS["A"].df

    def boundary(low, high):
        return [point(axis.x(q), axis.y + Q_DENSITY_SCALE * chi_square_density(q, df))
                for q in np.linspace(low, high, 230)]

    curve = VMobject(color=COMMON, stroke_width=4.4)
    curve.set_points_as_corners(boundary(axis.low, axis.high))
    key = VGroup(rule(1.26, 2.18, 1.68, 2.18, COMMON, 4.4),
                 label(f"Exact model  ·  χ² ({df} df)", 1.83, 2.18, 36, INK,
                       align="left", max_width=4.45))
    areas, markers = {}, {}
    for name, color in (("A", RAW), ("B", AMBER)):
        q = FITS[name].q
        x = axis.x(q)
        area = VMobject(stroke_width=0, fill_color=color, fill_opacity=.20)
        area.set_points_as_corners([point(x, axis.y), *boundary(q, axis.high),
                                   point(axis.x(axis.high), axis.y), point(x, axis.y)])
        areas[name] = area.set_z_index(-1)
        marker = dot(x, axis.y+.055, color, .078) if name == "A" else diamond(x, axis.y+.06, color)
        # The B tick identifies the observed location. Its length does not depict the tail area.
        height = max(.27, Q_DENSITY_SCALE * chi_square_density(q, df))
        markers[name] = VGroup(marker, rule(x, axis.y+.12, x, axis.y+height, color, 2.4))
    return curve, key, areas, markers


def simulated_set(axis, trials, fit):
    dots = VGroup(*(dot(axis.x(trial.value), y, RAW, .078).set_z_index(1)
                    for trial, y in zip(trials, SIM_ROWS)))
    mean_x = axis.x(fit.estimate.value)
    fitted = VGroup(rule(mean_x, axis.y, mean_x, 1.45, INK, 2.6),
                    rule(LEFT+.12, -.97, LEFT+.56, -.97, INK, 2.6),
                    label(f"Fitted mean  {fmt(fit.estimate.value, 2)} pp", LEFT+.69, -.97,
                          35, INK, align="left"))
    departures = VGroup(*(rule(mean_x, y, axis.x(trial.value), y, AMBER, 4.1)
                          for trial, y in zip(trials, SIM_ROWS)))
    terms, total = VGroup(), VGroup()
    origin, unit, cursor = .72, .82, .72
    for term, y in zip(fit.terms, SIM_ROWS):
        length = term * unit
        terms.add(rule(origin, y, origin+length, y, AMBER, 8.0))
        total.add(rule(cursor, -.57, cursor+length, -.57, AMBER, 8.0))
        cursor += length
    value = label(f"Q = {fmt(fit.q, 2)}", origin, -.99, 39, AMBER, bold=True, align="left")
    return dots, fitted, departures, terms, total, value


def tail_readout(name, x, color, decimals):
    fit = FITS[name]
    mark = dot(0, 0, color, .080) if name == "A" else diamond(0, 0, color)
    words = label(f"{name}  ·  Q = {fmt(fit.q, 1)}", 0, 0, 40, color, bold=True)
    header = VGroup(mark, words).arrange(RIGHT, buff=.15).move_to(point(x, 1.31))
    return VGroup(
        header,
        label(f"{100*fit.tail:.{decimals}f}%", x, .68, 46, INK, bold=True),
        label("Exact model probability", x, .13, 33, MUTED, max_width=3.78),
        label("at or above this Q", x, -.42, 33, MUTED, max_width=3.78),
    )


class TH04(NarratedScene):
    number = "04"

    def chapter(self):
        self.title("Hypothetical sepsis trials")
        plot_a, plot_b, guides, keys = panel_compare()
        votes, fit_a, fit_b = vote_summary()
        plots = (guides, keys, plot_a.group, plot_b.group, fit_a, fit_b)
        self.add(*plots, votes)
        self.mark("two-matched-collections-and-their-invariants")

        self.at(1, 1)
        spread = compact_collection("B", "right")
        self.play(*(Transform(old, new) for old, new in zip(plot_b.rows, spread.rows)), run_time=2.9)
        self.mark("spread-with-unchanged-votes-mean-and-precision")
        self.at(1, 4)
        question = prompt("How unusual is the extra spread in B?", y=-2.08, height=.54)
        self.swap(votes, question)
        self.mark("predict-dispersion")

        self.at(2)
        self.hide(*self.body(), duration=.27)
        self.fixed_reference_example()

        self.at(3)
        self.hide(*self.body(), duration=.28)
        self.show(*plots, duration=.37)
        departures = VGroup(plot_a.residuals(FITS["A"].estimate.value),
                            spread.residuals(FITS["B"].estimate.value))
        self.draw(departures, duration=.66)
        self.mark("each-estimate-compared-with-its-collection-fit")
        self.at(3, 1)
        unit = label("Departure from fitted mean ÷ trial standard error", 0, -2.06,
                     40, INK, bold=True, max_width=12.18)
        self.show(unit)
        self.at(3, 2)
        squared = label("Q = sum of squared distances in standard errors", 0, -2.06, 41, INK,
                        bold=True, max_width=12.18)
        self.swap(unit, squared)
        self.at(3, 3)
        totals = VGroup(*(label(f"Q = {fmt(FITS[name].q, 1)}", x, -2.06, 48, color, bold=True)
                          for name, x, color in (("A", -3.30, RAW), ("B", 3.30, AMBER))))
        self.swap(squared, totals)
        self.mark("two-observed-Q-values")

        self.at(4)
        self.hide(departures, duration=.28)
        self.at(4, 1)
        self.hide(*self.body(), duration=.28)
        axis, results = self.two_slow_replications()
        self.build_reference(axis, results)

        self.at(5, 4)
        self.hide(*self.body(), duration=.29)
        self.show(*plots, totals, duration=.42)
        self.mark("observed-spread-compared-with-model")

    def fixed_reference_example(self):
        spec = FIXTURE["unequal_se"]
        departure = spec["departure"]
        trial_axis = DifferenceAxis((-6, 14), (-4, 0, 4, 8, 12), -.94, left=-3.92, right=3.44,
                                    caption="Difference from fixed reference (percentage points)")
        reference = trial_axis.guide(0, 1.37, color=COMMON)
        heading = label("Separate example  ·  equal departures", 0, 2.12, 43,
                        INK, bold=True, max_width=12.1)
        ref_label = label("Fixed reference", trial_axis.x(0), 1.59, 32, COMMON)
        rows, rulers, answers = VGroup(), VGroup(), VGroup()
        for se, y in zip(spec["standard_errors"], (.86, -.20)):
            trial = Estimate(departure, se)
            rows.add(label(f"SE {fmt(se)} pp", LEFT+.10, y, 42, INK, align="left"),
                     ForestRow(trial_axis, trial, y))
            units = int(standardized_distance(trial.value, 0, se))
            ruler_y = y+.27
            ruler = bracket(trial_axis.x(0), trial_axis.x(departure), ruler_y, AMBER, height=.071)
            for tick in range(1, units):
                x = trial_axis.x(tick*se)
                ruler.add(rule(x, ruler_y-.071, x, ruler_y+.071, AMBER, 3.1))
            rulers.add(ruler)
            answers.add(label(f"{units} SE" if units == 1 else f"{units} SEs",
                              3.84, y, 42, AMBER, bold=True, align="left"))
        self.show(heading, trial_axis, reference, ref_label, rows, duration=.48)
        self.at(2, 1)
        question = prompt("Which four-point departure is more surprising?", y=-2.07, height=.55)
        self.show(question, duration=.30)
        self.mark("predict-the-effect-of-unequal-precision")
        self.at(2, 2)
        self.hide(question, duration=.20)
        self.play(Create(rulers[0]), FadeIn(answers[0]), run_time=.58)
        self.at(2, 3)
        self.play(Create(rulers[1]), FadeIn(answers[1]), run_time=.46)
        self.mark("four-standard-errors-versus-one")

    def two_slow_replications(self):
        collections = common_effect_replications()
        fits = [fit_common_effect(trials) for trials in collections]
        spec = FIXTURE["collection_simulation"]
        axis = q_axis()
        rd = DifferenceAxis(AXES["mortality"], (-20, -10, 0, 10), -.34, left=-5.96, right=-.40,
                            tick_size=30)
        truth = rd.guide(spec["truth"], 1.44, color=COMMON, dash=.075)
        true_key = label(f"True effect  {fmt(spec['truth'])} pp", -1.58, 2.19,
                         35, COMMON, align="left", bold=True, max_width=4.05)
        trial_key = label("Trial estimates (percentage points)", LEFT+.09, 1.65,
                          32, MUTED, align="left", max_width=5.78)
        se_key = label(f"Trial SE  {fmt(collections[0][0].se, 1)} pp", SAFE_RIGHT-.04, 2.19,
                       35, INK, align="right")
        counters = [label(f"Simulated set {i}", LEFT+.05, 2.19, 42, INK, align="left", bold=True)
                    for i in (1, 2)]
        terms_key = label("Squared distances in SE units", .72, 1.65,
                          33, MUTED, align="left", max_width=5.47)
        bar_origin = rule(.72, -.13, .72, 1.39, NULL, 2.0)
        self.show(axis, rd, truth, true_key, trial_key, counters[0], duration=.36)
        first = simulated_set(rd, collections[0], fits[0])
        second = simulated_set(rd, collections[1], fits[1])
        dots1, mean1, departures1, terms1, stacked1, value1 = first
        dots2, mean2, departures2, terms2, stacked2, value2 = second
        self.play(LaggedStart(*(FadeIn(mark) for mark in dots1), lag_ratio=.30), run_time=1.02)
        self.mark("five-independent-estimates-with-common-truth")
        self.at(4, 2)
        self.show(se_key)
        self.at(4, 3)
        self.show(mean1, duration=.38)
        self.draw(departures1, duration=.69)
        self.show(terms_key, bar_origin, duration=.30)
        self.play(TransformFromCopy(departures1, terms1), run_time=.66)
        self.mark("set-one-fitted-mean-and-five-contributions")
        self.at(4, 4)
        self.play(TransformFromCopy(terms1, stacked1), FadeIn(value1), run_time=.77)
        self.at(4, 4, offset=2.0)
        self.deposit(axis, fits[0].q, value1)
        self.mark("one-Q-deposit-from-first-five-trial-set")

        self.at(4, 5)
        self.hide(terms1, stacked1, value1, departures1, duration=.21)
        self.play(Transform(dots1, dots2), Transform(counters[0], counters[1]), run_time=.75)
        self.play(Transform(mean1, mean2), run_time=.65)
        self.draw(departures2, duration=.48)
        self.play(TransformFromCopy(departures2, terms2), run_time=.53)
        self.mark("new-estimates-new-fit-same-common-truth")
        self.at(4, 6)
        self.play(TransformFromCopy(terms2, stacked2), FadeIn(value2), run_time=.54)
        self.deposit(axis, fits[1].q, value2)
        self.mark("second-five-trial-set-deposits-one-more-Q")
        return axis, [fit.q for fit in fits]

    def deposit(self, axis, q, readout):
        x, y = readout.get_right()[0] + .20, readout.get_y()
        tick = rule(x, y-.12, x, y+.12, AMBER, 5.0)
        self.show(tick, duration=.18)
        self.play(tick.animate.move_to(point(axis.x(q), axis.y+.15)), run_time=.73)

    def build_reference(self, axis, results):
        self.at(5)
        self.hide(*(obj for obj in self.body() if obj is not axis), duration=.28)
        vertical = density_scale(axis)
        counter = label("32 simulated collections", LEFT+.06, 2.18, 37, INK, align="left", bold=True)
        bars = histogram(axis, results[:32])
        self.show(vertical, bars, counter, duration=.45)
        for size in (128, 512, len(results)):
            new_counter = label(f"{size:,} simulated collections", LEFT+.06, 2.18,
                                37, INK, align="left", bold=True)
            self.play(Transform(bars, histogram(axis, results[:size])),
                      Transform(counter, new_counter), run_time=.65)
        self.mark("density-of-two-thousand-five-trial-Q-values")
        self.at(5, 1)
        curve, key, areas, markers = q_reference(axis)
        histogram_key = label(f"Histogram  ·  {len(results):,} sets", LEFT+.06, 2.18,
                              37, INK, align="left", bold=True)
        self.play(Transform(counter, histogram_key), Create(curve), run_time=.75)
        self.show(key, duration=.29)
        self.mark("exact-reference-overlay-after-simulation")
        self.at(5, 2)
        result_a = tail_readout("A", .15, RAW, 1)
        self.add(areas["A"])
        self.show(markers["A"], result_a, duration=.45)
        self.mark("model-frequency-for-collection-A")
        self.at(5, 3)
        result_b = tail_readout("B", 4.25, AMBER, 5)
        result_b.add(label("Tail too small to see", 4.25, -.96, 31, MUTED, max_width=3.60))
        self.add(areas["B"])
        self.show(markers["B"], result_b, duration=.45)
        self.mark("model-frequency-for-collection-B")
