"""Two matched vote counts and the amount of spread predicted by sampling."""

from manim import Create, FadeIn, FadeOut, RIGHT, ReplacementTransform, Transform, TransformFromCopy, VGroup, VMobject, linear
import numpy as np

from trial_heterogeneity.model import (
    AXES, COLLECTIONS, FIXTURE, Z, Estimate, chi_square_density, common_effect_replications,
    density_histogram, fit_common_effect, standardized_distance, vote_counts,
)
from trial_heterogeneity.style import (
    AMBER, BG, COMMON, EFFECT_CAPTION, INK, LEFT, MUTED, NULL, RAW,
    DifferenceAxis, ForestPlot, ForestRow, NarratedScene, bracket, diamond, dot, fmt, label,
    point, rule,
)


COMPACT_ROWS = (1.86, 1.27, .68, .09, -.50)
FITS = {name: fit_common_effect(trials) for name, trials in COLLECTIONS.items()}
RULER_FRACTION = .60


def interpolated_collection(fraction):
    return tuple(Estimate(a.value + fraction * (b.value - a.value), a.se)
                 for a, b in zip(COLLECTIONS["A"], COLLECTIONS["B"]))


def compact_collection(name, side):
    left, right, id_x = (-5.72, -.56, -6.22) if side == "left" else (.81, 5.97, .31)
    axis = DifferenceAxis(AXES["mortality"], (-20, -10, 0, 10), -.78,
                          left=left, right=right, tick_size=32)
    return ForestPlot(axis, COLLECTIONS[name], COMPACT_ROWS, id_x, radius=.070)


def panel_compare():
    plot_a = compact_collection("A", "left")
    plot_b = compact_collection("A", "right")
    guides = VGroup()
    for name, plot in (("A", plot_a), ("B", plot_b)):
        top = plot.ys[0] + .48
        guides.add(plot.axis.guide(FITS[name].estimate.value, top, color=COMMON, dash=.105),
                   plot.axis.guide(0, top))
    keys = VGroup(
        label("Collection A", -3.40, 3.43, 47, INK, bold=True),
        label("Collection B", 3.40, 3.43, 47, INK, bold=True),
        label("0 = no effect", 0, 2.84, 31, MUTED, max_width=2.24),
        label(EFFECT_CAPTION, 0, -1.43, 35, INK),
        rule(0, -.81, 0, 2.40),
    )
    return plot_a, plot_b, guides, keys


def vote_summary():
    benefit, no_rejection, _ = vote_counts(COLLECTIONS["A"])
    summary = label(
        f"{benefit} significant for benefit  ·  {no_rejection} nonsignificant  ·  same CI widths",
        0, -2.03, 37, INK, bold=True, max_width=12.36,
    )
    means = [label(f"Mean  {fmt(FITS[name].estimate.value)} pp", x, 2.85, 38, COMMON)
             for name, x in (("A", -3.40), ("B", 3.40))]
    return VGroup(summary, *means)


# Deposits, histogram, observations, and analytic reference all use this single scale.
Q_DENSITY_SCALE = 11
SIM_ROWS = (2.31, 1.88, 1.45, 1.02, .59)


def q_axis():
    return DifferenceAxis(AXES["q"], (0, 4, 8, 12, 16, 20, 24, 28, 32), -1.48,
                          left=-5.47, right=6.04, signed=False,
                          caption="Spread across five trials (Cochran’s Q)")


def histogram(axis, values):
    edges, density = density_histogram(values, axis.low, axis.high,
                                       FIXTURE["collection_simulation"]["bin_width"])
    bars = VGroup()
    for left, right, value in zip(edges, edges[1:], density):
        x0, x1 = axis.x(left), axis.x(right)
        top = axis.y + Q_DENSITY_SCALE * value
        bar = VMobject(stroke_color=BG, stroke_width=1, fill_color=MUTED, fill_opacity=.68)
        bar.set_points_as_corners([point(x0, axis.y), point(x0, top), point(x1, top),
                                   point(x1, axis.y), point(x0, axis.y)])
        bars.add(bar)
    return bars.set_z_index(-2)


def density_scale(axis):
    top = axis.y + .3 * Q_DENSITY_SCALE
    vertical = VGroup(rule(axis.left, axis.y, axis.left, top, NULL),
                      label("Density", LEFT+.03, top+.59, 32, MUTED, align="left", max_width=1.48))
    for value in (.10, .20, .30):
        y = axis.y + value * Q_DENSITY_SCALE
        vertical.add(rule(axis.left-.06, y, axis.left+.06, y, NULL),
                     label(f"{value:.1f}", axis.left-.12, y, 32, MUTED, align="right"))
    return vertical


def q_reference(axis):
    df = FITS["A"].df

    def boundary(low, high):
        return [point(axis.x(q), axis.y + Q_DENSITY_SCALE * chi_square_density(q, df))
                for q in np.linspace(low, high, 230)]

    curve = VMobject(color=COMMON, stroke_width=4.4)
    curve.set_points_as_corners(boundary(axis.low, axis.high))
    key = VGroup(rule(.83, 3.28, 1.31, 3.28, COMMON, 4.4),
                 label(f"Exact model  ·  χ² ({df} df)", 1.49, 3.28, 36, INK, align="left",
                       max_width=4.77))
    areas, markers = {}, {}
    for name, color in (("A", RAW), ("B", AMBER)):
        q = FITS[name].q
        x = axis.x(q)
        area = VMobject(stroke_width=0, fill_color=color, fill_opacity=.22)
        area.set_points_as_corners([point(x, axis.y), *boundary(q, axis.high),
                                   point(axis.x(axis.high), axis.y), point(x, axis.y)])
        areas[name] = area.set_z_index(-1)
        marker = dot(x, axis.y+.06, color, .078) if name == "A" else diamond(x, axis.y+.06, color)
        # Mark B's location even though its tail area is smaller than a pixel.
        height = max(.26, Q_DENSITY_SCALE * chi_square_density(q, df))
        markers[name] = VGroup(marker, rule(x, axis.y+.12, x, axis.y+height, color, 2.4))
    return curve, key, areas, markers


def tail_readout(name, x, color, decimals):
    fit = FITS[name]
    mark = dot(0, 0, color, .080) if name == "A" else diamond(0, 0, color)
    words = label(f"{name}  ·  Q = {fmt(fit.q, 1)}", 0, 0, 40, color, bold=True)
    header = VGroup(mark, words).arrange(RIGHT, buff=.15).move_to(point(x, 2.47))
    frequency = "About 1 in 2" if name == "A" else "About 4 in 100,000"
    return VGroup(header, label(frequency, x, 1.74, 45, INK, bold=True, max_width=4.55),
                  label(f"{100*fit.tail:.{decimals}f}%  ·  exact upper tail", x, 1.03,
                        34, MUTED, max_width=4.25))


class TH04(NarratedScene):
    number = "04"

    def chapter(self):
        plot_a, plot_b, guides, keys = panel_compare()
        votes, fit_a, fit_b = vote_summary()
        benefit, _, _ = vote_counts(plot_a.trials)
        upper_limit = plot_a.trials[2].interval[1]
        limit_note = label(f"{benefit} of {len(plot_a.trials)} significant for benefit"
                           f"   ·   Trial 3 upper 95% limit  {fmt(upper_limit, 1)} pp",
                           0, -2.03, 37, INK, bold=True, max_width=12.36)
        # At this scale the third interval ends only two pixels from the zero line.
        caps = VGroup(*(plot.rows[2].interval[2].copy().set_color(AMBER)
                        for plot in (plot_a, plot_b)))
        self.add(guides, keys, plot_a.group, plot_b.group, fit_a, fit_b, caps, limit_note)
        self.mark("two-matched-five-trial-collections")
        self.at(1, 1)
        self.hide(caps, limit_note, duration=.19)
        self.show(votes, duration=.32)
        self.mark("matched-counts-and-precision")
        self.at(1, 3)
        midpoint = interpolated_collection(RULER_FRACTION)
        self.move_forest(plot_b, midpoint, 2.2)
        self.mark("B-at-sixty-percent-of-the-displacement")
        self.ruler(plot_b, midpoint[0], votes)
        self.move_forest(plot_b, COLLECTIONS["B"], 1.55)
        final_b = compact_collection("B", "right")
        end_value = label(f"{fmt(COLLECTIONS['B'][0].value)} pp", plot_b.rows[0].get_x(),
                          COMPACT_ROWS[0]+.37, 35, AMBER, bold=True)
        fit = FITS["B"]
        final_gap = abs(COLLECTIONS["B"][0].value - fit.estimate.value)
        units = abs(fit.residuals[0])
        final_distance = label(
            f"Final gap   {fmt(final_gap)} pp = {fmt(units, 1)} SE"
            f"    ·    {fmt(units, 1)}² = {fmt(fit.terms[0], 2)}",
            0, -2.06, 42, AMBER, bold=True, max_width=12.16,
        )
        self.show(end_value, final_distance, duration=.25)
        self.mark("B-finished-at-minus-thirteen-before-measuring-dispersion")
        self.at(2, 5)
        self.hide(end_value, final_distance, duration=.18)
        departures = VGroup(plot_a.residuals(FITS["A"].estimate.value),
                            final_b.residuals(FITS["B"].estimate.value))
        self.draw(departures, duration=.5)
        definition = label("Q adds the squared distances in standard-error units",
                           0, -1.44, 38, INK, max_width=12.14)
        self.swap(keys[3], definition, duration=.28)
        a_total = label(f"A   Q = {fmt(FITS['A'].q, 1)}", LEFT+.06, -2.06,
                        38, RAW, align="left", bold=True, max_width=2.45)
        terms = [label(fmt(term, 0 if term == 0 else 2), 0, 0, 38, AMBER)
                 for term in FITS["B"].terms]
        symbols = [label("B   Q =", 0, 0, 38, AMBER, bold=True)]
        for index, term in enumerate(terms):
            if index:
                symbols.append(label("+", 0, 0, 35, MUTED))
            symbols.append(term)
        symbols.append(label(f"= {fmt(FITS['B'].q, 1)}", 0, 0, 38, AMBER, bold=True))
        equation = VGroup(*symbols).arrange(RIGHT, buff=.13)
        if equation.width > 9.36:
            equation.scale_to_fit_width(9.36)
        equation.move_to(point(6.28-equation.width/2, -2.06))
        deposits = [dot(term.get_x(), term.get_y(), AMBER, .06) for term in terms]
        self.play(*(TransformFromCopy(row.estimate_dot, mark)
                    for row, mark in zip(plot_b.rows, deposits)), run_time=.46)
        self.remove(*deposits)
        self.show(a_total, equation, duration=.29)
        self.mark("five-standardized-distances-and-observed-spread")

        self.at(3)
        axis, values = self.simulate(plot_a)
        self.build_reference(axis, values)

    def move_forest(self, plot, trials, duration):
        targets = [ForestRow(plot.axis, trial, y, radius=.070) for trial, y in zip(trials, plot.ys)]
        self.play(*(Transform(old, new) for old, new in zip(plot.rows, targets)),
                  rate_func=linear, run_time=duration)

    def ruler(self, plot, trial, votes):
        axis = plot.axis
        row = plot.rows[0]
        mean = FITS["B"].estimate.value
        gap = mean - trial.value
        units = abs(standardized_distance(trial.value, mean, trial.se))
        x0, x1 = axis.x(trial.value), axis.x(mean)
        row_y, ruler_y = COMPACT_ROWS[0], COMPACT_ROWS[0]+.26
        gap_text = label(f"Trial 1 in B    {fmt(trial.value)} pp"
                         f"       Fitted mean    {fmt(mean)} pp       Distance    {fmt(gap)} pp",
                         0, -2.05, 40, INK, max_width=12.25)
        end_to_end = bracket(x0, x1, ruler_y, AMBER, height=.066)
        self.at(2)
        self.hide(votes, duration=.16)
        self.play(FadeIn(gap_text), row.animate.set_color(AMBER), Create(end_to_end), run_time=.34)
        self.mark("six-percentage-points-from-the-fitted-mean")

        self.at(2, 1)
        self.hide(end_to_end, gap_text, duration=.19)
        ci_half = bracket(x0, axis.x(trial.interval[1]), row_y, AMBER, height=.078)
        calibrated = bracket(x0, axis.x(trial.interval[1]), ruler_y, AMBER, height=.066)
        half_text = label(f"Half the 95% interval = {Z:.2f} standard errors",
                          0, -2.05, 41, INK, max_width=12.20)
        self.play(TransformFromCopy(ci_half, calibrated), FadeIn(half_text), run_time=.55)
        self.mark("calibration-from-the-outer-trials-own-95-percent-interval")
        self.at(2, 2)
        unit_end = axis.x(trial.value + trial.se)
        unit = bracket(x0, unit_end, ruler_y, AMBER, height=.066)
        unit_label = label("1 SE", x0-.18, ruler_y, 31, AMBER, bold=True, align="right")
        se_text = label(f"1 standard error = {fmt(trial.se, 1)} percentage points",
                        0, -2.05, 41, INK, max_width=12.20)
        self.hide(half_text, duration=.17)
        self.play(Transform(calibrated, unit), FadeIn(unit_label), FadeIn(se_text), run_time=.52)
        self.mark("one-interval-derived-standard-error")

        self.at(2, 3)
        ruler = bracket(x0, x1, ruler_y, AMBER, height=.067)
        for tick in range(1, int(units)+1):
            x = axis.x(trial.value + tick*trial.se)
            ruler.add(rule(x, ruler_y-.067, x, ruler_y+.067, AMBER, 3.1))
        scaled_label = label(f"{fmt(units, 1)} SE", x0-.18, ruler_y, 31, AMBER,
                             bold=True, align="right", max_width=1.50)
        scaled_text = label(f"{fmt(gap)} pp  ÷  {fmt(trial.se, 1)} pp  =  {fmt(units, 1)} standard errors",
                            0, -2.05, 41, INK, max_width=12.20)
        self.hide(unit_label, se_text, duration=.17)
        self.play(Transform(calibrated, ruler), FadeIn(scaled_label), FadeIn(scaled_text), run_time=.58)
        self.mark("two-full-units-and-four-tenths-on-the-same-forest")
        self.at(2, 4)
        self.hide(calibrated, scaled_label, scaled_text, duration=.20)

    def simulate(self, previous_plot):
        draws = common_effect_replications()
        fits = [fit_common_effect(trials) for trials in draws]
        spec = FIXTURE["collection_simulation"]
        axis = q_axis()
        rd = DifferenceAxis(AXES["mortality"], (-20, -10, 0, 10), .30,
                            left=-5.55, right=.10, tick_size=30)
        geometry = ForestPlot(rd, draws[0], SIM_ROWS, -6.12, radius=.070)
        true_line = rd.guide(spec["truth"], 2.54, color=COMMON, dash=.10)
        model_key = VGroup(rule(.70, 2.33, 1.15, 2.33, COMMON, dash=.10),
                           label(f"Common effect  {fmt(spec['truth'])} pp", 1.33, 2.33, 38,
                                 COMMON, align="left", max_width=4.84),
                           label(f"Trial standard error  {fmt(draws[0][0].se, 1)} pp",
                                 .70, 1.53, 35, INK, align="left", max_width=5.54))
        context = label("Normal estimates  ·  95% CIs", .70, 3.30,
                        32, MUTED, align="left", max_width=5.55)
        effect = label("Mortality risk difference (percentage points)", -2.75, -.37,
                       30, MUTED, max_width=6.16)
        set_number = label("Simulated collection 1", LEFT+.10, 3.30, 45, INK,
                           bold=True, align="left", max_width=6.2)
        self.remove(previous_plot.group)
        self.add(previous_plot.axis, previous_plot.ids, previous_plot.rows)
        previous = [obj for obj in self.mobjects if obj is not previous_plot.axis]
        self.hide(*previous, duration=.26)
        self.play(ReplacementTransform(previous_plot.axis, rd),
                  *(FadeIn(obj) for obj in (true_line, model_key, set_number, effect, axis)),
                  run_time=.42)
        self.at(3, 2)
        self.show(geometry.ids, geometry.rows, context, duration=.48)
        self.mark("first-simulated-five-trial-forest-with-intervals")

        def refit(fit):
            x = rd.x(fit.estimate.value)
            return VGroup(rule(x, rd.y, x, 2.54, RAW, 2.7).set_z_index(-1),
                          rule(.70, .78, 1.15, .78, RAW, 2.7),
                          label(f"Fitted mean  {fmt(fit.estimate.value, 1)} pp", 1.33, .78,
                                38, RAW, align="left", max_width=4.9))

        def collect(fit):
            value = label(f"Q = {fmt(fit.q, 2)}", .72, -.37, 43, AMBER, bold=True, align="left")
            self.show(value, duration=.2)
            mark = dot(value.get_right()[0]+.22, value.get_y(), AMBER, .070)
            self.add(mark)
            self.play(mark.animate.move_to(point(axis.x(fit.q), axis.y+.10)), run_time=.57)
            return value

        self.at(3, 3)
        fit_line = refit(fits[0])
        self.show(fit_line, duration=.35)
        value = collect(fits[0])
        self.mark("one-collection-one-refit-one-dispersion-value")
        self.at(3, 4)
        for i in (1, 2):
            new_number = label(f"Simulated collection {i+1}", LEFT+.10, 3.30, 45, INK,
                               bold=True, align="left", max_width=6.2)
            self.hide(fit_line, value, duration=.19)
            new_rows = VGroup(*(ForestRow(rd, trial, y, radius=.070)
                                for trial, y in zip(draws[i], SIM_ROWS)))
            self.remove(set_number)
            self.add(new_number)
            set_number = new_number
            self.play(Transform(geometry.rows, new_rows), run_time=.53)
            fit_line = refit(fits[i])
            self.show(fit_line, duration=.28)
            value = collect(fits[i])
            self.mark(f"simulated-collection-{i+1}-and-its-refitted-mean")
        return axis, [fit.q for fit in fits]

    def build_reference(self, axis, values):
        self.at(4)
        self.hide(*(obj for obj in self.mobjects if obj is not axis), duration=.27)
        vertical = density_scale(axis)
        counter = label("32 simulated sets", LEFT+.10, 3.28, 40, INK, align="left", bold=True)
        bars = histogram(axis, values[:32])
        self.show(vertical, bars, counter, duration=.36)
        for size in (128, 512, len(values)):
            updated = label(f"{size:,} simulated sets", LEFT+.10, 3.28,
                            40, INK, align="left", bold=True)
            self.remove(counter)
            self.add(updated)
            counter = updated
            self.play(Transform(bars, histogram(axis, values[:size])), run_time=.54)
        self.mark("two-thousand-independently-simulated-five-trial-collections")
        self.at(4, 1)
        curve, key, areas, markers = q_reference(axis)
        self.play(Create(curve), FadeIn(key), run_time=.64)
        self.mark("exact-four-df-model-overlay-on-the-same-zero-to-thirty-two-scale")
        self.at(4, 2)
        self.add(areas["A"])
        self.show(markers["A"], tail_readout("A", -2.32, RAW, 1), duration=.44)
        self.mark("A-exact-model-probability-of-at-least-this-much-spread")
        self.at(4, 3)
        self.add(areas["B"])
        self.show(markers["B"], tail_readout("B", 3.69, AMBER, 5), duration=.44)
        small = label("Tail too small to see at this scale", axis.x(FITS["B"].q), -.81,
                      32, MUTED, max_width=4.66)
        self.show(small, duration=.24)
        self.mark("B-exact-model-probability-of-at-least-this-much-spread")
