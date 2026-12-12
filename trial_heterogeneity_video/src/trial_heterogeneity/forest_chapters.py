"""Fitted references, standardized residuals, and the common-effect counterexample."""

from manim import Create, FadeIn, LaggedStart, ReplacementTransform, Transform, TransformFromCopy, VMobject, VGroup
import numpy as np

from trial_heterogeneity.model import (
    AXES, COLLECTIONS, FIXTURE, Z, chi_square_density, fit_common_effect,
    standardized_distance, vote_counts,
)
from trial_heterogeneity.style import (
    AMBER, BG, COMMON, EFFECT_CAPTION, INK, LEFT, MUTED, NULL, RAW, RIGHT,
    DifferenceAxis, ForestPlot, NarratedScene, bracket, diamond, dot, fmt, label,
    mortality_axis, panel, point, prompt, rule,
)


ROWS = (1.60, 1.075, .55, .025, -.50)
COMPACT_ROWS = (1.16, .685, .21, -.265, -.74)
FITS = {name: fit_common_effect(trials) for name, trials in COLLECTIONS.items()}


def full_collection():
    axis = mortality_axis(y=-.87, caption=EFFECT_CAPTION, left=-4.93, right=5.47)
    return ForestPlot(axis, COLLECTIONS["A"], ROWS, LEFT+.12)


def fitted_guide(plot, name, *, direct_label=False):
    axis = plot.axis
    mean = FITS[name].estimate.value
    items = [axis.guide(mean, plot.ys[0]+.22, color=COMMON, dash=.105)]
    if direct_label:
        items.append(label(f"Fitted common effect  {fmt(mean)} pp", -2.70, 2.11,
                           39, COMMON, bold=True, max_width=6.62))
    return VGroup(*items)


def zero_guide(plot, *, direct_label=False):
    axis = plot.axis
    items = [axis.guide(0, plot.ys[0]+.22)]
    if direct_label:
        items.append(label("No effect", axis.x(0), 2.11, 36, MUTED))
    return VGroup(*items)


def compact_collection(name, side):
    left, right, id_x = (-5.72, -.56, -6.22) if side == "left" else (.81, 5.97, .35)
    axis = DifferenceAxis(AXES["mortality"], (-20, -10, 0, 10), -.90,
                          left=left, right=right, tick_size=32)
    return ForestPlot(axis, COLLECTIONS[name], COMPACT_ROWS, id_x, radius=.070)


def panel_compare():
    plot_a = compact_collection("A", "left")
    plot_b = compact_collection("A", "right")
    guides = VGroup(fitted_guide(plot_a, "A"), zero_guide(plot_a),
                    fitted_guide(plot_b, "B"), zero_guide(plot_b))
    key = VGroup(
        label("Collection A", -3.66, 2.19, 44, INK, bold=True),
        label("Collection B", 3.66, 2.19, 44, INK, bold=True),
        label("0 = no effect", 0, 2.19, 33, MUTED, max_width=2.69),
        label(EFFECT_CAPTION, 0, -1.53, 34, INK),
        rule(0, -.97, 0, 1.82),
    )
    return plot_a, plot_b, guides, key


def vote_summary():
    a = vote_counts(COLLECTIONS["A"])
    se = COLLECTIONS["A"][0].se
    fitted = FITS["A"].estimate
    suffix = f"{a[0]} reject for benefit  ·  {a[1]} do not reject"
    return VGroup(
        label(f"Both sets   ·   {suffix}  ·  SE {fmt(se, 1)} pp per trial",
              0, -2.06, 38, INK, bold=True, max_width=12.30),
        label(f"Fit {fmt(fitted.value)} pp  ·  Fit SE {fmt(fitted.se, 2)} pp", -3.45, 1.67, 35, COMMON, max_width=5.64),
        label(f"Fit {fmt(fitted.value)} pp  ·  Fit SE {fmt(fitted.se, 2)} pp", 3.45, 1.67, 35, COMMON, max_width=5.64),
    )


def scaled_departures():
    spec = FIXTURE["unequal_se"]
    departure = spec["departure"]
    left, right = -3.42, 3.42
    items = [
        label(f"Same {fmt(departure)} pp departure from a fixed line", 0, 1.99,
              43, INK, bold=True, max_width=12.18),
        label("Distances measured in standard errors", 0, -1.76, 40, MUTED),
    ]
    for x, se in zip((left, right), spec["standard_errors"]):
        d = standardized_distance(departure, 0, se)
        ruler_start = x-2.0
        ruler_end = ruler_start+4.0
        items.extend([
            panel(x, .14, 5.98, 2.61),
            label(f"Departure {fmt(departure)} pp   ·   SE {fmt(se)} pp", x, 1.09, 42, INK, bold=True, max_width=5.48),
            rule(ruler_start, .48, ruler_end, .48, AMBER, 3.2),
            diamond(ruler_start, .48),
            dot(ruler_end, .48),
            label(f"{fmt(departure)} ÷ {fmt(se)} = {fmt(d)} SE", x, -.02, 48, INK),
            label(f"{fmt(d)}² = {fmt(d*d)}", x, -.72, 48, AMBER, bold=True),
        ])
    return VGroup(*items)


def square_panels():
    key = VGroup(
        label("Squared distances from the fitted estimate", 0, 2.06, 43, INK, bold=True),
        rule(0, -1.16, 0, 1.79),
    )
    triplets = []
    for name, x in (("A", -6.14), ("B", .48)):
        key.add(label(f"Collection {name}", x, 1.55, 42, MUTED, align="left", bold=True))
        row_items = []
        for i, (r, term) in enumerate(zip(FITS[name].residuals, FITS[name].terms), start=1):
            y = 1.02 - (i-1)*.47
            length = term * .116
            color = RAW if name == "A" else AMBER
            left = x+1.37
            shape = (rule(left, y, left+length, y, color, 9)
                     if length > 0 else dot(left, y, MUTED, .045))
            row_items.append(VGroup(
                label(str(i), x+.03, y, 36, MUTED, align="left"),
                shape,
                label(f"{fmt(abs(r), 1)}² = {fmt(term, 2)}", x+5.49, y, 37, INK,
                      align="right"),
            ))
        triplets.append(VGroup(*row_items))
    return key, *triplets


def q_reference():
    maximum = .20
    axis = DifferenceAxis(AXES["q"], (0, 4, 8, 12, 16, 20, 24, 28, 32), -.94,
                          left=-5.41, right=6.10, caption="Cochran’s Q", signed=False)
    df = FITS["A"].df
    top = axis.y+2.33

    def height(q):
        return axis.y + (top-axis.y)*chi_square_density(q, df)/maximum

    def boundary(low, high):
        return [point(axis.x(q), height(q)) for q in np.linspace(low, high, 251)]

    def tail_area(low, color):
        patch = VMobject(color=color, stroke_width=0, fill_color=color, fill_opacity=.29)
        patch.set_points_as_corners([point(axis.x(low), axis.y), *boundary(low, axis.high),
                                    point(axis.x(axis.high), axis.y), point(axis.x(low), axis.y)])
        return patch

    curve = VMobject(color=COMMON, stroke_width=4.4).set_points_as_corners(
        boundary(axis.low, axis.high))
    ys = VGroup(rule(axis.left, axis.y, axis.left, top, NULL),
                label("Density", axis.left, 1.66, 35, MUTED, align="left"))
    for value in (.10, .20):
        y = axis.y+(top-axis.y)*value/maximum
        ys.add(rule(axis.left-.075, y, axis.left+.075, y, NULL),
               label(f"{value:.2f}", axis.left-.11, y, 33, MUTED, align="right"))
    title = label(f"Common-effect model  ·  χ² with {df} degrees of freedom",
                  0, 2.08, 41, INK, bold=True, max_width=12.30)
    expected = VGroup(
        rule(axis.x(df), axis.y+.12, axis.x(df), 1.54, COMMON, 2.55, dash=.085),
        label(f"Expected Q = {df}", axis.x(df)+.36, 1.53, 33, COMMON, align="left"),
    )
    areas, marks = [], []
    for name, color in (("A", RAW), ("B", AMBER)):
        q = FITS[name].q
        x = axis.x(q)
        areas.append(tail_area(q, color))
        mark = dot(x, axis.y+.06, color, .080) if name == "A" else diamond(x, axis.y+.06, color)
        marks.append(VGroup(
            mark,
            rule(x, axis.y+.12, x, height(q), color, 3.15) if name == "A"
            else rule(x, axis.y+.14, x, axis.y+.37, color, 2.4),
        ))
    return VGroup(axis, ys, title), curve, expected, *areas, *marks


class TH07(NarratedScene):
    number = "07"

    def chapter(self):
        self.title("Five constructed trial results")
        plot = full_collection()
        zero = zero_guide(plot, direct_label=True)
        verdicts = VGroup(*(label("Reject" if est.rejects else "Do not reject", RIGHT-.03, y,
                                  36, MUTED, align="right")
                            for est, y in zip(plot.trials, plot.ys)))
        self.add(plot.axis, plot.ids, zero)
        self.play(LaggedStart(*(FadeIn(row) for row in plot.rows), lag_ratio=.2), run_time=1.28)
        self.at(1, 2)
        self.play(LaggedStart(*(FadeIn(item) for item in verdicts), lag_ratio=.18), run_time=1.07)
        self.mark("five-studies-and-votes")
        self.at(1, 4)
        ask = prompt("Do the true effects differ?")
        self.show(ask)
        self.mark("common-effect-question")

        self.at(2)
        self.hide(ask, verdicts)
        self.at(2, 2)
        guide = fitted_guide(plot, "A", direct_label=True)
        self.show(guide)
        self.mark("re-referenced-to-fitted-mean")
        self.at(2, 3)
        dashes = plot.residuals(FITS["A"].estimate.value)
        self.draw(dashes)
        self.mark("observed-residuals")

        self.at(3)
        axis, result = plot.axis, plot.trials[0]
        mean = FITS["A"].estimate.value
        length = abs(result.value-mean)
        words = label(f"Largest departure  {fmt(length)} pp", 0, -2.045, 41, AMBER, bold=True)
        self.show(words)
        self.at(3, 1)
        se = result.se
        ruler_x = 4.53
        half_width = (axis.x(se)-axis.x(0))/2
        ruler = VGroup(
            bracket(ruler_x-half_width, ruler_x+half_width, .74, COMMON),
            label(f"1 SE = {fmt(se, 1)} pp", ruler_x, .33, 36, COMMON, bold=True),
        )
        self.show(ruler)
        self.mark("SE-ruler-and-largest-residual")
        self.at(3, 2)
        half = label(f"CI half-width  {fmt(Z*se, 1)} pp  ≈  2 standard errors", 0, -2.045, 39, INK)
        self.swap(words, half)
        self.mark("interval-width-versus-SE")
        self.at(4)
        self.hide(ruler, half, dashes)
        self.at(4, 1)
        closing = prompt("How surprising is this spread?")
        self.show(closing)
        self.mark("spread-question")


class TH08(NarratedScene):
    number = "08"

    def chapter(self):
        self.title("Two constructed collections of five trials")
        plot_a, plot_b, guides, keys = panel_compare()
        opening = full_collection()
        single_guides = VGroup(fitted_guide(opening, "A", direct_label=True),
                               zero_guide(opening, direct_label=True))
        self.add(single_guides, opening.axis, opening.ids, opening.rows)
        self.mark("retained-collection-A")
        self.at(1, 0, offset=.34)
        self.hide(single_guides, opening.axis, duration=.21)
        self.play(ReplacementTransform(opening.rows, plot_a.rows),
                  ReplacementTransform(opening.ids, plot_a.ids),
                  FadeIn(plot_a.axis), run_time=.69)
        self.play(FadeIn(guides), FadeIn(keys), FadeIn(plot_b.axis), FadeIn(plot_b.ids),
                  TransformFromCopy(plot_a.rows, plot_b.rows), run_time=.84)
        self.remove(plot_a.axis, plot_a.ids, plot_a.rows, plot_b.axis, plot_b.ids, plot_b.rows)
        self.add(plot_a.group, plot_b.group)
        self.mark("duplicate-collection-A")
        self.at(1, 1)
        widely_spaced = compact_collection("B", "right")
        self.play(*(Transform(old, new) for old, new in zip(plot_b.rows, widely_spaced.rows)),
                  run_time=3.1)
        fixed = vote_summary()
        self.at(1, 3)
        self.show(fixed)
        self.mark("equal-votes-and-precision-different-dispersion")

        self.at(2, 0)
        question = prompt("Which spread is harder to reconcile with one effect?", y=-2.08, height=.54)
        self.swap(fixed[0], question)
        self.mark("compare-the-two-spreads")
        self.at(2, 1)
        residuals = VGroup(plot_a.residuals(FITS["A"].estimate.value),
                           widely_spaced.residuals(FITS["B"].estimate.value))
        r0 = abs(FITS["A"].residuals[0])
        r1 = abs(FITS["B"].residuals[0])
        standardized = label(f"Largest departures   ·   {fmt(r0, 1)} SE in A   ·   {fmt(r1, 1)} SE in B",
                             0, -2.06, 40, AMBER, bold=True)
        self.hide(question, duration=.26)
        self.play(Create(residuals), FadeIn(standardized), run_time=.36)
        self.mark("distance-in-standard-error-units")
        self.at(2, 2)
        comparison = scaled_departures()
        shown = (guides, keys, plot_a.group, plot_b.group, fixed[1], fixed[2],
                 residuals, standardized)
        self.hide(*shown, duration=.26)
        self.show(comparison, duration=.26)
        self.mark("same-distance-unequal-precision")

        self.at(3)
        square_key, a_terms, b_terms = square_panels()
        self.swap(comparison, square_key)
        self.play(LaggedStart(*(FadeIn(VGroup(a, b)) for a, b in zip(a_terms, b_terms)),
                              lag_ratio=.34), run_time=2.15)
        self.mark("squared-distances-by-study")
        self.at(3, 1)
        sum_line = label("Add the squared distances within each collection", 0, -1.43,
                         38, MUTED, bold=True)
        self.show(sum_line)
        self.at(3, 2)
        q_words = label("Cochran’s Q", 0, -2.04, 40, INK, bold=True)
        self.show(q_words)
        a_total, b_total = (label(f"Q = {fmt(FITS[name].q, 1)}", x, -2.04, 52, color, bold=True)
                            for name, x, color in (("A", -3.3, RAW), ("B", 3.3, AMBER)))
        self.at(3, 3)
        self.show(a_total)
        self.at(3, 4)
        self.show(b_total)
        self.mark("computed-Q-totals")

        self.at(4)
        base, curve, expected, tail_a, tail_b, mark_a, mark_b = q_reference()
        self.hide(*self.body(), duration=.28)
        self.show(base, duration=.32)
        self.draw(curve, duration=1.0)
        self.mark("chi-square-reference-curve")
        self.at(4, 1)
        assumptions = label("Independent normal estimates  ·  Known sampling variances",
                            0, -2.06, 37, MUTED, max_width=12.30)
        self.show(assumptions)
        self.at(4, 3)
        self.show(expected)
        self.mark("four-degrees-of-freedom")
        self.at(4, 4)
        a_note = VGroup(
            label(f"A  ·  Q = {fmt(FITS['A'].q, 1)}", .94, 1.10, 40, RAW, bold=True),
            label(f"{100*FITS['A'].tail:.1f}%", .94, .58, 46, INK, bold=True),
            label("at or above", .94, .14, 35, MUTED),
        )
        self.add(tail_a.set_z_index(-1))
        self.show(mark_a, a_note)
        self.mark("ordinary-upper-tail-area")
        self.at(4, 5)
        b_note = VGroup(
            label(f"B  ·  Q = {fmt(FITS['B'].q, 1)}", 4.58, 1.10, 40, AMBER, bold=True),
            label(f"{100*FITS['B'].tail:.5f}%", 4.58, .58, 46, INK, bold=True),
            label("at or above", 4.58, .14, 35, MUTED),
            label("Tail too small to see", 4.58, -.28, 32, MUTED, max_width=3.54),
        )
        self.add(tail_b.set_z_index(-1))
        self.show(mark_b, b_note)
        self.mark("extreme-upper-tail-area")

        self.at(5)
        self.hide(*self.body(), duration=.29)
        self.show(guides, keys, plot_a.group, plot_b.group, fixed, duration=.34)
        self.mark("paired-forest-plots-return")
        self.at(5, 2)
        conclusion = label("The common-effect model usually predicts much less spread than B",
                           0, -2.06, 40, AMBER, bold=True, max_width=12.35)
        self.swap(fixed[0], conclusion)
        self.mark("spread-relative-to-expected-error")
