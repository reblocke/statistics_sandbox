"""Show the full randomization distribution, including every equally likely draw."""

from math import sqrt

from manim import Circle, Create, FadeIn, FadeOut, PI, Square, TransformFromCopy, VGroup

from covariate_adjustment.statistics import average_effect, enumerate_assignments, trial, variance
from covariate_adjustment.style import (
    ADJUSTED, BG, BORDER, CONTROL, INK, LEFT_EDGE, MUTED, RAW, RIGHT_EDGE, TREATMENT, TRUTH,
    DifferenceAxis, NarratedScene, fmt, label, line, p,
)


def raw_point(x, y):
    return Circle(radius=0.115, stroke_width=3.2, color=RAW).set_fill(BG, 1).move_to(p(x, y))


def adjusted_point(x, y):
    return (Square(side_length=0.127, stroke_width=1.0, color=ADJUSTED, fill_opacity=1)
            .rotate(PI / 4).move_to(p(x, y)))


class AssignmentEstimates:
    """One stable lane for each draw, with estimates on a common g/dL scale."""

    def __init__(self, allocations, truth):
        self.truth = truth
        self.rows = {"".join(row.treated): row for row in allocations}
        self.ys = dict(zip(("AD", "BC", "AB", "CD", "AC", "BD"),
                           (1.83, 1.45, 0.96, 0.58, 0.09, -0.29), strict=True))
        self.axis = DifferenceAxis(-0.35, 2.35, (0, 0.5, 1, 1.5, 2), -1.46, left=-4.58, right=5.96)
        x = self.axis.x
        self.names = {key: label(key, LEFT_EDGE + 0.21, y, 27, INK, bold=True, align="left")
                      for key, y in self.ys.items()}
        self.guides = VGroup(
            self.axis, label("Treated pair", LEFT_EDGE, 2.28, 26, MUTED, align="left"),
            label("Estimated transfusion effect (g/dL)", x(truth), -2.17, 26, MUTED),
            *(line(self.axis.left, y, self.axis.right, y, BORDER, 1.7) for y in self.ys.values()),
            *self.names.values(),
        )
        self.raw = {k: raw_point(x(self.rows[k].u), y) for k, y in self.ys.items()}
        self.adjusted = {k: adjusted_point(x(self.rows[k].v), y) for k, y in self.ys.items()}
        self.paths = [line(x(self.rows[k].u), y, x(self.rows[k].v), y, ADJUSTED, 2.7)
                      for k, y in self.ys.items() if self.rows[k].v != self.rows[k].u]
        self.reference = VGroup(line(x(truth), -1.35, x(truth), 2.05, TRUTH, 2.5, dashed=True),
                                label(f"True effect and mean   {fmt(truth, 2, signed=True)}", x(truth),
                                      2.29, 27, TRUTH, bold=True))
        self.raw_key = VGroup(raw_point(-6.15, 2.81),
                              label("Unadjusted", -5.9, 2.81, 29, RAW, align="left"))
        self.adjusted_key = VGroup(adjusted_point(-2.08, 2.81),
                                   label("Adjusted", -1.84, 2.81, 29, ADJUSTED, align="left"))

    def standard_error(self, values, title, y, color):
        se = sqrt(variance(values))
        low, high = self.axis.x(float(self.truth) - se), self.axis.x(float(self.truth) + se)
        return VGroup(
            label(title, LEFT_EDGE, y, 27, color, align="left", bold=True),
            line(low, y, high, y, color, 3.9),
            *(line(x, y - 0.074, x, y + 0.074, color, 3.9) for x in (low, high)),
            label(f"{fmt(se, 2)} g/dL", RIGHT_EDGE, y, 28, color, align="right", bold=True),
        )


class PredictableError(NarratedScene):
    number = "03"

    def chapter(self):
        people = trial()
        truth = average_effect(people)
        allocations = enumerate_assignments(people)
        draw = next(row for row in allocations if row.treated == ("A", "D"))
        x_columns = (-2.27, 0.37, 3.01, 5.65)
        title = label(self.timeline["title"], LEFT_EDGE, 3.53, 34, INK, align="left", bold=True)
        table = VGroup(
            label("Follow-up hemoglobin (g/dL)", LEFT_EDGE, 2.63, 31, MUTED, align="left"),
            label("Patient", LEFT_EDGE, 1.70, 30, MUTED, align="left"),
            label("Usual care", LEFT_EDGE, 0.66, 33, CONTROL, align="left"),
            label("Transfusion", LEFT_EDGE, -0.17, 33, TREATMENT, align="left"),
            line(LEFT_EDGE, 1.23, RIGHT_EDGE, 1.23),
            *(label(person.id, x, 1.70, 35, INK, bold=True) for person, x in zip(people, x_columns)),
        )
        observed, hidden = [], []
        for person, x in zip(people, x_columns):
            usual = label(fmt(person.y0), x, 0.66, 39, CONTROL)
            treated = label(fmt(person.y1), x, -0.17, 39, TREATMENT)
            if person.id in draw.treated:
                observed.append(treated)
                hidden.append(usual)
            else:
                observed.append(usual)
                hidden.append(treated)
        effect = label(f"Transfusion effect in each patient   {fmt(truth, 2, signed=True)} g/dL",
                       LEFT_EDGE, -1.40, 33, TRUTH, align="left", bold=True)
        draw_note = label("Only the assigned outcome is observed", LEFT_EDGE, -1.40, 31, MUTED, align="left")
        self.add(title, line(LEFT_EDGE, 3.14, RIGHT_EDGE, 3.14), table, *observed)
        self.mark("precision-question")
        self.at("world")
        self.show(*hidden, duration=0.36)
        self.mark("potential-outcomes-both-values")
        self.at("world", 1)
        self.show(effect, duration=0.34)
        self.mark("potential-outcomes-true-effect")
        self.at("world", 2)
        self.play(*(FadeOut(cell) for cell in hidden), FadeOut(effect), FadeIn(draw_note), run_time=0.45)
        self.mark("one-outcome-observed-per-patient")

        plot = AssignmentEstimates(allocations, truth)
        self.at("pairs")
        self.play(FadeOut(table), FadeOut(draw_note), *(FadeOut(cell) for cell in observed), run_time=0.25)
        self.show(plot.guides, plot.raw_key, plot.reference, *plot.raw.values(), duration=0.48)
        self.mark("six-equally-weighted-assignments")
        self.mark("common-mean-reference")

        self.at("raw")
        raw_se = plot.standard_error((r.u for r in allocations), "Raw SE", -0.77, RAW)
        spread_key = label("Bars show mean ± 1 SE", RIGHT_EDGE, 2.81, 25, MUTED, align="right")
        self.show(raw_se, spread_key, duration=0.43)
        self.mark("raw-randomization-se")
        self.at("adjust")
        self.show(plot.adjusted_key, duration=0.22)
        self.play(*(Create(path) for path in plot.paths),
                  *(TransformFromCopy(plot.raw[key], plot.adjusted[key]) for key in plot.ys),
                  run_time=1.22)
        self.bring_to_front(*plot.raw.values(), *plot.adjusted.values())
        self.mark("six-adjusted-estimates")
        ad = plot.rows["AD"]
        ad_note = label(f"Still {fmt(ad.v, 2, signed=True)}", plot.axis.x(ad.v) + 0.29,
                        plot.ys["AD"], 26, ADJUSTED, align="left", bold=True)
        self.show(ad_note, duration=0.20)
        self.mark("ad-stays-put")
        self.at("adjust", 1)
        ac = plot.rows["AC"]
        error = label(f"Absolute error   {fmt(abs(ac.u - truth))} → {fmt(abs(ac.v - truth))}",
                      plot.axis.x(ac.v) + 0.29, plot.ys["AC"], 25, ADJUSTED, align="left")
        self.show(error, duration=0.30)
        self.mark("ac-absolute-error-grows")

        self.at("se")
        adjusted_se = plot.standard_error((r.v for r in allocations), "Adjusted SE", -1.19, ADJUSTED)
        self.play(FadeOut(ad_note), FadeOut(error), TransformFromCopy(raw_se, adjusted_se), run_time=0.90)
        self.mark("adjusted-randomization-se")
