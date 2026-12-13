"""A patient's observed hemoglobin and the forecast fixed before assignment."""

from manim import Dot, FadeIn, FadeOut, Indicate, PI, RIGHT, Square, Transform, TransformFromCopy, VGroup

from covariate_adjustment.statistics import enumerate_assignments, evaluate, pair_allocations, trial
from covariate_adjustment.style import (
    ADJUSTED, BG, BORDER, CONTROL, FORECAST, INK, LEFT_EDGE, MUTED, RAW, RIGHT_EDGE,
    TREATMENT, TRUTH, DifferenceAxis, NarratedScene, fmt, label, line, p,
)


# Both plots use exactly the same physical distance per g/dL. Moving one patient's
# path is a translation: the original absolute values and path length stay visible.
UNITS_PER_G_DL = 1.90
RESIDUAL_ZERO = 3.28
ROW_HEIGHTS = (1.71, 0.93, -0.10, -0.88)
WORKED_EXAMPLE = "Worked example · Transfusion · Hemoglobin (g/dL)"


def absolute_x(value):
    return -4.42 + (float(value) - 7.0) * UNITS_PER_G_DL


def observed_point(treated, x, y):
    if treated:
        point = Square(side_length=0.175, stroke_width=1, color=TREATMENT, fill_opacity=1)
    else:
        point = Dot(radius=0.092, color=RAW)
    return point.move_to(p(x, y))


def forecast_point(x, y):
    return (Square(side_length=0.135, stroke_width=2.5, color=FORECAST)
            .rotate(PI / 4).set_fill(BG, opacity=1).move_to(p(x, y)))


def context_label(words):
    return label(words, LEFT_EDGE, 3.48, 31, MUTED, align="left")


def panel_dividers():
    return VGroup(line(LEFT_EDGE, 3.13, RIGHT_EDGE, 3.13),
                  line(0.12, 2.82, 0.12, -1.79))


class Measurements:
    """The same four patient rows for observed, forecast and recentered readings."""

    def __init__(self):
        self.people = trial()
        self.row = evaluate(self.people, "AB")
        self.ys = {person.id: y for person, y in zip(self.people, ROW_HEIGHTS)}
        self.arms = VGroup(
            label("■  Transfusion", LEFT_EDGE, 2.19, 29, TREATMENT, align="left", bold=True),
            label("●  Usual care", LEFT_EDGE, 0.40, 29, CONTROL, align="left", bold=True),
        )
        self.names = VGroup(*(label(person.id, -6.02, self.ys[person.id], 36, INK, bold=True)
                              for person in self.people))
        self.axis = DifferenceAxis(6.65, 8.75, (7, 7.5, 8, 8.5), -1.32,
                                   left=absolute_x(6.65), right=absolute_x(8.75))
        self.follow_heading = label("Follow-up", LEFT_EDGE, 2.74, 36, RAW, align="left", bold=True)
        self.combined_heading = VGroup(
            forecast_point(-6.18, 2.74),
            label("Baseline", -5.93, 2.74, 31, FORECAST, align="left"),
            observed_point(True, -3.66, 2.74), observed_point(False, -3.37, 2.74),
            label("Follow-up", -3.14, 2.74, 31, RAW, align="left"),
        )
        self.outcomes, self.starts, self.paths = {}, {}, {}
        self.outcome_labels, self.baseline_labels = VGroup(), VGroup()
        for person in self.people:
            key, baseline = person.id, person.baseline
            followup = self.row.observed[key]
            x0, x1, y = absolute_x(baseline), absolute_x(followup), self.ys[key]
            side = 1 if followup >= baseline else -1
            self.outcomes[key] = observed_point(key in self.row.treated, x1, y)
            self.starts[key] = forecast_point(x0, y)
            self.paths[key] = line(x0, y, x1, y, FORECAST, 3)
            self.outcome_labels.add(label(fmt(followup), x1 + side * 0.17, y,
                                          31, RAW, align="left" if side == 1 else "right"))
            self.baseline_labels.add(label(fmt(baseline), x0 - side * 0.17, y,
                                           31, FORECAST, align="right" if side == 1 else "left"))

    def observed(self):
        return VGroup(self.arms, self.names, self.axis, self.outcome_labels, *self.outcomes.values())

    def show_baseline(self, scene):
        scene.play(FadeOut(self.follow_heading), FadeIn(self.combined_heading),
                   *(FadeIn(m) for m in (*self.paths.values(), *self.starts.values(), self.baseline_labels)),
                   run_time=0.66)
        # Endpoints remain on top when the connecting segment is very short.
        scene.bring_to_front(*self.outcomes.values(), *self.starts.values())

    def translate(self, scene, keys, duration, *alongside):
        copies, labels, movements = [], [], []
        for key in keys:
            person = next(person for person in self.people if person.id == key)
            residual = self.row.observed[key] - person.baseline
            path = VGroup(self.paths[key].copy(), self.starts[key].copy(), self.outcomes[key].copy())
            dx = RESIDUAL_ZERO - absolute_x(person.baseline)
            copies.append(path)
            movements.append(path.animate.shift(dx * RIGHT))
            side = 1 if residual >= 0 else -1
            x = RESIDUAL_ZERO + float(residual) * UNITS_PER_G_DL
            labels.append(label(fmt(residual, 1, signed=True), x + side * 0.16, self.ys[key],
                                32, TREATMENT if key in self.row.treated else RAW,
                                align="left" if side == 1 else "right"))
        scene.add(*copies)
        scene.play(*movements, *alongside, run_time=duration)
        scene.show(*labels, duration=0.23)


def mean_column(x, title, means, difference, color):
    return VGroup(label(title, x, 2.13, 28, color),
                  *(label(fmt(value, 2), x, y, 43, color, bold=True)
                    for value, y in zip(means, (1.43, 0.57))),
                  label(fmt(difference, 2, signed=True), x, -0.64, 40, color, bold=True))


class ClinicalIntuition(NarratedScene):
    number = "01"

    def chapter(self):
        panel = Measurements()
        row = panel.row
        context = context_label(WORKED_EXAMPLE)
        self.add(context, panel_dividers(), panel.observed(), panel.follow_heading)
        table = VGroup(label("Arm means", 0.56, 2.74, 36, INK, align="left", bold=True),
                       label("■  Transfusion", 0.55, 1.43, 27, TREATMENT, align="left"),
                       label("●  Usual care", 0.55, 0.57, 27, CONTROL, align="left"),
                       line(0.57, 0.01, 6.14, 0.01),
                       label("Difference", 0.55, -0.64, 31, MUTED, align="left"))
        observed = mean_column(5.57, "Follow-up", row.outcome_means, row.u, RAW)
        question = label(self.timeline["title"], 0, -2.04, 33, INK, bold=True)
        self.add(table, observed, question)
        self.mark("precision-purpose")
        self.mark("observed-followup")

        self.at("followup", 3)
        bedside = label("Where did they start?", 0, -2.04, 36, INK, bold=True)
        self.swap(question, bedside, duration=0.35)
        self.at("baseline", offset=-0.37)
        self.play(FadeOut(bedside), run_time=0.34)
        self.at("baseline")
        panel.show_baseline(self)
        baseline = mean_column(3.78, "Baseline", row.score_means, row.d, FORECAST)
        self.show(baseline, duration=0.33)
        self.mark("baseline-and-followup")
        self.at("forecast", 1)
        self.play(Transform(baseline[0], label("Forecast", 3.78, 2.13, 28, FORECAST)), run_time=0.35)
        self.mark("forecast-fixed-before-draw")

        self.at("distance")
        axis = DifferenceAxis(-1.20, 1.20, (-1, -0.5, 0, 0.5, 1), -1.32,
                              left=RESIDUAL_ZERO - 1.20 * UNITS_PER_G_DL,
                              right=RESIDUAL_ZERO + 1.20 * UNITS_PER_G_DL)
        heading = label("Follow-up minus forecast", 0.56, 2.74, 34, INK, align="left", bold=True)
        zero_line = VGroup(*(line(RESIDUAL_ZERO, bottom, RESIDUAL_ZERO, top, FORECAST, 2.5,
                                  dashed=True) for bottom, top in ((-1.31, 0.13), (0.67, 1.96))))
        row_names = VGroup(*(label(person.id, 0.62, panel.ys[person.id], 32, MUTED, bold=True)
                             for person in panel.people))
        raw = label(f"Observed arm difference  {fmt(row.u, 2, signed=True)}", LEFT_EDGE, -2.10,
                    31, RAW, align="left")
        self.play(FadeOut(table), FadeOut(observed), FadeOut(baseline),
                  FadeIn(axis), FadeIn(zero_line), FadeIn(row_names), FadeIn(heading), FadeIn(raw),
                  run_time=0.52)
        self.at("distance", 1)
        method = context_label("Covariate adjustment · Transfusion · Hemoglobin (g/dL)")
        self.remove(context)
        self.add(method)
        panel.translate(self, row.treated[:1], 1.00)
        self.mark("covariate-adjustment-named")
        self.mark("first-patient-recentered")

        tr_mean, ctrl_mean = row.residual_means
        self.at("treated")
        panel.translate(self, row.treated[1:], 0.85)
        tmean = label(f"■  Transfusion mean  {fmt(tr_mean, 2, signed=True)}", 0.55, 2.19,
                      29, TREATMENT, align="left", bold=True)
        self.show(tmean, duration=0.28)
        self.mark("treated-recentered")

        self.at("control")
        panel.translate(self, row.control, 1.03)
        self.mark("control-recentered")
        self.mark("both-arms-recentered")
        self.at("control", 1)
        cmean = label(f"●  Usual care mean  {fmt(ctrl_mean, 2, signed=True)}", 0.55, 0.40,
                      29, CONTROL, align="left", bold=True)
        self.show(cmean, duration=0.27)
        self.mark("residual-arm-means")

        self.at("adjusted")
        answer = label(f"Adjusted difference  {fmt(row.v, 2, signed=True)}", 0.55, -2.10,
                       34, ADJUSTED, align="left", bold=True)
        self.play(Indicate(tmean, scale_factor=1.02, color=TREATMENT),
                  Indicate(cmean, scale_factor=1.02, color=RAW), run_time=0.60)
        self.show(answer, duration=0.30)
        self.mark("adjusted-contrast")


def gap_point(axis, row, value_y):
    x = axis.x(row.d)
    return VGroup(forecast_point(x, axis.y),
                  label("".join(row.treated) + " treated", x, value_y + 0.45, 29, MUTED),
                  label(fmt(row.d, 1, signed=True), x, value_y, 41, FORECAST, bold=True))


class FixedForecasts(NarratedScene):
    number = "02"

    def chapter(self):
        panel = Measurements()
        pairs = pair_allocations(enumerate_assignments(panel.people))
        first, reverse = pairs[0]
        context = context_label(self.timeline["title"])
        self.add(context, panel_dividers(), panel.observed(), panel.combined_heading, *panel.paths.values(),
                 *panel.starts.values(), panel.baseline_labels)
        self.bring_to_front(*panel.outcomes.values(), *panel.starts.values())
        gap_heading = label("Forecast gap", 0.55, 2.74, 36, INK, align="left", bold=True)
        self.add(gap_heading)
        self.mark("bias-question")
        self.at("fixed", 1)
        fixed = label("Fixed forecasts", LEFT_EDGE, 2.74, 34, FORECAST, align="left", bold=True)
        self.play(FadeOut(panel.combined_heading), FadeIn(fixed), FadeOut(panel.outcome_labels),
                  *(FadeOut(m) for m in (*panel.outcomes.values(), *panel.paths.values())), run_time=0.60)
        self.mark("fixed-forecasts")

        self.at("first")
        axis = DifferenceAxis(-1.40, 1.40, (-1, 0, 1), 0.89, left=0.83, right=5.98)
        left_gap, right_gap = gap_point(axis, first, 1.50), gap_point(axis, reverse, 1.50)
        self.show(axis, left_gap, duration=0.43)
        self.mark("forecast-gap-minus-one")
        self.at("reverse")
        upper, lower = panel.arms
        self.play(upper.animate.shift((0.40 - 2.19) * p(0, 1)),
                  lower.animate.shift((2.19 - 0.40) * p(0, 1)), run_time=0.83)
        self.show(right_gap, duration=0.35)
        self.mark("forecast-gap-plus-one")

        self.at("pairs")
        copies = [left_gap[0].copy(), right_gap[0].copy()]
        self.add(*copies)
        self.play(*(m.animate.move_to(p(axis.x(0), axis.y)) for m in copies), run_time=0.65)
        self.remove(*copies)
        zero_point = forecast_point(axis.x(0), axis.y)
        zero = label("0", axis.x(0), 1.48, 43, FORECAST, bold=True)
        self.add(zero_point)
        self.show(zero, duration=0.23)
        self.mark("paired-midpoint-zero")
        other_rows = VGroup()
        for (a, b), y in zip(pairs[1:], (-0.19, -0.93)):
            other_rows.add(label(f"{''.join(a.treated)}    {fmt(a.d, 1, signed=True)}", 1.04, y,
                                 31, INK, align="left"),
                           label(f"{''.join(b.treated)}    {fmt(b.d, 1, signed=True)}", 4.15, y,
                                 31, INK, align="left"))
        self.show(other_rows, duration=0.36)
        self.mark("other-pairs-cancel")
        self.at("arbitrary")
        fixed_rule = label("Fixed forecasts and multiplier", LEFT_EDGE, -2.07,
                           30, FORECAST, align="left")
        avg = label("Mean forecast gap", 3.38, -1.87, 31, MUTED)
        zero_avg = label("0", 5.70, -1.87, 40, FORECAST, bold=True)
        self.show(fixed_rule, avg, duration=0.34)
        self.play(TransformFromCopy(zero, zero_avg), run_time=0.42)
        self.mark("fixed-scores-zero-average")

        self.at("mean")
        means = label("Mean over assignments", 0.55, 2.74, 34, INK, align="left", bold=True)
        observed = label("Observed arm difference", 0.55, 1.93, 31, MUTED, align="left")
        target = label("True cohort effect", 0.55, 1.24, 36, TRUTH, align="left", bold=True)
        correction = label("Average correction", 0.55, 0.18, 31, MUTED, align="left")
        small_zero = label("0", 5.56, 0.18, 43, FORECAST, bold=True)
        self.play(*(FadeOut(m) for m in (axis, panel.axis, left_gap, right_gap, zero_point, zero, other_rows, avg)),
                  Transform(gap_heading, means), FadeIn(observed), FadeIn(correction),
                  Transform(zero_avg, small_zero), run_time=0.55)
        self.at("mean", 1)
        self.show(target, duration=0.34)
        self.mark("raw-difference-target")
        self.at("subtract")
        assumption = label("All four outcomes observed", LEFT_EDGE, -1.47, 29, MUTED, align="left")
        adjusted = label("Adjusted arm difference", 0.55, -0.88, 31, MUTED, align="left")
        final = label("Same average effect", 0.55, -1.57, 38, TRUTH, align="left", bold=True)
        self.play(FadeIn(assumption), FadeIn(adjusted), TransformFromCopy(target, final), run_time=0.58)
        self.mark("same-mean-after-subtraction")
