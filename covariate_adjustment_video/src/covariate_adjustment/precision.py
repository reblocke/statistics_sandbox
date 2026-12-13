"""Animate the signed forecast and remaining errors for all six assignments."""

from math import copysign, sqrt

from manim import Circle, Dot, FadeIn, FadeOut, UpdateFromAlphaFunc, VGroup, VMobject

from covariate_adjustment.statistics import (
    average_effect, enumerate_assignments, pair_allocations, trial, variance,
)
from covariate_adjustment.style import (
    ADJUSTED, BG, BORDER, CONTROL, FORECAST, INK, LEFT_EDGE, MUTED, RAW, RIGHT_EDGE,
    TREATMENT, TRUTH, DifferenceAxis, NarratedScene, fmt, label, line, p,
)


def forecast_arrow(path, start, end, y):
    """Put the direction mark inside the shaft so the endpoint dot cannot hide it."""
    span = end - start
    path.set_points_as_corners([p(start, y), p(end, y)])
    if abs(span) < 1e-8:
        return path.set_stroke(opacity=0)
    tip = start + 0.68 * span
    head = copysign(min(0.135, 0.28 * abs(span)), span)
    path.start_new_path(p(tip - head, y + 0.68 * abs(head)))
    path.add_points_as_corners([p(tip, y), p(tip - head, y - 0.68 * abs(head))])
    return path.set_stroke(FORECAST, width=4.1, opacity=1)


def remaining_segment(start, end, y):
    # Separate the return path vertically when the two signed components oppose.
    return VMobject(stroke_color=MUTED, stroke_width=4).set_points_as_corners([
        p(start, y), p(start, y + 0.115), p(end, y + 0.115), p(end, y),
    ])


class AssignmentErrors:
    def __init__(self, allocations, truth):
        self.truth = truth
        self.rows = tuple(row for pair in pair_allocations(allocations) for row in pair)
        self.axis = DifferenceAxis(-1, 3, (-1, 0, 1, 2, 3), -1.42, left=-4.76, right=6.07)
        x = self.axis.x
        self.y = (1.52, 1.12, 0.55, 0.15, -0.38, -0.77)
        self.spread_y = -1.15
        self.ac_index = next(i for i, row in enumerate(self.rows) if row.treated == ("A", "C"))

        self.names = VGroup(*(label("".join(row.treated), LEFT_EDGE + 0.30, y, 29,
                                    INK, align="left", bold=True)
                              for row, y in zip(self.rows, self.y)))
        self.guides = VGroup(
            self.axis, self.names,
            label("Treated pair", LEFT_EDGE, 2.04, 27, MUTED, align="left"),
            label("Estimated transfusion effect (g/dL)", x(truth), -2.155, 27, MUTED),
            *(line(self.axis.left, y, self.axis.right, y, BORDER, 1.4) for y in self.y),
        )
        for top, bottom in zip(self.y[::2], self.y[1::2]):
            self.guides.add(VMobject(stroke_color=MUTED, stroke_width=1.8).set_points_as_corners([
                p(LEFT_EDGE + 0.12, top), p(LEFT_EDGE, top),
                p(LEFT_EDGE, bottom), p(LEFT_EDGE + 0.12, bottom),
            ]))
        self.reference = VGroup(
            line(x(truth), self.spread_y - 0.055, x(truth), 1.80, TRUTH, 3.0, dashed=True),
            label(f"True effect and mean   {fmt(truth, signed=True)}", x(truth), 2.04,
                  28, TRUTH, bold=True),
        )
        self.fixed = VGroup(*(remaining_segment(x(truth), x(row.v), y)
                              for row, y in zip(self.rows, self.y) if row.v != truth))
        self.forecasts = VGroup(*(VMobject() for _ in self.rows))
        self.dots = VGroup(*(Dot(radius=0.089, color=RAW).set_stroke(BG, width=1.4)
                             for _ in self.rows))
        self.focus = Circle(radius=0.162, color=ADJUSTED, stroke_width=2.1)
        self.spread = VGroup(*(VMobject(stroke_color=ADJUSTED, stroke_width=3.6)
                               for _ in range(3)))
        self.spread_label = label("Mean ± 1 SD", LEFT_EDGE, self.spread_y, 25, MUTED, align="left")

        self.slider = VGroup(label("Subtract gap", 1.39, 3.52, 26, MUTED, align="left"),
                             line(self.slider_x(0), 3.52, self.slider_x(3), 3.52, MUTED))
        for weight in (0, 1, 3):
            self.slider.add(line(self.slider_x(weight), 3.45, self.slider_x(weight), 3.59, MUTED),
                            label(f"{weight}×", self.slider_x(weight), 3.26, 24, MUTED))
        self.knob = Dot(radius=0.090, color=FORECAST).set_stroke(BG, width=1.3)
        self.dot_key = VGroup(Dot(p(3.78, 2.70), radius=0.083, color=RAW),
                              label("Estimate", 3.99, 2.70, 27, INK, align="left"))
        self.fixed_key = VGroup(remaining_segment(LEFT_EDGE, LEFT_EDGE + 0.60, 2.65),
                                label("Remaining error", LEFT_EDGE + 0.78, 2.70,
                                      27, MUTED, align="left"))
        self.forecast_key = VGroup(forecast_arrow(VMobject(), -2.26, -1.62, 2.70),
                                   label("Forecast component", -1.43, 2.70,
                                         27, FORECAST, align="left"))
        self.moving = VGroup(self.forecasts, self.dots, self.spread, self.knob, self.focus)
        self.set_weight(0)

    @staticmethod
    def slider_x(weight):
        return 4.03 + 0.75 * weight

    def sd_label(self, weight):
        sd = sqrt(variance(row.u - weight * row.d for row in self.rows))
        return label(f"SD  {fmt(sd, 2)}", RIGHT_EDGE, self.spread_y, 27, ADJUSTED,
                     align="right", bold=True)

    def set_weight(self, weight):
        self.weight = weight
        x = self.axis.x
        estimates = [row.u - weight * row.d for row in self.rows]
        for row, value, y, path, dot in zip(self.rows, estimates, self.y, self.forecasts, self.dots):
            # U - wD = (U - D) + (1 - w)D. Only the amber term changes.
            forecast_arrow(path, x(row.v), x(value), y)
            dot.move_to(p(x(value), y))
        self.focus.move_to(self.dots[self.ac_index])
        self.knob.move_to(p(self.slider_x(weight), 3.52))
        sd = sqrt(variance(estimates))
        low, high, y = x(float(self.truth) - sd), x(float(self.truth) + sd), self.spread_y
        self.spread[0].set_points_as_corners([p(low, y), p(high, y)])
        for endpoint, cap in zip((low, high), self.spread[1:]):
            cap.set_points_as_corners([p(endpoint, y - 0.072), p(endpoint, y + 0.072)])

    def move_to_weight(self, scene, target, duration):
        start = self.weight
        scene.play(UpdateFromAlphaFunc(self.moving, lambda _, alpha:
                                       self.set_weight(start + (target - start) * alpha)),
                   run_time=duration)


class PredictableError(NarratedScene):
    number = "03"

    def chapter(self):
        people = trial()
        truth = average_effect(people)
        allocations = enumerate_assignments(people)
        draw = allocations[0]
        x_columns = (-2.27, 0.37, 3.01, 5.65)
        title = label(self.timeline["title"], LEFT_EDGE, 3.50, 32, INK, align="left", bold=True)
        table = VGroup(
            label("Follow-up hemoglobin (g/dL)", LEFT_EDGE, 2.36, 33, MUTED, align="left"),
            label("Patient", LEFT_EDGE, 1.53, 30, MUTED, align="left"),
            label("Usual care", LEFT_EDGE, 0.56, 34, CONTROL, align="left"),
            label("Transfusion", LEFT_EDGE, -0.22, 34, TREATMENT, align="left"),
            line(LEFT_EDGE, 1.11, RIGHT_EDGE, 1.11),
            *(label(patient.id, x, 1.53, 35, INK, bold=True) for patient, x in zip(people, x_columns)),
        )
        observed, hidden = [], []
        for patient, x in zip(people, x_columns):
            usual = label(fmt(patient.y0), x, 0.56, 39, CONTROL)
            treated = label(fmt(patient.y1), x, -0.22, 39, TREATMENT)
            if patient.id in draw.treated:
                observed.append(treated)
                hidden.append(usual)
            else:
                observed.append(usual)
                hidden.append(treated)
        effect = label(f"Effect in each patient   {fmt(truth, signed=True)} g/dL",
                       LEFT_EDGE, -1.36, 34, TRUTH, align="left", bold=True)
        draw_note = label(f"{' and '.join(draw.treated)} assigned to transfusion",
                          LEFT_EDGE, -1.36, 32, MUTED, align="left")
        self.add(title, table, *observed)
        self.mark("precision-question")
        self.at("world")
        self.show(*hidden)
        self.mark("potential-outcomes-both-values")
        self.at("world", 1)
        self.show(effect)
        self.mark("potential-outcomes-true-effect")
        self.at("world", 2)
        self.play(*(FadeOut(cell) for cell in hidden), FadeOut(effect), FadeIn(draw_note),
                  run_time=0.57)
        self.mark("one-outcome-observed-per-patient")

        plot = AssignmentErrors(allocations, truth)
        opening_index = plot.rows.index(draw)
        opening_dot_value = label(fmt(draw.u, 2, signed=True), plot.axis.x(draw.u) - 0.14,
                                  plot.y[opening_index] + 0.05, 29, RAW, align="right", bold=True)
        plot_title = label("Spread across assignments", LEFT_EDGE, 3.50, 32, INK, align="left", bold=True)
        self.at("pairs")
        self.play(FadeOut(table), FadeOut(draw_note),
                  *(FadeOut(cell) for cell in observed), run_time=0.28)
        self.remove(title)
        self.add(plot_title)
        self.play(FadeIn(plot.guides), FadeIn(plot.dots), FadeIn(plot.dot_key),
                  FadeIn(plot.slider), FadeIn(plot.knob), FadeIn(opening_dot_value), run_time=0.45)
        self.mark("six-equally-weighted-assignments")
        self.at("pairs", 1)
        self.play(FadeIn(plot.reference), run_time=0.55)
        self.bring_to_front(plot.dots)
        self.mark("common-mean-reference")
        self.at("parts")
        self.play(FadeOut(opening_dot_value), FadeIn(plot.fixed_key), FadeIn(plot.fixed), run_time=0.46)
        self.mark("fixed-remaining-error")
        self.at("parts", 1)
        sd = plot.sd_label(0)
        self.show(plot.forecast_key, plot.forecasts, plot.spread, plot.spread_label, sd)
        self.bring_to_front(plot.dots)
        self.mark("signed-forecast-arrows")

        ac = plot.rows[plot.ac_index]
        ac_y = plot.y[plot.ac_index]
        annotation_x = plot.axis.x(ac.v) + 0.72
        ac_note = VGroup(
            line(plot.axis.x(ac.v) + 0.17, ac_y, annotation_x - 0.13, ac_y, ADJUSTED, 2),
            label(f"{fmt(ac.u, signed=True)}  →  {fmt(ac.v, signed=True)}",
                  annotation_x, ac_y + 0.21, 30, ADJUSTED, align="left", bold=True),
            label(f"Absolute error  {fmt(abs(ac.u - truth))} → {fmt(abs(ac.v - truth))}",
                  annotation_x, ac_y - 0.19, 26, MUTED, align="left"),
        )
        self.at("once")
        self.play(FadeIn(plot.focus), plot.names[plot.ac_index].animate.set_color(ADJUSTED),
                  FadeOut(sd), run_time=0.34)
        self.add(plot.moving)
        self.at("once", 0, offset=0.52)
        plot.move_to_weight(self, 1, 2.25)
        sd = plot.sd_label(1)
        self.show(sd, duration=0.22)
        self.mark("onefold-standard-deviation")
        self.at("once", 1)
        self.show(ac_note, duration=0.42)
        self.mark("ac-absolute-error-grows")
        self.at("once", 2)
        self.play(FadeOut(ac_note), plot.names[plot.ac_index].animate.set_color(INK),
                  plot.focus.animate.set_stroke(opacity=0), run_time=0.55)
        self.mark("six-draws-contract")

        self.at("triple")
        self.play(FadeOut(sd), run_time=0.22)
        self.at("triple", 0, offset=0.47)
        plot.move_to_weight(self, 3, 2.55)
        self.mark("triple-direction-reversal")
        self.at("triple", 1)
        sd = plot.sd_label(3)
        self.show(sd, duration=0.32)
        self.mark("triple-standard-deviation")
        self.at("again")
        self.play(FadeOut(sd), run_time=0.22)
        plot.move_to_weight(self, 1, 2.20)
        self.show(plot.sd_label(1), duration=0.24)
        self.mark("onefold-restored")
