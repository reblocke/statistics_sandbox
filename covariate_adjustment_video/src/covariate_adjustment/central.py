"""Patient-level adjustment in one balanced draw, followed by a different draw."""

from manim import Dot, FadeIn, FadeOut, PI, RIGHT, Square, TransformFromCopy, VGroup

from covariate_adjustment.statistics import enumerate_assignments, evaluate, pair_allocations, trial
from covariate_adjustment.style import (
    ADJUSTED, BG, CONTROL, FORECAST, INK, LEFT_EDGE, MUTED, RAW, RIGHT_EDGE, TREATMENT, TRUTH,
    ArmPanel, DifferenceAxis, NarratedScene, PatientCard, assignment_slots, fmt, label, line, p,
)


# Absolute measurements and residuals cover the same distance per g/dL.
SCALE = 1.65
ZERO = 3.46
ARM_Y = (2.17, 0.39)
PATIENT_Y = (1.64, 0.98, -0.15, -0.81)


def absolute_x(value):
    return -4.92 + (float(value) - 7) * SCALE


def residual_x(value):
    return ZERO + float(value) * SCALE


def observed_point(treated, x, y):
    point = (Square(side_length=0.16, color=TREATMENT, fill_opacity=1, stroke_width=1)
             if treated else Dot(radius=0.086, color=RAW))
    return point.move_to(p(x, y))


def forecast_point(x, y):
    return (Square(side_length=0.13, stroke_width=2.5, color=FORECAST)
            .rotate(PI / 4).set_fill(BG, opacity=1).move_to(p(x, y)))


def heading(title):
    units = label("Hemoglobin (g/dL)", RIGHT_EDGE, 3.55, 26, MUTED, align="right")
    question = label(title, LEFT_EDGE, 3.54, 34, INK, bold=True, align="left")
    available = units.get_left()[0] - 0.38 - LEFT_EDGE
    if question.width > available:
        question.scale_to_fit_width(available)
        question.move_to(p(LEFT_EDGE + question.width / 2, 3.54))
    return VGroup(question, units, line(LEFT_EDGE, 3.14, RIGHT_EDGE, 3.14))


def range_bar(values, mapping, y, color):
    low, high = mapping(min(values)), mapping(max(values))
    return VGroup(line(low, y, high, y, color, 3.5),
                  *(line(x, y - 0.07, x, y + 0.07, color, 3.5) for x in (low, high)))


class Measurements:
    def __init__(self):
        self.people = trial()
        self.row = evaluate(self.people, "AD")
        self.groups = self.row.treated, self.row.control
        self.ys = dict(zip((*self.row.treated, *self.row.control), PATIENT_Y, strict=True))
        self.residuals = {p.id: self.row.observed[p.id] - p.baseline for p in self.people}
        self.starts, self.ends, self.paths = {}, {}, {}
        self.start_labels, self.end_labels = VGroup(), VGroup()
        for person in self.people:
            key = person.id
            x0, x1 = absolute_x(person.baseline), absolute_x(self.row.observed[key])
            y, side = self.ys[key], 1 if self.residuals[key] >= 0 else -1
            self.starts[key] = forecast_point(x0, y)
            self.ends[key] = observed_point(key in self.row.treated, x1, y)
            self.paths[key] = line(x0, y, x1, y, FORECAST, 2.7)
            self.start_labels.add(label(fmt(person.baseline), x0 - 0.16 * side, y, 29, FORECAST,
                                        align="right" if side == 1 else "left"))
            self.end_labels.add(label(fmt(self.row.observed[key]), x1 + 0.15 * side, y, 29, RAW,
                                      align="left" if side == 1 else "right"))

    def move_paths(self, scene, group):
        paths, moves, labels = [], [], []
        for key in group:
            path = VGroup(self.paths[key].copy(), self.starts[key].copy(), self.ends[key].copy())
            delta = ZERO - self.starts[key].get_center()[0]
            paths.append(path)
            moves.append(path.animate.shift(delta * RIGHT))
            value = self.residuals[key]
            side = 1 if value >= 0 else -1
            labels.append(label(fmt(value, 1, signed=True), residual_x(value) + 0.15 * side,
                                self.ys[key], 31, TREATMENT if key in self.row.treated else RAW,
                                align="left" if side == 1 else "right"))
        scene.add(*paths)
        scene.play(*moves, run_time=1.08)
        scene.show(*labels, duration=0.20)


def mean_column(title, x, values, color):
    return VGroup(label(title, x, 2.06, 28, color),
                  *(label(fmt(v, 2), x, y, 42, color, bold=True)
                    for v, y in zip(values, (1.25, 0.43))))


class ClinicalIntuition(NarratedScene):
    number = "01"

    def chapter(self):
        data = Measurements()
        row = data.row
        arm_names = ("■  Transfusion", "●  Usual care")
        colors = TREATMENT, CONTROL
        left_groups = VGroup(*(label(name, LEFT_EDGE, y, 27, color, bold=True, align="left")
                               for name, y, color in zip(arm_names, ARM_Y, colors)))
        ids = VGroup(*(label(key, -6.13, y, 32, INK, bold=True) for key, y in data.ys.items()))
        axis = DifferenceAxis(6.8, 9.55, (7, 8, 9), -1.32,
                              left=absolute_x(6.8), right=absolute_x(9.55))
        baseline_key = VGroup(forecast_point(-6.18, 2.77),
                              label("Baseline", -5.95, 2.77, 31, FORECAST, align="left"))
        followup_key = VGroup(observed_point(True, -3.61, 2.77), observed_point(False, -3.34, 2.77),
                              label("Follow-up", -3.13, 2.77, 31, RAW, align="left"))
        table = VGroup(label("Arm means", 0.42, 2.76, 34, INK, bold=True, align="left"),
                       *(label(name, 0.42, y, 27, color, align="left")
                         for name, y, color in zip(arm_names, (1.25, 0.43), colors)))
        baseline = mean_column("Baseline", 3.73, row.score_means, FORECAST)
        measured = mean_column("Follow-up", 5.59, row.outcome_means, RAW)
        example = label("Worked example · Four-patient transfusion trial", LEFT_EDGE, -2.09,
                        31, MUTED, align="left")
        chapter_heading = heading(self.timeline["title"])
        self.add(chapter_heading, example, line(-0.05, 2.89, -0.05, -1.77),
                 left_groups, ids, axis, baseline_key, *data.starts.values(), data.start_labels,
                 table, baseline)
        self.mark("equal-baseline-question")
        self.mark("equal-baseline-means")

        self.at("observed")
        self.show(followup_key, *data.paths.values(), *data.ends.values(), data.end_labels, measured)
        self.bring_to_front(*data.starts.values(), *data.ends.values())
        self.mark("observed-arm-means")
        contrast = VGroup(label("Transfusion minus usual care", LEFT_EDGE, -2.09, 30, MUTED, align="left"),
                          label(f"{fmt(row.u, 2, signed=True)} g/dL", 0.35, -2.08, 36, INK,
                                bold=True, align="left"))
        self.remove(example)
        self.show(contrast, duration=0.29)
        self.mark("raw-plus-one")

        self.at("forecast")
        table[0].become(label("Usual-care forecast", 0.42, 2.76, 32, FORECAST, bold=True, align="left"))
        baseline[0].become(label("Forecast", 3.73, 2.06, 28, FORECAST))
        self.mark("prespecified-forecast")

        right_names = VGroup(*(label(key, 0.39, y, 31, MUTED, bold=True) for key, y in data.ys.items()))
        residual_panel = VGroup(
            label("Follow-up minus forecast", 0.37, 2.77, 32, INK, bold=True, align="left"),
            DifferenceAxis(-1.25, 1.25, (-1, 0, 1), -1.32, left=residual_x(-1.25), right=residual_x(1.25)),
            *(line(ZERO, low, ZERO, high, FORECAST, 2, dashed=True)
              for low, high in ((-1.30, 0.12), (0.66, 1.95))),
            right_names,
        )
        self.at("recenter")
        method = label("Covariate adjustment", LEFT_EDGE, 3.54, 34, INK, bold=True, align="left")
        chapter_heading[0].become(method)
        self.play(FadeOut(table), FadeOut(baseline), FadeOut(measured), run_time=0.16)
        self.show(residual_panel, duration=0.20)
        for index, group in enumerate(data.groups):
            self.at("recenter", index, offset=0.38 if index == 0 else 0)
            data.move_paths(self, group)
            symbol = "■" if index == 0 else "●"
            mean = label(f"{symbol}  Arm mean  {fmt(row.residual_means[index], 2, signed=True)}",
                         0.38, ARM_Y[index], 27, colors[index], bold=True, align="left")
            self.show(mean, duration=0.20)
            self.mark(("treated-residuals", "control-residuals")[index])
        self.mark("both-arms-recentered")

        self.at("spread")
        raw_bars, adjusted_bars, raw_labels, adjusted_labels = [], [], [], []
        for i, group in enumerate(data.groups):
            raw = [row.observed[key] for key in group]
            adjusted = [data.residuals[key] for key in group]
            y = sum(data.ys[key] for key in group) / len(group)
            raw_bars.append(range_bar(raw, absolute_x, y, RAW))
            adjusted_bars.append(range_bar(adjusted, residual_x, y, ADJUSTED))
            raw_labels.append(label(f"Range {fmt(max(raw) - min(raw))}", -0.36, ARM_Y[i], 24,
                                    RAW, align="right"))
            adjusted_labels.append(label(f"Range {fmt(max(adjusted) - min(adjusted))}", RIGHT_EDGE,
                                         ARM_Y[i], 24, ADJUSTED, align="right"))
        self.show(*raw_bars, *raw_labels, duration=0.28)
        self.play(*(TransformFromCopy(start, end) for start, end in zip(raw_bars, adjusted_bars)),
                  *(FadeIn(item) for item in adjusted_labels), run_time=0.82)
        self.mark("within-arm-spread-contracts")
        self.at("spread", 1)
        self.show(label("Same estimate", RIGHT_EDGE, -2.08, 28, ADJUSTED, bold=True, align="right"),
                  duration=0.34)
        self.mark("unchanged-plus-one")


class FixedForecasts(NarratedScene):
    number = "02"

    def chapter(self):
        people = trial()
        opening = evaluate(people, "AD")
        pairs = pair_allocations(enumerate_assignments(people))
        ab, cd = pairs[0]
        arms = (ArmPanel("Transfusion", -3.26, 1.60, treated=True),
                ArmPanel("Usual care", 3.26, 1.60, treated=False))
        first_slots = assignment_slots(arms, opening)
        cards = {person.id: PatientCard(person, *first_slots[person.id][:2], width=2.32) for person in people}
        tag = label("Opening draw · AD treated", RIGHT_EDGE, 2.80, 28, MUTED, align="right")
        def means(row):
            return VGroup(*(label(f"Mean {fmt(value, 2)}", x, 2.13, 27, FORECAST, align="right")
                            for value, x in zip(row.score_means, (-0.56, 5.96))))

        group_means = means(opening)
        self.add(heading(self.timeline["title"]), tag, *arms, *cards.values(), group_means,
                 label("Fixed baseline forecasts", LEFT_EDGE, 2.80, 31, FORECAST, bold=True, align="left"))
        self.mark("allocation-switch-question")

        def exchange(row, description):
            slots = assignment_slots(arms, row)
            tag.become(label(description, RIGHT_EDGE, 2.80, 28, MUTED, align="right"))
            self.remove(group_means)
            self.play(*(card.animate(path_arc=0.48).move_to(slots[key]) for key, card in cards.items()
                        if abs(card.get_x() - slots[key][0]) > 0.001), run_time=0.72)
            group_means.become(means(row))
            self.add(group_means)

        axis = DifferenceAxis(-1.40, 1.40, (-1, 0, 1), -0.86, left=-3.82, right=3.82)
        gap_title = label("Forecast gap · transfusion minus usual care", 0, 0.42, 30, MUTED)
        def gap(row):
            return VGroup(forecast_point(axis.x(row.d), axis.y),
                          label(f"{''.join(row.treated)}    {fmt(row.d, 1, signed=True)}",
                                axis.x(row.d), -0.24, 35, FORECAST, bold=True))

        self.at("draw", 1)
        exchange(ab, "Different draw · AB treated")
        self.mark("different-ab-draw")
        left, right = gap(ab), gap(cd)
        self.show(gap_title, axis, left, duration=0.34)
        self.mark("forecast-gap-minus-one")
        self.at("reverse")
        exchange(cd, "Reversed draw · CD treated")
        self.show(right, duration=0.29)
        self.mark("forecast-gap-plus-one")

        self.at("cancel")
        midpoint = forecast_point(axis.x(0), axis.y)
        copies = [left[0].copy(), right[0].copy()]
        self.add(*copies)
        self.play(*(point.animate.move_to(midpoint.get_center()) for point in copies), run_time=0.63)
        self.remove(*copies)
        self.add(midpoint)
        self.show(label("Mean  0", axis.x(0), -0.23, 30, FORECAST, bold=True), duration=0.20)
        self.mark("paired-midpoint-zero")
        others = VGroup(*(label(f"{''.join(a.treated)}  {fmt(a.d, 1, signed=True)}      "
                                f"{''.join(b.treated)}  {fmt(b.d, 1, signed=True)}",
                                x, -1.66, 28, MUTED) for (a, b), x in zip(pairs[1:], (-3.32, 3.32))))
        self.show(others, duration=0.33)
        self.mark("all-pairs-cancel")
        self.at("preserve")
        raw = label("Raw estimate averages to the cohort effect.", 0, -2.13, 30, TRUTH, bold=True)
        self.show(raw, duration=0.35)
        self.mark("raw-difference-target")
        self.at("preserve", 1)
        adjusted = label("Zero average correction · same mean cohort effect", 0, -2.13, 30,
                         TRUTH, bold=True)
        self.remove(raw)
        self.show(adjusted, duration=0.39)
        self.mark("same-mean-after-subtraction")
