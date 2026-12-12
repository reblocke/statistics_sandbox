"""The same four randomized patients through the forecast, reversal and precision examples."""

from collections import Counter
from math import dist, sqrt

from manim import Circle, FadeIn, FadeOut, Indicate, Square, Transform, TransformFromCopy, VGroup

from covariate_adjustment.statistics import (
    average_effect, enumerate_assignments, evaluate, mean, pair_allocations, trial, variance,
)
from covariate_adjustment.style import (
    ADJUSTED, BG, BORDER, CONTROL, FORECAST, INK, LEFT_EDGE, MUTED, RAW, RIGHT_EDGE,
    TREATMENT, TRUTH, ArmPanel, DifferenceAxis, NarratedScene, PatientCard, arrow,
    assignment_slots, box, fmt, header, label, line, marker, mathrow, p,
)


def trial_arms(people, row):
    panels = (ArmPanel("One unit of red cells", -3.26, treated=True),
              ArmPanel("Usual care", 3.26, treated=False))
    slots = assignment_slots(panels, row)
    cards = {person.id: PatientCard(person, *slots[person.id][:2]) for person in people}
    return panels, cards


def arm_means(row, *, baseline):
    values = row.score_means if baseline else row.outcome_means
    caption, color = ("Baseline mean", FORECAST) if baseline else ("Follow-up mean", RAW)
    return VGroup(*(
        label(f"{caption}  {fmt(value, 2)}", x, 0.18, 34, color)
        for x, value in zip((-3.26, 3.26), values)
    ))


class PredictBeforeTreatment(NarratedScene):
    number = "01"

    def chapter(self):
        people = trial()
        row = evaluate(people, "AB")
        panels, cards = trial_arms(people, row)
        starting_values = [card[2] for card in cards.values()]
        outcomes = VGroup(*(
            label(fmt(row.observed[key]), card[2].get_right()[0], card[2].get_y(),
                  35, RAW, align="right")
            for key, card in cards.items()
        ))
        self.add(header(self.timeline["title"], "Hypothetical trial  /  Stable, nonbleeding adults  /  Short follow-up"),
                 *panels, *(card[:2] for card in cards.values()))
        means = arm_means(row, baseline=False)
        baseline_means = arm_means(row, baseline=True)

        self.at("observed", 1)
        self.show(outcomes, means)
        self.mark("observed-arm-means")
        axis = DifferenceAxis(-1.5, 1.5, (-1.5, -1, -0.5, 0, 0.5, 1, 1.5), -1.43,
                              left=-5.12, right=5.12, caption="Transfusion minus usual care (g/dL)")
        x_start, x_seen = axis.x(row.d), axis.x(row.u)
        y_guide = -0.88
        observed = VGroup(
            line(x_seen, axis.y, x_seen, y_guide, RAW, 2.7),
            marker("raw", x_seen, axis.y),
            label(f"Observed {fmt(row.u)}", x_seen + 0.16, y_guide, 34, RAW, align="left"),
        )
        self.at("observed", 2)
        self.show(axis, observed)
        self.mark("observed-difference")

        start_position = VGroup(
            line(x_start, axis.y, x_start, y_guide, FORECAST, 2.7, dashed=True),
            marker("forecast", x_start, axis.y),
        )
        start_label = label(f"Start {fmt(row.d)}", x_start - 0.16, y_guide, 34, FORECAST, align="right")
        self.at("starting")
        self.play(FadeOut(outcomes), FadeOut(means), run_time=0.20)
        self.show(*starting_values, baseline_means, start_position, start_label, duration=0.38)
        self.mark("baseline-gap")

        self.at("forecast")
        forecast_label = label(f"Forecast {fmt(row.d)}", x_start - 0.16, y_guide, 34, FORECAST, align="right")
        self.swap(start_label, forecast_label)
        self.mark("prespecified-forecast")
        self.at("correction")
        directed_gap = arrow(x_start, y_guide, x_seen, y_guide, ADJUSTED)
        self.grow(directed_gap, duration=0.85)
        self.at("correction", 1)
        adjusted = label(f"{fmt(row.v, signed=True)} g/dL", (x_start + x_seen) / 2, -0.49,
                         38, ADJUSTED, bold=True)
        self.show(adjusted, duration=0.26)
        self.mark("adjusted-estimate")

        self.at("interpretation", 1)
        self.play(*(FadeOut(value) for value in starting_values), FadeOut(baseline_means),
                  run_time=0.24)
        self.show(outcomes, means)
        self.mark("randomized-observed-means")


class ReverseRandomization(NarratedScene):
    number = "02"

    def chapter(self):
        people = trial()
        pairs = pair_allocations(enumerate_assignments(people))
        first, reverse = pairs[0]
        panels, cards = trial_arms(people, first)
        means = arm_means(first, baseline=True)
        self.add(header(self.timeline["title"], "Four fixed hemoglobin forecasts  /  g/dL"),
                 *panels, *cards.values(), means)
        self.mark("forecasts-stay-with-patients")

        self.at("draw", 1)
        odds = label("Two patients per arm  /  Six assignments with equal probability", 0, -1.12, 34, MUTED)
        self.show(odds)

        self.at("swap")
        axis = DifferenceAxis(-1.5, 1.5, (-1, 0, 1), -1.45, left=-4.94, right=4.94,
                              caption="Difference in baseline forecasts (g/dL)")
        x1, x2 = axis.x(first.d), axis.x(reverse.d)
        original = VGroup(marker("forecast", x1, axis.y),
                          label(f"AB treated  {fmt(first.d, signed=True)}", x1, -0.94, 34, FORECAST))
        reversed_point = VGroup(marker("forecast", x2, axis.y),
                                label(f"CD treated  {fmt(reverse.d, signed=True)}", x2, -0.94, 34, FORECAST))
        self.play(FadeOut(odds), FadeIn(axis), FadeIn(original), run_time=0.46)
        self.mark("negative-forecast-gap")
        self.at("reverse")
        self.play(FadeOut(means), run_time=0.22)
        self.play(*(
            cards[key].animate(path_arc=0.45).move_to(slot)
            for key, slot in assignment_slots(panels, reverse).items()
        ), run_time=0.93)
        changed_means = arm_means(reverse, baseline=True)
        self.show(changed_means)
        self.at("reverse", 1)
        self.show(reversed_point)
        self.mark("positive-forecast-gap")

        self.at("pairs")
        self.play(*(FadeOut(item) for item in (*panels, *cards.values(), changed_means, axis,
                                               original, reversed_point)), run_time=0.38)
        caption = label("Each treatment pair and its reverse  /  Forecast gaps in g/dL", 0, 1.92, 34, MUTED)
        pair_boxes = []
        for (a, b), x in zip(pairs, (-4.16, 0, 4.16)):
            pair_boxes.append(VGroup(
                box(x, 0.62, 3.75, 1.77),
                label("".join(a.treated), x - 1.51, 1.05, 35, align="left", bold=True),
                label(fmt(a.d, signed=True), x + 1.49, 1.05, 38, FORECAST, align="right"),
                line(x - 1.51, 0.62, x + 1.49, 0.62),
                label("".join(b.treated), x - 1.51, 0.20, 35, align="left", bold=True),
                label(fmt(b.d, signed=True), x + 1.49, 0.20, 38, FORECAST, align="right"),
            ))
        self.show(caption, pair_boxes[0])
        self.at("pairs", 1)
        self.show(*pair_boxes[1:])
        zero = mathrow(-0.95, "Mean forecast gap", "=", ("0", FORECAST), size=47)
        self.show(zero)
        self.mark("all-pairs-cancel")

        self.at("fixed", 1)
        scaled = mathrow(-0.95, "Mean correction", "=", ("fixed multiplier", FORECAST),
                         "×", ("0", FORECAST), "=", "0", size=44)
        self.swap(zero, scaled)
        self.mark("fixed-multiplier")

        self.at("target")
        self.play(*(FadeOut(item) for item in (caption, *pair_boxes, scaled)), run_time=0.36)
        over = label("Across random assignments of these same four patients", 0, 1.87, 35, MUTED)
        self.show(over)
        raw = mathrow(0.92, ("Mean observed difference", RAW), "=", ("Mean assignment effect", TRUTH), size=41)
        self.at("target", 1)
        self.show(raw)
        self.mark("observed-difference-target")

        self.at("conditions")
        conditions = VGroup(
            label("Complete follow-up  /  Outcome under each patient's assignment", 0, -0.75, 31, MUTED),
            label("No interference between patients", 0, -1.33, 30, MUTED),
        )
        self.show(conditions[0])
        self.at("conditions", 1)
        self.show(conditions[1])
        self.mark("design-assumptions")

        self.at("subtract")
        adjusted = mathrow(-0.43, ("Mean adjusted estimate", ADJUSTED), "=",
                           ("Mean assignment effect", TRUTH), "−", ("0", FORECAST), size=40)
        self.play(FadeOut(conditions), FadeIn(adjusted), run_time=0.47)
        self.mark("same-mean-effect")


class AssignmentPlot:
    """Use one horizontal scale and the same two lanes throughout chapters 3 and 4."""

    def __init__(self, truth):
        self.axis = DifferenceAxis(-1, 3, (-1, 0, 1, 2, 3), -1.45, left=-3.55, right=6.04,
                                   caption="Estimated transfusion effect (g/dL)")
        self.raw_y, self.adjusted_y = 0.58, -0.51
        self.guide = VGroup(
            self.axis,
            label("Unadjusted", LEFT_EDGE, self.raw_y, 33, RAW, align="left", bold=True),
            label("Adjusted", LEFT_EDGE, self.adjusted_y, 33, ADJUSTED, align="left", bold=True),
            line(self.axis.left, self.raw_y, self.axis.right, self.raw_y),
            line(self.axis.left, self.adjusted_y, self.axis.right, self.adjusted_y),
        )
        x = self.axis.x(truth)
        self.truth = VGroup(
            line(x, -1.33, x, 1.13, TRUTH, 2.9, dashed=True),
            label(f"True effect  {fmt(truth, signed=True)}", x, 1.38, 32, TRUTH, bold=True),
        )

    def points(self, rows, *, adjusted):
        y = self.adjusted_y if adjusted else self.raw_y
        counts = Counter()
        dots = {}
        for row in rows:
            value = row.v if adjusted else row.u
            dots["".join(row.treated)] = marker(
                "adjusted" if adjusted else "raw", self.axis.x(value),
                y + counts[value] * 0.28, 0.085,
            )
            counts[value] += 1
        return dots

    def sd(self, values, *, adjusted):
        y = self.adjusted_y if adjusted else self.raw_y
        return label(f"SD  {fmt(sqrt(variance(values)), 2)}", LEFT_EDGE, y - 0.41, 31,
                     ADJUSTED if adjusted else RAW, align="left")


def trajectory(before, after):
    start, end = before.get_center(), after.get_center()
    unit = (end - start) / dist(start, end)
    start, end = start + 0.14 * unit, end - 0.14 * unit
    return arrow(*start[:2], *end[:2], ADJUSTED, 3)


def dot_value(dot, value, *, above):
    return label(fmt(value, signed=True), dot.get_x(), dot.get_y() + (0.39 if above else -0.40),
                 34, RAW if above else ADJUSTED, bold=True)


class ExactEnumeration(NarratedScene):
    number = "03"

    def chapter(self):
        people = trial()
        rows = enumerate_assignments(people)
        by_treated = {"".join(row.treated): row for row in rows}
        truth = average_effect(people)
        self.add(header(self.timeline["title"], "Same four patients  /  Six equally likely assignments"))

        world = DifferenceAxis(7, 9.5, (7, 7.5, 8, 8.5, 9, 9.5), -1.45, left=-4.08, right=5.85,
                               caption="Follow-up hemoglobin (g/dL)")
        key = VGroup(label("○  Under usual care", -2.51, 1.96, 33, CONTROL, bold=True),
                     label("■  With transfusion", 2.49, 1.96, 33, TREATMENT, bold=True))
        row_names, usual, transfused, changes = VGroup(), VGroup(), VGroup(), VGroup()
        for patient, y in zip(people, (1.26, 0.60, -0.06, -0.72)):
            row_names.add(label(f"Patient {patient.id}", LEFT_EDGE, y, 32, INK, align="left"))
            a, b = world.x(patient.y0), world.x(patient.y1)
            usual.add(Circle(radius=0.101, color=CONTROL, stroke_width=3.2,
                             fill_color=BG, fill_opacity=1).move_to(p(a, y)))
            transfused.add(Square(side_length=0.184, color=TREATMENT, fill_opacity=1,
                                  stroke_width=1).move_to(p(b, y)))
            changes.add(arrow(a + 0.15, y, b - 0.17, y, FORECAST, 3))
        self.add(world, row_names)
        self.at("world", 1)
        self.show(key, usual, transfused)
        self.at("world", 2)
        self.grow(*changes)
        world_delta = label(f"{fmt(truth, signed=True)} each", RIGHT_EDGE, 1.27, 30,
                            FORECAST, align="right", bold=True)
        self.show(world_delta)
        self.mark("potential-outcomes-true-effect")

        self.at("axis")
        ab = by_treated["AB"]
        self.play(FadeOut(changes), FadeOut(world_delta), *(
            (usual[i] if patient.id in ab.treated else transfused[i]).animate.set_opacity(0.12)
            for i, patient in enumerate(people)
        ), run_time=0.50)
        self.mark("one-outcome-observed-per-patient")
        self.at("axis", 1)
        self.play(*(FadeOut(obj) for obj in (world, row_names, key, usual, transfused)), run_time=0.32)
        plot = AssignmentPlot(truth)
        self.show(plot.guide)
        self.at("axis", 2)
        self.show(plot.truth)
        self.mark("known-effect-reference-line")

        raw = plot.points(rows, adjusted=False)
        adjusted = plot.points(rows, adjusted=True)
        ab_raw = dot_value(raw["AB"], ab.u, above=True)
        ab_adjusted = dot_value(adjusted["AB"], ab.v, above=False)
        ab_path = trajectory(raw["AB"], adjusted["AB"])
        status_y = 1.99
        status = label("A and B assigned to transfusion", LEFT_EDGE, status_y, 34, align="left")
        self.at("ab")
        self.show(status)
        self.at("ab", 1)
        self.show(raw["AB"], ab_raw)
        self.mark("ab-unadjusted")
        self.at("ab", 2)
        self.play(TransformFromCopy(raw["AB"], adjusted["AB"]), FadeIn(ab_path), run_time=0.80)
        self.show(ab_adjusted, duration=0.28)
        self.mark("ab-adjusted-closer")

        ac = by_treated["AC"]
        ac_status = label("A and C assigned to transfusion", LEFT_EDGE, status_y, 34, align="left")
        ac_raw = dot_value(raw["AC"], ac.u, above=True).shift(p(-0.20, 0))
        ac_adjusted = dot_value(adjusted["AC"], ac.v, above=False)
        ac_path = trajectory(raw["AC"], adjusted["AC"])
        self.at("ac")
        self.play(FadeOut(ab_raw), FadeOut(ab_adjusted), FadeOut(ab_path), FadeOut(status),
                  FadeIn(ac_status), raw["AB"].animate.set_opacity(0.25),
                  adjusted["AB"].animate.set_opacity(0.25), run_time=0.40)
        self.show(raw["AC"], ac_raw, duration=0.32)
        self.mark("ac-unadjusted")
        self.at("ac", 1)
        forecast = label(f"Forecast gap  {fmt(ac.d, signed=True)}", RIGHT_EDGE, status_y, 32,
                         FORECAST, align="right")
        self.show(forecast)
        self.at("ac_move")
        self.play(TransformFromCopy(raw["AC"], adjusted["AC"]), FadeIn(ac_path), run_time=0.80)
        self.show(ac_adjusted, duration=0.28)
        self.mark("ac-adjusted-farther")
        self.at("ac_move", 1)
        error = label(f"Distance from truth  {fmt(abs(ac.u - truth))} to {fmt(abs(ac.v - truth))}",
                      RIGHT_EDGE, status_y, 32, FORECAST, align="right")
        self.swap(forecast, error)

        remaining = [name for name in raw if name not in {"AB", "AC"}]
        count = label("Six assignments, each with a one-in-six chance", 0, status_y, 34, MUTED)
        self.at("others")
        self.play(*(FadeOut(obj) for obj in (ac_raw, ac_adjusted, ac_path, ac_status, error)),
                  FadeIn(count), raw["AB"].animate.set_opacity(1), adjusted["AB"].animate.set_opacity(1),
                  run_time=0.38)
        self.show(*(raw[name] for name in remaining), duration=0.36)
        self.play(*(TransformFromCopy(raw[name], adjusted[name]) for name in remaining), run_time=0.75)
        self.mark("six-equally-weighted-assignments")
        self.at("others", 2)
        errors = [(abs(row.u - truth), abs(row.v - truth)) for row in rows]
        closer = sum(after < before for before, after in errors)
        farther = sum(after > before for before, after in errors)
        tied = len(rows) - closer - farther
        outcome = label(f"{closer} closer    ·    {farther} farther    ·    {tied} unchanged",
                        0, status_y, 35, INK)
        self.swap(count, outcome)

        low, high = min(rows, key=lambda row: row.u), max(rows, key=lambda row: row.u)
        extreme_names = ["".join(row.treated) for row in (low, high)]
        tips = VGroup(*(
            label(f"{name} started {direction}", raw[name].get_x(), plot.raw_y + 0.41, 30, FORECAST)
            for name, direction in zip(extreme_names, ("lower", "higher"))
        ))
        links = VGroup(*(trajectory(raw[name], adjusted[name]) for name in extreme_names))
        self.at("extremes")
        self.play(FadeOut(outcome), FadeIn(tips), run_time=0.42)
        self.at("extremes", 1)
        self.grow(*links, duration=0.77)
        self.mark("forecast-imbalance-explains-extremes")

        self.at("spread")
        center = label(f"Both averages  {fmt(mean(row.u for row in rows), signed=True)} g/dL",
                       0, status_y, 35, TRUTH, bold=True)
        self.play(FadeOut(tips), FadeOut(links), FadeIn(center), run_time=0.49)
        self.mark("both-means-at-truth")
        self.at("spread", 1)
        self.show(plot.sd((row.u for row in rows), adjusted=False))
        self.at("spread", 2)
        self.show(plot.sd((row.v for row in rows), adjusted=True))
        self.mark("standard-deviations-on-common-scale")


class Overcorrection(NarratedScene):
    number = "04"

    def chapter(self):
        patients = trial()
        truth = average_effect(patients)
        rows = enumerate_assignments(patients)
        triple = enumerate_assignments(patients, b=3)
        plot = AssignmentPlot(truth)
        raw, adjusted = plot.points(rows, adjusted=False), plot.points(rows, adjusted=True)
        tripled = plot.points(triple, adjusted=True)
        sd_raw = plot.sd((row.u for row in rows), adjusted=False)
        sd_adjusted = plot.sd((row.v for row in rows), adjusted=True)
        status_y = 1.99
        rule = label("Subtract the forecast gap once", 0, status_y, 35, FORECAST)
        self.add(header(self.timeline["title"], "Same four patients  /  Same six assignments"),
                 plot.guide, plot.truth, *raw.values(), *adjusted.values(), sd_raw, sd_adjusted, rule)
        self.mark("same-scale-before-tripling")

        self.at("scale", 1)
        proposed = label("What happens at three times the forecast gap?", 0, status_y, 35, FORECAST)
        self.swap(rule, proposed)
        self.at("move")
        enlarged = label("Subtract three times the forecast gap", 0, status_y, 35, FORECAST)
        self.play(FadeOut(sd_adjusted), FadeOut(proposed), FadeIn(enlarged), run_time=0.38)
        self.play(*(Transform(adjusted[name], tripled[name]) for name in adjusted), run_time=1.55)
        self.mark("triple-correction")
        self.at("move", 1)
        equal = [adjusted["".join(row.treated)] for row in rows if row.d == 0]
        self.play(*(Indicate(dot, color=TRUTH, scale_factor=1.23) for dot in equal), run_time=0.68)
        self.at("spread")
        sd_triple = plot.sd((row.v for row in triple), adjusted=True)
        self.show(sd_triple, duration=0.32)
        self.mark("triple-standard-deviation")
        self.at("spread", 2)
        center = label(f"Both averages  {fmt(mean(row.v for row in triple), signed=True)} g/dL",
                       0, status_y, 35, TRUTH, bold=True)
        self.swap(enlarged, center)
        self.mark("triple-mean-at-truth")
