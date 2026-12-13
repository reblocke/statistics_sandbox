"""Follow four patients from the observed contrast to its randomization expectation."""

from manim import DOWN, UP, FadeIn, FadeOut, Indicate, Transform, TransformFromCopy, VGroup

from covariate_adjustment.statistics import (
    arbitrary_scores, enumerate_assignments, evaluate, pair_allocations, trial,
)
from covariate_adjustment.style import (
    ADJUSTED, FORECAST, INK, LEFT_EDGE, MUTED, RAW, TRUTH, ArmPanel, DifferenceAxis,
    NarratedScene, PatientCard, arrow, assignment_slots, box, fmt, header, label, line, marker, mathrow, p,
)


def card_value(card, value, color, places=1):
    old = card[2]
    return label(fmt(value, places), old.get_right()[0], old.get_y(), 35, color, align="right")


def trial_arms(people, row, *, observed=False):
    panels = (ArmPanel("One unit of red cells", -3.26, treated=True),
              ArmPanel("Usual care", 3.26, treated=False))
    slots = assignment_slots(panels, row)
    cards = {person.id: PatientCard(person, *slots[person.id][:2]) for person in people}
    if observed:
        for key, card in cards.items():
            card[2].become(card_value(card, row.observed[key], RAW))
    return panels, cards


def arm_means(values, caption, color, places=2):
    return VGroup(*(label(f"{caption}  {fmt(value, places)}", x, 0.19, 34, color)
                    for value, x in zip(values, (-3.26, 3.26))))


def hemoglobin_axis():
    return DifferenceAxis(-1.5, 1.5, (-1.5, -1, -0.5, 0, 0.5, 1, 1.5), -1.43,
                          left=-5.10, right=5.10, caption="Transfusion minus usual care (g/dL)")


def opening_values(axis, row):
    labels = VGroup()
    for name, value, kind, color, side in (
        ("Unadjusted", row.u, "raw", RAW, "right"),
        ("Adjusted", row.v, "adjusted", ADJUSTED, "left"),
    ):
        x = axis.x(value)
        anchor = x + (-0.18 if side == "right" else 0.18)
        labels.add(VGroup(
            line(x, axis.y, x, -0.81, color, 2),
            marker(kind, x, axis.y, 0.105),
            label(f"{fmt(value, signed=True)} g/dL", anchor, -0.62, 51, color, align=side, bold=True),
            label(name, anchor, -0.08, 34, color, align=side),
        ))
    return labels


def contrast_mark(axis, value, title, kind, *, side):
    x = axis.x(value)
    color = RAW if kind == "raw" else FORECAST
    anchor = x + {"left": 0.13, "right": -0.13, "center": 0}[side]
    return VGroup(
        marker(kind, x, axis.y),
        line(x, axis.y, x, -0.97, color, 2.5, dashed=(kind == "forecast")),
        label(title, anchor, -0.85, 34, color, align=side),
    )


def treated_gap(axis, row, *, places=1):
    title = f"{''.join(row.treated)} treated  {fmt(row.d, places, signed=True)}"
    return contrast_mark(axis, row.d, title, "forecast", side="center")


class SameTrial(NarratedScene):
    number = "01"

    def chapter(self):
        people = trial()
        row = evaluate(people, "AB")
        axis = hemoglobin_axis()
        numbers = opening_values(axis, row)
        comparison = VGroup(axis, numbers).shift(UP * 1.27)
        self.add(header(self.timeline["title"], "Hypothetical transfusion trial  /  Follow-up hemoglobin"),
                 comparison)
        self.mark("opening-unadjusted")
        self.mark("opening-adjusted")

        self.at("opening-raw", 1)
        self.play(Indicate(numbers[0][2], color=RAW, scale_factor=1.06), run_time=0.72)
        self.at("opening-adjusted")
        self.play(Indicate(numbers[1][2], color=ADJUSTED, scale_factor=1.06), run_time=0.72)
        self.at("same-patients")
        panels, cards = trial_arms(people, row, observed=True)
        self.play(comparison.animate.shift(DOWN * 1.27),
                  *(FadeIn(m) for m in (*panels, *cards.values())), run_time=0.74)
        self.mark("same-four-observed-outcomes")


class BaselineForecast(NarratedScene):
    number = "02"

    def chapter(self):
        people = trial()
        row = evaluate(people, "AB")
        panels, cards = trial_arms(people, row, observed=True)
        axis = hemoglobin_axis()
        opening = opening_values(axis, row)
        self.add(header(self.timeline["title"], "Hypothetical transfusion trial  /  Hemoglobin (g/dL)"),
                 *panels, *cards.values(), axis, opening)
        observed = contrast_mark(axis, row.u, f"Observed {fmt(row.u)}", "raw", side="left")
        means = arm_means(row.outcome_means, "Follow-up mean", RAW)
        self.at("observed")
        self.play(FadeOut(opening), FadeIn(means), FadeIn(observed), run_time=0.40)
        self.mark("observed-arm-means")

        self.at("baseline")
        base = arm_means(row.score_means, "Baseline mean", FORECAST)
        start = contrast_mark(axis, row.d, f"Start {fmt(row.d)}", "forecast", side="right")
        self.play(*(Transform(cards[person.id][2], card_value(cards[person.id], person.baseline, FORECAST))
                    for person in people), Transform(means, base), FadeIn(start), run_time=0.65)
        self.mark("baseline-gap")
        self.at("forecast")
        forecast = contrast_mark(axis, row.d, f"Forecast {fmt(row.d)}", "forecast", side="right")
        self.play(Transform(start, forecast), run_time=0.38)
        self.mark("prespecified-forecast")

        self.at("correct")
        path = arrow(axis.x(row.d), -0.85, axis.x(row.u), -0.85, ADJUSTED)
        self.grow(path, duration=0.72)
        self.at("correct", 1)
        delta = label(f"{fmt(row.v, signed=True)} g/dL", (axis.x(row.d) + axis.x(row.u)) / 2,
                      -0.45, 38, ADJUSTED, bold=True)
        self.show(delta, duration=0.28)
        self.mark("forecast-to-observed-distance")

        self.at("objection")
        original = treated_gap(axis, row)
        self.play(FadeOut(observed), FadeOut(path), FadeOut(delta), Transform(start, original),
                  run_time=0.53)
        self.mark("fixed-forecasts-for-reversal")


def pair_cell(pair, x):
    a, b = pair
    return VGroup(
        box(x, -0.90, 3.64, 1.31),
        label("".join(a.treated), x - 1.40, -0.58, 33, align="left", bold=True),
        label(fmt(a.d, signed=True), x + 1.41, -0.58, 37, FORECAST, align="right"),
        line(x - 1.44, -0.9, x + 1.44, -0.9),
        label("".join(b.treated), x - 1.40, -1.21, 33, align="left", bold=True),
        label(fmt(b.d, signed=True), x + 1.41, -1.21, 37, FORECAST, align="right"),
    )


def move_cards(cards, panels, row):
    return [cards[key].animate(path_arc=0.38).move_to(slot)
            for key, slot in assignment_slots(panels, row).items()]


class ReverseRandomization(NarratedScene):
    number = "03"

    def chapter(self):
        people = trial()
        pairs = pair_allocations(enumerate_assignments(people))
        first, reverse = pairs[0]
        panels, cards = trial_arms(people, first)
        means = arm_means(first.score_means, "Baseline mean", FORECAST)
        axis = hemoglobin_axis()
        original = treated_gap(axis, first)
        title = header(self.timeline["title"], "Balanced randomization  /  Same four patients")
        self.add(title, *panels, *cards.values(), means, axis, original)

        self.at("swap", 0)
        self.mark("negative-forecast-gap")
        self.at("reverse")
        prior = contrast_mark(axis, first.d, f"First draw  {''.join(first.treated)}  {fmt(first.d)}",
                              "forecast", side="center")
        self.play(*move_cards(cards, panels, reverse),
                  Transform(original[2], prior[2]),
                  Transform(means, arm_means(reverse.score_means, "Baseline mean", FORECAST)),
                  run_time=1.00)
        self.at("reverse", 1)
        opposite = treated_gap(axis, reverse)
        self.show(opposite, duration=0.37)
        self.mark("positive-forecast-gap")
        self.at("reverse", 2)
        midpoint = marker("forecast", axis.x(0), axis.y)
        zero = label("0", 0, -0.42, 45, FORECAST, bold=True)
        copies = [original[0].copy(), opposite[0].copy()]
        self.add(*copies)
        self.play(*(dot.animate.move_to(midpoint) for dot in copies), run_time=0.63)
        self.remove(*copies)
        self.add(midpoint)
        self.show(zero, duration=0.28)
        self.mark("pair-midpoint-zero")

        self.at("pairs")
        cells = [pair_cell(pair, x) for pair, x in zip(pairs, (-4.12, 0, 4.12))]
        gap_label = mathrow(-1.98, "Mean forecast gap", "=", ("0", FORECAST), size=40)
        self.play(FadeOut(axis), FadeOut(original), FadeOut(opposite), FadeOut(midpoint),
                  FadeIn(cells[0]), FadeIn(gap_label[:2]), Transform(zero, gap_label[2]), run_time=0.58)
        self.at("pairs", 1)
        self.show(*cells[1:], duration=0.50)
        self.mark("all-pairs-cancel")

        self.at("arbitrary")
        scores = arbitrary_scores()
        arbitrary_first = evaluate(people, first.treated, scores)
        arbitrary_reverse = evaluate(people, reverse.treated, scores)
        self.play(*(FadeOut(cell) for cell in cells), FadeOut(gap_label[:2]), FadeOut(zero),
                  *(Transform(card[2], card_value(card, scores[key], FORECAST, 0))
                    for key, card in cards.items()), FadeOut(means), run_time=0.47)
        score_axis = DifferenceAxis(-4, 4, (-4, -2, 0, 2, 4), -1.43, left=-5.10, right=5.10,
                                    caption="Treatment minus control (arbitrary score points)")
        first_means = arm_means(arbitrary_first.score_means, "Mean score", FORECAST, 1)
        self.play(*move_cards(cards, panels, arbitrary_first), FadeIn(score_axis), FadeIn(first_means),
                  run_time=0.92)
        self.at("arbitrary", 1)
        low = treated_gap(score_axis, arbitrary_first, places=0)
        self.show(low, duration=0.36)
        self.mark("arbitrary-negative-gap")
        self.at("reswap")
        high = treated_gap(score_axis, arbitrary_reverse, places=0)
        self.play(*move_cards(cards, panels, arbitrary_reverse),
                  Transform(first_means, arm_means(arbitrary_reverse.score_means, "Mean score", FORECAST, 1)),
                  run_time=0.94)
        self.show(high, duration=0.32)
        self.mark("arbitrary-positive-gap")

        self.at("reswap", 1)
        mids = [low[0].copy(), high[0].copy()]
        self.add(*mids)
        self.play(*(m.animate.move_to(p(score_axis.x(0), score_axis.y)) for m in mids), run_time=0.67)
        self.remove(*mids)
        score_zero = label("0", 0, -0.74, 46, FORECAST, bold=True)
        self.show(score_zero, duration=0.30)
        self.mark("arbitrary-cancellation")

        self.at("target")
        key = VGroup(label("U   observed gap", -4.23, 1.92, 33, RAW),
                     label("D   forecast gap", 0, 1.92, 33, FORECAST),
                     label("b   fixed multiplier", 4.23, 1.92, 33, INK))
        raw_mean = mathrow(0.82, ("E[U]", RAW), "=", ("Δ", TRUTH), size=53, x=-2.65)
        score_mean = mathrow(0.82, ("E[D]", FORECAST), "=", ("0", FORECAST), size=53, x=2.65)
        expectation = label("E[·]   Average over the six equally likely assignments",
                            LEFT_EDGE, 3.56, 30, MUTED, align="left")
        self.play(*(FadeOut(m) for m in (*panels, *cards.values(), first_means, score_axis, low, high)),
                  Transform(title[0], expectation), FadeIn(key[:2]),
                  FadeIn(score_mean[:2]), Transform(score_zero, score_mean[2]),
                  FadeIn(raw_mean), run_time=0.68)
        self.at("target", 1)
        target = label("Δ   average effect of assignment in these four patients", 0, 0.13, 34, TRUTH)
        self.show(target, duration=0.35)
        self.mark("observed-difference-target")

        self.at("conditions")
        follow = label("Four outcomes observed under the assigned treatments", 0, -0.83, 32, MUTED)
        interference = label("No interference between patients", 0, -1.39, 32, MUTED)
        self.show(follow, duration=0.30)
        self.at("conditions", 1)
        self.show(interference, duration=0.28)
        self.mark("design-assumptions")

        self.at("subtract", 0)
        self.play(FadeOut(follow), FadeOut(interference), FadeIn(key[2]), run_time=0.40)
        self.at("subtract", 1)
        equation = mathrow(-0.87, ("E[U − bD]", ADJUSTED), "=", ("Δ", TRUTH), "−", "b",
                           ("E[D]", FORECAST), "=", ("Δ", TRUTH), size=54)
        self.show(equation[0], duration=0.40)
        self.at("subtract", 2)
        self.show(equation[1], duration=0.26)
        unknown = label("?", equation[2].get_x(), -0.87, 47, MUTED)
        self.show(unknown, duration=0.20)
        self.mark("mean-adjusted-question")

        self.at("answer")
        self.play(FadeOut(unknown), TransformFromCopy(raw_mean[2], equation[2]),
                  FadeIn(equation[3:5]), TransformFromCopy(score_mean[0], equation[5]), run_time=0.67)
        self.at("answer", 1)
        beneath = label("0", equation[5].get_x(), -1.64, 41, FORECAST, bold=True)
        tick = line(equation[5].get_x(), -1.15, equation[5].get_x(), -1.40, FORECAST, 2)
        self.play(TransformFromCopy(score_zero, beneath), FadeIn(tick), run_time=0.54)
        self.show(equation[6:], duration=0.44)
        self.mark("same-mean-effect")
        self.at("answer", 2)
        # At the next cut each fixed patient acquires two potential outcomes.
        cohort = VGroup(*(VGroup(box(x, 0.65, 2.03, 2.63),
                                 label(person.id, x, 1.50, 39, INK, bold=True))
                          for person, x in zip(people, (-2.58, 0, 2.58, 5.16))))
        row_name = label("Treated pair", -6.05, -1.96, 30, MUTED, align="left")
        identifiers = sorted("".join(row.treated) for pair in pairs for row in pair)
        choices = VGroup(*(label(tag, -3.34 + i * 1.68, -1.96, 34, INK, bold=True)
                           for i, tag in enumerate(identifiers)))
        proof = VGroup(key, raw_mean, score_mean[:2], score_zero, target, equation, beneath, tick)
        next_context = label("Same four patients  /  Two assigned to transfusion",
                             LEFT_EDGE, 3.56, 30, MUTED, align="left")
        self.play(FadeOut(proof), Transform(title[0], next_context),
                  FadeIn(cohort), FadeIn(row_name), FadeIn(choices), run_time=0.58)
        self.mark("six-possible-treated-pairs")
