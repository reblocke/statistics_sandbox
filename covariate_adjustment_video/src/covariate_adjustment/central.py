"""The worked contrast, exact proof and six-allocation experiment."""

from collections import Counter
from math import sqrt

from manim import FadeIn, FadeOut, Indicate, Transform, VGroup

from covariate_adjustment.statistics import (
    arbitrary_scores, average_effect, enumerate_assignments, evaluate, mean,
    pair_allocations, trial, variance,
)
from covariate_adjustment.style import (
    ADJUSTED, BORDER, CONTROL, FORECAST, INK, LEFT_EDGE, MUTED, RAW, TREATMENT, TRUTH,
    DifferenceAxis, NarratedScene, PatientCard, arm_panels, arrow, assignment_slots,
    box, fmt, header, label, line, marker, mathrow, p, question,
)

HGB_CONTEXT = "Hypothetical four-patient trial  /  Hemoglobin in g/dL"


def baseline_cards(patients, y=1.67):
    return {person.id: PatientCard(person, x, y) for person, x in zip(patients, (-4.8, -1.6, 1.6, 4.8))}


def assigned_cards(patients, panels, allocation):
    cards = baseline_cards(patients)
    for key, slot in assignment_slots(panels, allocation).items():
        cards[key].move_to(slot)
    return cards


def move_cards(scene, cards, slots, *, arc=0.36):
    scene.play(*(
        Transform(cards[key], cards[key].copy().move_to(slot), path_arc=arc)
        for key, slot in slots.items()
    ), run_time=0.75)


def forecast_means(allocation, y=0.24):
    return VGroup(*(
        label(f"Forecast mean  {fmt(value, 2)}", x, y, 34, FORECAST)
        for x, value in zip((-3.26, 3.26), allocation.score_means)
    ))


class PredictBeforeTreatment(NarratedScene):
    number = "04"

    def chapter(self):
        people = trial()
        row = evaluate(people, "AB")
        panels = arm_panels()
        cards = assigned_cards(people, panels, row)
        forecasts = forecast_means(row)
        explanation = label("Baseline hemoglobin is the forecast under usual care", 0, -0.48, 35, MUTED)
        self.add(header("Predict the difference before treatment", HGB_CONTEXT), *panels, *cards.values())
        self.show(forecasts, explanation)
        self.mark("baseline-forecasts")

        self.at("forecast_question")
        ask = question("Which arm starts with the higher forecast?")
        self.show(ask)
        self.mark("forecast-question")
        self.at("forecast_answer")
        forecast_delta = mathrow(-0.59, ("Forecast difference", FORECAST), "=", (fmt(row.d), FORECAST), size=48)
        self.play(FadeOut(ask), FadeOut(explanation), run_time=0.29)
        self.show(forecast_delta, duration=0.33)
        self.mark("forecast-contrast")

        self.at("observe")
        observed = []
        for panel, ids, average in zip(panels, (row.treated, row.control), row.outcome_means):
            values = "  ·  ".join(f"{key} {fmt(row.observed[key])}" for key in ids)
            observed.append(label(f"{values}   →   Mean {fmt(average, 2)}", panel.x, -0.32, 31))
        observed = VGroup(*observed)
        observed.add(label("Observed follow-up", 0, -0.65, 30, MUTED))
        self.play(FadeOut(forecast_delta), FadeIn(observed), run_time=0.45)
        self.mark("observed-outcomes")

        self.at("crude_question")
        raw = mathrow(-0.97, ("Observed difference", RAW), "=", (fmt(row.u, 2), RAW), size=45)
        self.play(FadeOut(observed[-1]), run_time=0.24)
        self.show(raw, duration=0.35)
        self.at("crude_question", 1)
        ask = question("What can we tell from the observed difference alone?")
        self.show(ask)
        self.mark("observed-contrast-question")

        self.at("residuals")
        self.play(FadeOut(raw), FadeOut(ask), run_time=0.38)
        residual = VGroup(*(
            mathrow(-0.93, fmt(obs, 2), "−", (fmt(pred, 2), FORECAST), "=",
                    (fmt(res, 2, signed=True), ADJUSTED), x=x, size=46)
            for x, obs, pred, res in zip(
                (-3.26, 3.26), row.outcome_means, row.score_means, row.residual_means,
            )
        ))
        self.at("residuals", 1)
        self.show(residual[0])
        self.at("residuals", 2)
        self.show(residual[1])
        self.mark("within-arm-residuals")

        self.at("subtract")
        axis = DifferenceAxis(
            -1.5, 1.5, (-1.5, -1, -0.5, 0, 0.5, 1, 1.5), -1.41,
            left=-5.13, right=5.13, caption="Treatment minus control (g/dL)",
        )
        x1, x2 = axis.x(row.d), axis.x(row.u)
        guide_y = -0.93
        marks = VGroup(
            line(x1, axis.y, x1, guide_y, FORECAST, 3, dashed=True),
            line(x2, axis.y, x2, guide_y, RAW, 3),
            marker("forecast", x1, axis.y),
            marker("raw", x2, axis.y),
            label(f"Forecast {fmt(row.d)}", x1 - 0.18, guide_y + 0.07, 32, FORECAST, align="right"),
            label(f"Observed {fmt(row.u, 1)}", x2 + 0.18, guide_y + 0.07, 32, RAW, align="left"),
        )
        correction = arrow(x1, guide_y, x2, guide_y, ADJUSTED)
        result = label(f"{fmt(row.v, 1, signed=True)} g/dL", (x1 + x2) / 2, -0.54, 35, ADJUSTED, bold=True)
        self.play(FadeOut(residual), FadeOut(forecasts), FadeOut(observed), run_time=0.27)
        self.show(axis, marks, duration=0.38)
        self.grow(correction)
        self.show(result)
        self.mark("geometric-subtraction")

        self.at("compare")
        calculation = mathrow(
            0.03, (fmt(row.u), RAW), "−", (f"({fmt(row.d)})", FORECAST), "=",
            (f"{fmt(row.v, signed=True)} g/dL", ADJUSTED), size=52,
        )
        self.show(calculation)
        self.mark("signed-calculation")

        self.at("next")
        self.play(FadeOut(axis), FadeOut(marks), FadeOut(correction), FadeOut(result), run_time=0.45)
        self.show(question("Why can we subtract a forecast that may be wrong?"))
        self.mark("next-question")


class ReverseRandomization(NarratedScene):
    number = "05"

    def chapter(self):
        people = trial()
        rows = enumerate_assignments(people)
        pairs = pair_allocations(rows)
        first, reverse = pairs[0]
        panels = arm_panels()
        cards = assigned_cards(people, panels, first)
        means = forecast_means(first)
        title = header("Reverse the randomization", HGB_CONTEXT)
        self.add(title, *panels, *cards.values(), means)
        contrast = mathrow(-0.45, ("Forecast difference", FORECAST), "=", (fmt(first.d), FORECAST), size=49)
        weights = label("Six equally likely assignments  /  Two patients per arm", 0, -1.09, 31, MUTED)
        self.show(contrast, weights)
        self.mark("original-assignment")
        self.at("question")
        ask = question("What changes if the two arms trade places?")
        self.show(ask)
        self.mark("reversal-question")

        self.at("reverse")
        self.play(FadeOut(ask), FadeOut(contrast), FadeOut(weights), FadeOut(means), run_time=0.39)
        move_cards(self, cards, assignment_slots(panels, reverse))
        means = forecast_means(reverse)
        self.show(means)
        axis = DifferenceAxis(-1.5, 1.5, (-1, -0.5, 0, 0.5, 1), -1.52, left=-4.72, right=4.72)
        left, right = axis.x(first.d), axis.x(reverse.d)
        examples = VGroup(
            marker("forecast", left, axis.y),
            label(f"AB treated  {fmt(first.d, signed=True)}", left, -0.84, 34, FORECAST),
            marker("forecast", right, axis.y),
            label(f"CD treated  {fmt(reverse.d, signed=True)}", right, -0.84, 34, FORECAST),
            arrow(left, -1.09, -0.10, -1.09, FORECAST),
            arrow(right, -1.09, 0.10, -1.09, FORECAST),
        )
        self.show(axis, examples[2:4])
        self.at("reverse", 1)
        self.show(examples[:2])
        self.at("reverse", 2)
        self.grow(examples[4], examples[5])
        self.mark("equally-likely-reversal")

        self.at("pairs")
        self.play(FadeOut(axis), FadeOut(examples), FadeOut(means), *(FadeOut(x) for x in panels), run_time=0.45)
        move_cards(self, cards, {key: p(card.get_x(), 1.67) for key, card in baseline_cards(people).items()})
        caption = label("Treatment pairs  /  Forecast contrast (g/dL)  /  Weight 1/6 each", 0, 0.98, 32, MUTED)
        self.show(caption)
        pair_panels = []
        for index, (a, b) in enumerate(pairs):
            x = (-4.16, 0, 4.16)[index]
            if index > 0:
                self.at("pairs", index)
            surface = box(x, -0.18, 3.82, 1.86)
            value_cells = []
            annotations = []
            for item, y in zip((a, b), (0.38, -0.13)):
                annotations.append(marker("forecast", x - 1.44, y, 0.068))
                annotations.append(label("".join(item.treated), x - 1.21, y, 33, INK, align="left"))
                value_cells.append(label(fmt(item.d, signed=True), x + 1.53, y, 38, FORECAST, align="right"))
            zero = label("Average 0", x, -0.78, 31, ADJUSTED)
            pair = VGroup(surface, *annotations, *value_cells, line(x - 1.56, -0.46, x + 1.56, -0.46), zero)
            self.show(pair)
            pair_panels.append((pair, value_cells))
        self.mark("all-complement-pairs")

        self.at("arbitrary")
        scores = arbitrary_scores()
        new_pairs = pair_allocations(enumerate_assignments(people, scores=scores))
        revised = label("Arbitrary fixed scores  /  Unitless contrasts  /  Weight 1/6 each", 0, 0.98, 32, MUTED)

        def change_scores(values, current_pairs, new_caption, context):
            changes = [
                (caption, new_caption),
                (title[0], label(context, LEFT_EDGE, 3.56, 30, MUTED, align="left")),
            ]
            for person in people:
                c = cards[person.id][2]
                target = label(values[person.id], c.get_right()[0], c.get_y(), 35, FORECAST, align="right")
                changes.append((c, target))
            for (_, cells), pair in zip(pair_panels, current_pairs):
                for old, item in zip(cells, pair):
                    target = label(fmt(item.d, signed=True), old.get_right()[0], old.get_y(), 38, FORECAST, align="right")
                    changes.append((old, target))
            self.play(*(old.animate.set_opacity(0) for old, _ in changes), run_time=0.26)
            for old, target in changes:
                old.become(target).set_opacity(0)
            self.play(*(old.animate.set_opacity(1) for old, _ in changes), run_time=0.34)

        change_scores({key: fmt(value, 0) for key, value in scores.items()}, new_pairs, revised,
                      "Hypothetical four-patient trial  /  Unitless score example")
        self.mark("arbitrary-score-cancellation")
        self.at("arbitrary", 2)
        highlight = pair_panels[1][1]
        self.play(Indicate(highlight[0], color=FORECAST, scale_factor=1.12), run_time=0.85)
        self.at("arbitrary_reverse")
        self.play(Indicate(highlight[1], color=FORECAST, scale_factor=1.12), run_time=0.85)

        self.at("expectation")
        change_scores({person.id: fmt(person.baseline) for person in people}, pairs,
                      label("Treatment pairs  /  Forecast contrast (g/dL)  /  Weight 1/6 each", 0, 0.98, 32, MUTED),
                      HGB_CONTEXT)
        proof = mathrow(-1.67, ("Eₐ[Dₘ] = 0", FORECAST), size=55, x=-2.88)
        caption_note = label("Average over assignments", -0.80, -1.67, 33, MUTED, align="left")
        self.show(proof, caption_note)
        self.mark("expectation-over-assignment")


class SubtractingZero(NarratedScene):
    number = "06"

    def chapter(self):
        people = trial()
        cards = baseline_cards(people)
        self.add(header("Subtracting zero on average", HGB_CONTEXT), *cards.values())
        raw = mathrow(0.79, ("U", RAW), size=58, x=-5.77)
        raw_label = label("Observed contrast", -4.98, 0.79, 38, RAW, align="left")
        raw_mean = mathrow(0.79, ("Eₐ[U]", RAW), "=", ("Δ", TRUTH), x=2.66, size=58)
        target = label("Average assignment effect for these four patients", 5.99, 0.17, 32, TRUTH, align="right")
        self.show(raw, raw_label)
        self.at("observed_mean", 1)
        self.show(raw_mean, target)
        self.mark("unadjusted-expectation")

        self.at("conditions")
        conditions = VGroup(
            label("Complete follow-up  /  Outcome under own assignment", 0, -1.26, 32, MUTED),
            label("No interference between patients", 0, -1.81, 32, MUTED),
        )
        self.show(conditions)
        self.mark("design-assumptions")

        self.at("predict")
        pred = mathrow(-0.53, ("Dₘ", FORECAST), size=58, x=-5.77)
        pred_label = label("Forecast contrast", -4.98, -0.53, 38, FORECAST, align="left")
        pred_mean = mathrow(-0.53, ("Eₐ[Dₘ]", FORECAST), "=", ("0", FORECAST), x=2.66, size=58)
        self.show(pred, pred_label, pred_mean)
        self.mark("two-expected-values")

        self.at("question")
        expr = mathrow(-1.14, ("V", ADJUSTED), "=", ("U", RAW), "−", ("Dₘ", FORECAST), size=61)
        ask = question("What is the average of V across assignments?", y=-1.87)
        self.play(FadeOut(conditions), run_time=0.27)
        self.show(expr, ask, duration=0.35)
        self.mark("adjusted-expectation-question")

        self.at("proof")
        e1 = mathrow(-0.55, ("Eₐ[V]", ADJUSTED), "=", ("Eₐ[U]", RAW), "−",
                     ("Eₐ[Dₘ]", FORECAST), size=59)
        role_labels = VGroup(
            label("Observed contrast", -2.98, 1.07, 29, RAW),
            label("Forecast contrast", 2.98, 1.07, 29, FORECAST),
        )
        self.play(
            *(FadeOut(obj) for obj in (ask, target, raw, raw_label, pred, pred_label, expr)),
            run_time=0.26,
        )
        self.play(
            raw_mean.animate.move_to(p(-2.98, 0.52)),
            pred_mean.animate.move_to(p(2.98, 0.52)),
            FadeIn(e1), FadeIn(role_labels), run_time=0.49,
        )
        self.at("proof", 1)
        self.play(Indicate(raw_mean, color=TRUTH, scale_factor=1.05), run_time=0.86)
        e2 = mathrow(-1.53, "=", ("Δ", TRUTH), "−", ("0", FORECAST), "=",
                     ("Δ", TRUTH), size=59)
        self.show(e2[:2], duration=0.31)
        self.at("proof", 2)
        self.play(Indicate(pred_mean, color=FORECAST, scale_factor=1.05), run_time=0.46)
        self.show(e2[2:4], duration=0.29)
        self.show(e2[4:], duration=0.35)
        self.mark("proof-same-target")

        self.at("fixed")
        eb = mathrow(0.22, ("Vᵦ", ADJUSTED), "=", ("U", RAW), "−", ("b Dₘ", FORECAST), size=71)
        fb = label("Fixed score and fixed multiplier across assignments", 0, -0.68, 36, FORECAST)
        self.play(
            *(FadeOut(x) for x in (raw_mean, pred_mean, role_labels, e1, e2)), run_time=0.28,
        )
        self.show(eb, fb, duration=0.38)
        self.mark("fixed-score-fixed-coefficient")

        self.at("boundary")
        boundary = label("Fitted regressions need their own justification", 0, -1.44, 35, MUTED)
        self.show(boundary)
        self.mark("scope-of-exact-proof")
        self.at("next")
        self.swap(boundary, question("Same target. Which estimator varies less?"))
        self.mark("precision-question")


class ExactEnumeration(NarratedScene):
    number = "08"

    def chapter(self):
        people = trial()
        rows = [row for pair in pair_allocations(enumerate_assignments(people)) for row in pair]
        truth = average_effect(people)
        self.add(header("All six possible experiments", HGB_CONTEXT))
        world_title = label("Synthetic world  /  Both potential outcomes known by construction", 0, 2.02, 33, MUTED)
        world_head = VGroup(
            label("Patient", -4.16, 1.40, 34),
            label("Baseline", -1.81, 1.40, 34, FORECAST),
            label("Under control", 0.88, 1.40, 32, CONTROL),
            label("Under treatment", 4.43, 1.40, 32, TREATMENT),
        )
        table = VGroup()
        for person, y in zip(people, (0.86, 0.31, -0.24, -0.79)):
            table.add(VGroup(
                box(0, y, 11.1, 0.48, radius=0.08),
                label(person.id, -4.16, y, 33, bold=True),
                label(fmt(person.baseline), -1.81, y, 35, FORECAST),
                label(fmt(person.y0), 0.88, y, 35, CONTROL),
                label(fmt(person.y1), 4.43, y, 35, TREATMENT),
            ))
        self.show(world_title, world_head, table)
        self.mark("omniscient-potential-outcomes")

        self.at("truth")
        target = label(f"True average assignment effect  {fmt(truth, signed=True)} g/dL", 0, -1.51, 43, TRUTH)
        self.show(target)
        self.mark("known-synthetic-truth")
        self.at("question")
        ask = question("Will adjustment bring every estimate closer to the truth?", y=-1.94)
        self.play(FadeOut(target), FadeIn(ask), run_time=0.44)
        self.mark("enumeration-question")

        self.at("ab")
        self.play(FadeOut(world_title), FadeOut(world_head), FadeOut(table), FadeOut(ask), run_time=0.40)
        ax = DifferenceAxis(-0.5, 2.5, (-0.5, 0, 0.5, 1, 1.5, 2, 2.5), -1.44,
                            left=-3.68, right=6.15, caption="Estimated effect (g/dL)")
        lanes = (-0.64, -1.15)
        truth_x = ax.x(truth)
        plot = VGroup(
            ax,
            label("Unadjusted", LEFT_EDGE, lanes[0], 31, RAW, align="left", bold=True),
            label("Adjusted", LEFT_EDGE, lanes[1], 31, ADJUSTED, align="left", bold=True),
            line(ax.left, lanes[0], ax.right, lanes[0], BORDER),
            line(ax.left, lanes[1], ax.right, lanes[1], BORDER),
            line(truth_x, -1.36, truth_x, -0.29, TRUTH, 2.8, dashed=True),
            label(f"True effect {fmt(truth)}", -0.18, -0.32, 30, TRUTH, align="right"),
            line(-0.08, -0.32, truth_x, -0.32, TRUTH, 2, dashed=True),
        )
        left_slots = (-5.51, -4.01, -2.35, -0.85)
        cards_y = 1.21
        captions = VGroup(
            label("■  Treatment", -4.76, 1.96, 31, TREATMENT, bold=True),
            label("○  Control", -1.60, 1.96, 31, CONTROL, bold=True),
            label("Cards show observed follow-up", -3.17, 0.49, 31, MUTED),
        )
        columns = (0.86, 2.65, 4.12, 5.58)
        headings = VGroup(*(
            label(word, x, 2.03, 30, color, bold=True)
            for x, word, color in zip(columns, ("Treated", "Forecast", "Raw", "Adjusted"), (INK, FORECAST, RAW, ADJUSTED))
        ))
        self.show(captions, headings, plot)
        cards = {}
        for person, x in zip(people, left_slots):
            cards[person.id] = VGroup(
                box(x, cards_y, 1.32, 0.88),
                label(person.id, x, cards_y + 0.24, 30, bold=True),
            )
        self.show(*cards.values())
        previous_outcomes, dots, row_labels, cell_surfaces = None, [], [], []
        counts = [Counter(), Counter()]

        for index, (key, allocation) in enumerate(zip(("ab", "cd", "ac", "bd", "ad", "bc"), rows)):
            if index:
                self.at(key)
                self.play(FadeOut(previous_outcomes), run_time=0.27)
                slots = dict(zip(allocation.treated + allocation.control, (p(x, cards_y) for x in left_slots)))
                move_cards(self, cards, slots, arc=0.52)
            previous_outcomes = VGroup(*(
                label(fmt(value), cards[patient].get_x(), cards_y - 0.17, 37, RAW)
                for patient, value in allocation.observed.items()
            ))
            self.show(previous_outcomes, duration=0.32)
            row_y = 1.66 - index * 0.351
            surface = box(3.16, row_y, 6.24, 0.328, radius=0.055)
            cells = VGroup(
                label("".join(allocation.treated), columns[0], row_y, 31, bold=True),
                label(fmt(allocation.d, signed=True), columns[1], row_y, 32, FORECAST),
                label(fmt(allocation.u, signed=True), columns[2], row_y, 32, RAW),
                label(fmt(allocation.v, signed=True), columns[3], row_y, 32, ADJUSTED),
            )
            self.show(surface, cells[0], duration=0.28)
            self.at(key, 1)
            self.show(cells[1], cells[2], duration=0.32)
            pair_dots = VGroup()
            for lane_index, value in enumerate((allocation.u, allocation.v)):
                y = lanes[lane_index] + 0.24 * counts[lane_index][value]
                pair_dots.add(marker(("raw", "adjusted")[lane_index], ax.x(value), y, 0.085))
                counts[lane_index][value] += 1
            self.show(pair_dots[0], duration=0.28)
            if len(self.beats[key]["cues"]) > 2:
                self.at(key, 2)
            self.show(cells[3], pair_dots[1], duration=0.39)
            dots.append(pair_dots)
            row_labels.append(cells)
            cell_surfaces.append(surface)
            self.mark("allocation-" + key.upper())

        self.at("spread")
        raw_values = [row.u for row in rows]
        adj_values = [row.v for row in rows]
        spread = VGroup(
            label("Six allocations  /  1/6 each", -3.20, 1.89, 31, MUTED),
            label(f"Both means {fmt(mean(raw_values))} g/dL", -3.20, 1.25, 38, TRUTH, bold=True),
            label("Assignment SD (g/dL)", -3.20, 0.67, 31, MUTED),
            label(f"{fmt(sqrt(variance(raw_values)), 2)} raw", -4.83, 0.10, 34, RAW),
            label(f"{fmt(sqrt(variance(adj_values)), 2)} adjusted", -1.88, 0.10, 34, ADJUSTED),
        )
        self.play(FadeOut(captions), FadeOut(previous_outcomes), *(FadeOut(card) for card in cards.values()),
                  run_time=0.28)
        self.show(spread[0:2], duration=0.34)
        self.at("spread", 1)
        self.show(spread[2:])
        self.mark("enumerated-sampling-spread")

        self.at("worse")
        for index in (2, 3):
            self.play(cell_surfaces[index].animate.set_stroke(FORECAST, width=3.0),
                      Indicate(dots[index], color=FORECAST, scale_factor=1.12), run_time=0.65)
        comparison = VGroup(
            label("AC and BD moved farther", -3.19, 1.69, 36, FORECAST, bold=True),
            label("Absolute error (g/dL)", -3.19, 1.04, 32, MUTED),
            label(f"{fmt(abs(rows[2].u - truth))} raw    →    {fmt(abs(rows[2].v - truth))} adjusted",
                  -3.19, 0.43, 35, INK),
        )
        self.play(FadeOut(spread), run_time=0.27)
        self.show(comparison, duration=0.34)
        self.mark("two-assignments-worse")
        self.at("worse", 2)
        counts_text = label("2 closer  /  2 farther  /  2 unchanged", -3.19, -0.08, 30, MUTED)
        self.show(counts_text)
        self.at("next")
        end = label("Same center\nTighter spread", -3.20, 1.24, 43, ADJUSTED, bold=True)
        self.play(FadeOut(comparison), FadeOut(counts_text), run_time=0.27)
        self.show(end, duration=0.34)
        self.mark("precision-is-a-design-property")
