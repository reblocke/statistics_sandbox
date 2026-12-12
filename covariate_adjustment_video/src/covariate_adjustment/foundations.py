"""From a clinical baseline measurement to the geometry of precision."""

from manim import Dot, FadeIn, FadeOut, Rectangle, Transform, TransformFromCopy, VGroup

from covariate_adjustment.central import HGB_CONTEXT, baseline_cards, forecast_means, move_cards
from covariate_adjustment.statistics import evaluate, repeated_example, stability_vignette, trial
from covariate_adjustment.style import (
    ADJUSTED, BORDER, CONTROL, FORECAST, INK, LEFT_EDGE, MUTED, RAW, TREATMENT, TRUTH,
    NarratedScene, arm_panels, arrow, assignment_slots, box, fmt, header, label, line,
    marker, mathrow, p, question,
)


def node(words, x, y, width, color=INK):
    title = label(words, x, y, 29, color, bold=True)
    if title.width > width - 0.22:
        title.scale_to_fit_width(width - 0.22)
    return VGroup(box(x, y, width, 0.55, border=color), title)


def timeline(y, include_baseline):
    enroll = node("Enroll", -5.53, y, 1.49)
    randomize = node("Randomize", -0.76, y, 2.12)
    followup = node("Follow-up Hgb", 4.97, y, 2.74)
    branch = VGroup(
        node("■ Red cells", 2.06, y + 0.34, 2.54, TREATMENT),
        node("○ Control", 2.06, y - 0.34, 2.54, CONTROL),
        arrow(0.31, y + 0.10, 0.77, y + 0.34, TREATMENT, 2.5),
        arrow(0.31, y - 0.10, 0.77, y - 0.34, CONTROL, 2.5),
        arrow(3.34, y + 0.34, 3.57, y + 0.09, TREATMENT, 2.5),
        arrow(3.34, y - 0.34, 3.57, y - 0.09, CONTROL, 2.5),
    )
    if include_baseline:
        baseline = node("Baseline Hgb", -3.19, y, 2.30, FORECAST)
        before = VGroup(arrow(-4.76, y, -4.37, y, MUTED, 2.5), arrow(-2.01, y, -1.86, y, FORECAST, 2.5))
    else:
        baseline = VGroup()
        before = arrow(-4.76, y, -1.86, y, MUTED, 2.5)
    return VGroup(enroll, randomize, followup, branch, before, baseline)


class BaselineHemoglobin(NarratedScene):
    number = "01"

    def chapter(self):
        self.add(header(
            "Which measurements would you collect?",
            "Hypothetical experiment  /  Stable, nonbleeding adults",
        ))
        first = timeline(1.33, False)
        first_label = label("Measure follow-up", LEFT_EDGE, 2.02, 33, MUTED, align="left")
        self.show(first_label, first[0], first[1], first[4])
        self.at("followup")
        self.show(first[3])
        self.at("followup", 1)
        self.show(first[2])
        self.mark("two-randomized-arms-and-follow-up")

        self.at("question")
        ask = question("What would you measure before randomization?")
        self.show(ask)
        self.mark("baseline-question")

        self.at("baseline")
        second = timeline(-0.36, True)
        second_label = label("Measure baseline and follow-up", LEFT_EDGE, 0.40, 33, FORECAST, align="left")
        self.play(FadeOut(ask), FadeIn(second_label), *(FadeIn(x) for x in second), run_time=0.60)
        self.mark("baseline-added-before-randomization")
        self.at("next")
        keep = second[-1].copy()
        self.add(keep)
        self.play(FadeOut(first), FadeOut(first_label), FadeOut(second), FadeOut(second_label), run_time=0.28)
        self.play(keep.animate.move_to(p(0, 0.45)), run_time=0.44)
        self.mark("baseline-handoff")


HGB_LOW = 6.75
HGB_HIGH = 8.75
HEIGHT_MIN = -1.44
HEIGHT_MAX = 1.52


def level(value, low, high):
    return HEIGHT_MIN + (HEIGHT_MAX - HEIGHT_MIN) * (float(value) - low) / (high - low)


def vertical_axis(x, far, low, high, ticks):
    return VGroup(
        line(x, HEIGHT_MIN, x, HEIGHT_MAX, MUTED, 2),
        *(VGroup(
            line(x - 0.065, level(tick, low, high), x, level(tick, low, high), MUTED, 2),
            line(x, level(tick, low, high), far, level(tick, low, high),
                 MUTED if tick == 0 else BORDER, 2, dashed=tick == 0),
            label(fmt(tick), x - 0.15, level(tick, low, high), 29, MUTED, align="right"),
        ) for tick in ticks)
    )


class Variation(NarratedScene):
    number = "02"

    def chapter(self):
        values = stability_vignette()
        title = header("Variability and predictability", "Separate stability vignette  /  No intervention")
        first_axis = vertical_axis(-5.31, 4.82, HGB_LOW, HGB_HIGH, (7, 7.5, 8, 8.5))
        first_title = label("Hemoglobin (g/dL)", -6.10, 2.05, 33, MUTED, align="left")
        end_x, start_x = 3.45, -2.02
        end_label = label("Follow-up", end_x, 1.76, 34, RAW, bold=True)
        raw_dots = VGroup(*(
            marker("raw", end_x, level(item.followup, HGB_LOW, HGB_HIGH)) for item in values
        ))
        raw_values = VGroup(*(
            label(fmt(item.followup, 2), end_x + 0.26, dot.get_y(), 31, RAW, align="left")
            for item, dot in zip(values, raw_dots)
        ))
        self.add(title, first_axis, first_title, end_label)
        self.at("values", 1)
        self.show(raw_dots, raw_values)
        self.mark("four-original-follow-up-values")

        self.at("question")
        ask = question("Would an earlier measurement help you predict these values?")
        self.show(ask)
        self.mark("predictability-question")

        self.at("connect")
        starts = VGroup(*(
            marker("forecast", start_x, level(item.baseline, HGB_LOW, HGB_HIGH)) for item in values
        ))
        start_label = label("Baseline", start_x, 1.76, 34, FORECAST, bold=True)
        start_values = VGroup(*(
            label(fmt(item.baseline), start_x - 0.25, dot.get_y(), 31, FORECAST, align="right")
            for item, dot in zip(values, starts)
        ))
        links = VGroup(*(
            line(start_x + 0.08, a.get_y(), end_x - 0.08, b.get_y(), FORECAST, 2.5, dashed=True)
            for a, b in zip(starts, raw_dots)
        ))
        self.play(FadeOut(ask), FadeIn(starts), FadeIn(start_label), FadeIn(start_values), run_time=0.45)
        self.grow(*links, duration=0.72)
        self.mark("same-patients-linked")

        self.at("subtract")
        left_axis = vertical_axis(-5.38, -0.58, HGB_LOW, HGB_HIGH, (7, 7.5, 8, 8.5))
        right_axis = vertical_axis(1.03, 6.12, -1, 1, (-0.5, 0, 0.5))
        left_title = label("Observed Hgb (g/dL)", -3.14, 2.04, 34, RAW, bold=True)
        right_title = label("Observed minus baseline (g/dL)", 3.36, 2.04, 32, ADJUSTED, bold=True)
        move_raw = VGroup(*(dot.copy().set_x(-3.43) for dot in raw_dots))
        move_values = VGroup(*(
            label(fmt(item.followup, 2), -3.16, dot.get_y(), 31, RAW, align="left")
            for item, dot in zip(values, move_raw)
        ))
        self.play(
            *(FadeOut(x) for x in (first_axis, first_title, end_label, starts, start_label, start_values, links, raw_values)),
            Transform(raw_dots, move_raw),
            FadeIn(left_axis), FadeIn(left_title), FadeIn(move_values),
            run_time=0.66,
        )
        self.at("subtract", 1)
        self.show(right_axis, right_title)
        residual_dots = VGroup(*(
            marker("adjusted", x, level(item.residual, -1, 1), 0.072)
            for item, x in zip(values, (2.04, 3.21, 4.38, 5.55))
        ))
        residual_labels = VGroup(*(
            label(fmt(item.residual, 2, signed=True), dot.get_x(), dot.get_y() + 0.42, 29, ADJUSTED)
            for item, dot in zip(values, residual_dots)
        ))
        self.play(*(TransformFromCopy(a, b) for a, b in zip(raw_dots, residual_dots)), run_time=1.10)
        self.show(residual_labels)
        self.at("subtract", 2)
        scale = label("Both vertical spans are 2 g/dL", 0, -1.94, 31, MUTED)
        self.show(scale)
        self.mark("absolute-and-residual-same-scale")

        self.at("lesson")
        takeaway = label("Baseline information can account for outcome variation", 0, -1.94, 33, FORECAST)
        self.play(FadeOut(scale), run_time=0.25)
        self.show(takeaway)
        self.mark("outcome-variation-takeaway")
        self.at("next")
        new_title = header("Four patients in the randomized trial", HGB_CONTEXT)
        self.play(*(FadeOut(x) for x in (
            title, left_axis, left_title, raw_dots, move_values, right_axis, right_title,
            residual_dots, residual_labels, takeaway,
        )), run_time=0.33)
        self.show(new_title, *baseline_cards(trial()).values())
        self.mark("new-trial-cohort")


class FairRandomization(NarratedScene):
    number = "03"

    def chapter(self):
        people = trial()
        cards = baseline_cards(people)
        panels = arm_panels()
        panels_start = VGroup(*panels).shift(p(0, -0.82))
        self.add(header("A fair assignment can produce unequal groups", HGB_CONTEXT), *cards.values())
        self.at("cohort", 1)
        self.show(panels_start)
        rules = label("Two per arm  /  Every treatment pair equally likely", 0, -1.13, 34, MUTED)
        self.show(rules)
        self.mark("fixed-cohort-and-design")

        self.at("first")
        first = evaluate(people, "AB")
        self.play(panels_start.animate.shift(p(0, 0.82)), FadeOut(rules), run_time=0.40)
        move_cards(self, cards, assignment_slots(panels, first))
        self.at("first", 1)
        means = forecast_means(first)
        for part, arm_mean in zip(means, first.score_means):
            part.become(label(f"Baseline mean  {fmt(arm_mean, 2)}", part.get_x(), part.get_y(), 34, FORECAST))
        self.show(means)
        self.at("first", 2)

        def difference(row):
            return mathrow(-0.54, "Treatment − control", "=", (fmt(row.d, signed=True), FORECAST), size=46)

        result = difference(first)
        self.show(result)
        self.mark("AB-lower-starting-mean")

        self.at("question")
        ask = question("Has randomization failed?")
        self.show(ask)
        self.mark("randomization-question")

        def reassign(ids):
            nonlocal means, result
            row = evaluate(people, ids)
            self.play(FadeOut(means), FadeOut(result), run_time=0.28)
            move_cards(self, cards, assignment_slots(panels, row))
            means = VGroup(*(
                label(f"Baseline mean  {fmt(value, 2)}", panel.x, 0.24, 34, FORECAST)
                for panel, value in zip(panels, row.score_means)
            ))
            result = difference(row)
            self.show(means, result)

        self.at("balanced")
        self.play(FadeOut(ask), run_time=0.25)
        reassign("AD")
        self.mark("AD-equal-means")
        self.at("reverse")
        reassign("CD")
        self.mark("CD-higher-starting-mean")
        self.at("return")
        reassign("AB")
        self.at("return", 1)
        lesson = label("A fair design can produce baseline imbalance", 0, -1.57, 36, INK)
        self.show(lesson)
        self.mark("AB-restored-for-forecast")
        self.at("next")
        self.play(FadeOut(lesson), FadeOut(result), run_time=0.42)


def scatter_plot(left, right, bottom=-1.26, top=1.10):
    def place(x, y):
        return p(left + (x + 3.25) / 6.5 * (right - left),
                 bottom + (y + 2.38) / 4.76 * (top - bottom))

    axes = [
        line(left, bottom, right, bottom, MUTED),
        line(left, bottom, left, top, MUTED),
    ]
    for y in (-2, 0, 2):
        h = place(0, y)[1]
        axes.extend((line(left, h, right, h, MUTED if y == 0 else BORDER, 2, dashed=(y == 0)),
                     label(fmt(y, 0), left - 0.13, h, 27, MUTED, align="right")))
    for x in (-3, 0, 3):
        loc = place(x, 0)[0]
        axes.extend((line(loc, bottom - 0.07, loc, bottom + 0.07, MUTED),
                     label(fmt(x, 0), loc, bottom - 0.26, 27, MUTED)))
    return VGroup(*axes), place


class PrognosisPrecision(NarratedScene):
    number = "07"

    def chapter(self):
        example = repeated_example()
        self.add(header("When does prognosis improve precision?", "Synthetic illustration  /  Treatment-effect precision"))
        choice = VGroup(
            node("Baseline Hgb", 3.25, 0.98, 4.76, FORECAST),
            node("Random chart number", -3.25, 0.98, 4.76, MUTED),
            label("Forecast of follow-up", 3.25, 0.20, 34, FORECAST),
            label("Fixed before assignment", -3.25, 0.20, 34, MUTED),
        )
        self.show(choice[0], choice[2])
        self.at("scores", 1)
        self.show(choice[1], choice[3])
        self.mark("two-fixed-inputs")
        self.at("question")
        ask = question("Would either baseline contrast improve precision?")
        self.show(ask)
        self.mark("precision-question")

        self.at("scatter")
        left, place_left = scatter_plot(-5.79, -0.53)
        right, place_right = scatter_plot(0.69, 5.99)
        title_left = label("Chart number", -3.16, 1.59, 36, INK, bold=True)
        title_right = label("Hgb forecast", 3.33, 1.59, 36, FORECAST, bold=True)
        y_label = label("Raw estimate minus true effect (g/dL)", 0, 2.10, 32, MUTED)
        x_label = label("Baseline imbalance (standard deviations across assignments)", 0, -2.02, 31, MUTED)

        def points(series, place, coefficient=0, color=RAW):
            return VGroup(*(
                Dot(place(x, y - coefficient * x), radius=0.041, color=color).set_opacity(0.70)
                for x, y in series.points
            ))

        left_points = points(example.independent, place_left)
        right_points = points(example.predictive, place_right)
        self.play(FadeOut(choice), FadeOut(ask), run_time=0.30)
        self.show(left, right, title_left, title_right, y_label, x_label)
        self.at("scatter", 1)
        self.show(left_points, right_points, duration=0.80)
        self.mark("exact-252-allocation-clouds")

        self.at("chart", 2)
        chart_cov = label(f"Covariance {fmt(example.independent.covariance, 2)}", -3.14, 1.20, 28, MUTED)
        self.show(chart_cov)
        self.mark("zero-covariance-chart-number")

        self.at("prognosis")
        b = example.predictive.oracle_b
        right_cov = label(f"Covariance {fmt(example.predictive.covariance, 2, signed=True)} g/dL", 3.33, 1.20, 28, FORECAST)
        edge = 2.36 / b
        low, high = place_right(-edge, -b * edge), place_right(edge, b * edge)
        fit = line(low[0], low[1], high[0], high[1], FORECAST, 3.3, dashed=True)
        self.grow(fit, duration=0.55)
        self.show(right_cov)
        self.mark("forecast-tracks-error")

        self.at("correction")
        selected = sorted(example.predictive.points)
        trace = VGroup()
        for index, (x, y) in enumerate((selected[-1], selected[0])):
            if index:
                self.at("correction", 2)
            else:
                self.at("correction", 1)
            start, end = place_right(x, y), place_right(x, y - b * x)
            step = arrow(start[0], start[1], end[0], end[1], ADJUSTED, 4.3)
            emphasis = marker("raw", start[0], start[1], 0.075)
            trace.add(VGroup(step, emphasis))
            self.show(emphasis, duration=0.20)
            self.grow(step, duration=0.61)
        self.mark("opposite-signed-corrections")
        adjusted_dots = points(example.predictive, place_right, b, ADJUSTED)
        adjusted_title = label("Adjusted with forecast", 3.33, 1.59, 34, ADJUSTED, bold=True)
        oracle_note = label(f"Oracle scale {fmt(b, 2)} g/dL per SD", 3.33, 1.20, 28, ADJUSTED)
        new_y_label = label("Estimation error (g/dL)", 0, 2.10, 32, MUTED)
        self.play(FadeOut(fit), FadeOut(right_cov), FadeOut(title_right), FadeOut(y_label), run_time=0.26)
        self.play(Transform(right_points, adjusted_dots), FadeOut(trace),
                  FadeIn(adjusted_title), FadeIn(oracle_note), FadeIn(new_y_label), run_time=0.82)
        self.mark("forecast-removes-predictable-error")

        self.at("variance", offset=1.20)
        self.play(*(FadeOut(obj) for obj in (
            left, right, new_y_label, x_label, title_left, adjusted_title,
            left_points, right_points, chart_cov, oracle_note,
        )), run_time=0.37)
        variance_label = label("Variance across assignments (g/dL)²", 0, 2.07, 35, MUTED)
        self.show(variance_label)
        cases = (
            ("No correction", example.predictive.variance_at(0), RAW),
            ("Forecast at oracle scale", example.predictive.variance_at(b), ADJUSTED),
            ("Forecast at triple scale", example.predictive.variance_at(3 * b), FORECAST),
            ("Chart at forecast scale", example.independent.variance_at(b), CONTROL),
        )
        start = -0.51
        bar_factor = 1.62
        for index, ((name, var, color), y) in enumerate(zip(cases, (1.35, 0.52, -0.31, -1.14))):
            if index >= 2:
                self.at("variance", index - 1)
            width = bar_factor * var
            bar = Rectangle(width=width, height=0.23, stroke_width=0, fill_color=color, fill_opacity=1)
            bar.move_to(p(start + width / 2, y))
            self.show(
                label(name, LEFT_EDGE, y, 31, color, align="left"),
                line(start, y - 0.20, start, y + 0.20, MUTED),
                bar, label(fmt(var, 3), start + width + 0.18, y, 31, color, align="left"),
                duration=0.36,
            )
        self.mark("variance-gains-and-losses")
        self.at("next")
        note = label("Best scale known here because every assignment is visible", 0, -1.98, 31, MUTED)
        self.show(note)
        self.mark("oracle-scaling-and-return")
