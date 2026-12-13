"""Follow each balanced assignment from its patients to its estimate on one scale."""

from collections import Counter
from math import dist, sqrt

from manim import (
    FadeIn, FadeOut, Indicate, LaggedStart, ReplacementTransform, Transform, TransformFromCopy, VGroup,
)

from covariate_adjustment.statistics import average_effect, enumerate_assignments, mean, trial, variance
from covariate_adjustment.style import (
    ADJUSTED, BG, CONTROL, FORECAST, INK, LEFT_EDGE, MUTED, RAW, RIGHT_EDGE, TREATMENT, TRUTH,
    DifferenceAxis, NarratedScene, arrow, box, fmt, header, label, line, marker, mathrow, p,
)


class AssignmentPlot:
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


def pair_badge(pair, index):
    x, y = -2.98 + 1.61 * index, 1.97
    return VGroup(
        box(x, y, 1.13, 0.56, border=TREATMENT, fill=BG, radius=0.09),
        label(pair[0], x - 0.19, y, 30, TREATMENT, bold=True),
        label(pair[1], x + 0.19, y, 30, TREATMENT, bold=True),
    )


class ExactEnumeration(NarratedScene):
    number = "04"

    def chapter(self):
        people = trial()
        truth = average_effect(people)
        rows = enumerate_assignments(people)
        pairs = {"".join(row.treated): row for row in rows}
        ab, ac = pairs["AB"], pairs["AC"]
        self.add(header(self.timeline["title"], "Same four patients  /  Two assigned to transfusion"))

        card_x = (-2.58, 0, 2.58, 5.16)
        frames = VGroup(*(box(x, 0.65, 2.03, 2.63) for x in card_x))
        names = {patient.id: label(patient.id, x, 1.50, 39, INK, bold=True)
                 for x, patient in zip(card_x, people)}
        headings = VGroup(label("○  Usual care", LEFT_EDGE, 0.58, 29, CONTROL, align="left"),
                          label("■  Transfusion", LEFT_EDGE, -0.25, 29, TREATMENT, align="left"))
        units = label("Follow-up hemoglobin (g/dL)", 0, -1.37, 34, MUTED)
        usual = [label(fmt(patient.y0), x, 0.58, 42, CONTROL) for x, patient in zip(card_x, people)]
        treated = [label(fmt(patient.y1), x, -0.25, 42, TREATMENT) for x, patient in zip(card_x, people)]
        self.add(frames, *names.values(), headings, units)
        self.at("world")
        self.show(*usual, *treated)
        self.mark("potential-outcomes-both-values")
        self.at("world", 1)
        effect = mathrow(-1.38, "Each patient's effect", (fmt(truth, signed=True) + " g/dL", TRUTH), size=42)
        self.swap(units, effect)
        self.mark("potential-outcomes-true-effect")

        self.at("assigned")
        self.play(*(Indicate(names[patient], color=TREATMENT) for patient in ab.treated), run_time=0.70)
        self.at("assigned", 1)
        observed, hidden = [], []
        for i, patient in enumerate(people):
            measured, missing = (treated[i], usual[i]) if patient.id in ab.treated else (usual[i], treated[i])
            observed.append(measured)
            hidden.append(missing)
        observed_units = label("Observed follow-up hemoglobin (g/dL)", 0, -1.37, 34, MUTED)
        self.play(*(FadeOut(value) for value in hidden), FadeOut(effect), FadeIn(observed_units),
                  run_time=0.43)
        self.mark("one-outcome-observed-per-patient")

        plot = AssignmentPlot(truth)
        raw, adjusted = plot.points(rows, adjusted=False), plot.points(rows, adjusted=True)
        badges = {pair: pair_badge(pair, i) for i, pair in enumerate(pairs)}
        pair_title = label("Treated pair", LEFT_EDGE, 1.97, 32, MUTED, align="left")
        self.at("assigned", 2)
        self.play(FadeOut(frames), FadeOut(headings), *(FadeOut(value) for value in observed),
                  *(FadeOut(names[patient]) for patient in ab.control),
                  *(ReplacementTransform(names[patient], badges["AB"][i + 1])
                    for i, patient in enumerate(ab.treated)),
                  FadeIn(badges["AB"][0]), FadeIn(pair_title), FadeIn(plot.guide),
                  FadeOut(observed_units), FadeIn(plot.truth), run_time=0.85)
        self.add(badges["AB"], plot.truth)
        self.mark("known-effect-reference-line")

        ab_raw = dot_value(raw["AB"], ab.u, above=True)
        ab_adjusted = dot_value(adjusted["AB"], ab.v, above=False)
        ab_path = trajectory(raw["AB"], adjusted["AB"])
        treated_mean, control_mean = ab.outcome_means
        ab_observed = label(f"{fmt(treated_mean, 2)} − {fmt(control_mean, 2)} = {fmt(ab.u, 2)} g/dL",
                            RIGHT_EDGE, 1.97, 32, RAW, align="right")
        ab_forecast = label(f"Forecast gap  {fmt(ab.d)}", RIGHT_EDGE, 1.97, 32, FORECAST, align="right")
        self.at("ab")
        self.play(TransformFromCopy(badges["AB"], raw["AB"]), FadeIn(ab_raw), FadeIn(ab_observed),
                  run_time=0.66)
        self.mark("ab-unadjusted")
        self.at("ab", 1)
        self.swap(ab_observed, ab_forecast)
        self.at("ab", 2)
        self.play(TransformFromCopy(raw["AB"], adjusted["AB"]), FadeIn(ab_path), run_time=0.86)
        self.show(ab_adjusted, duration=0.24)
        self.mark("ab-adjusted-closer")

        ac_raw = dot_value(raw["AC"], ac.u, above=True).shift(p(-0.20, 0))
        ac_adjusted = dot_value(adjusted["AC"], ac.v, above=False)
        ac_path = trajectory(raw["AC"], adjusted["AC"])
        ac_forecast = label(f"Forecast gap  {fmt(ac.d)}", RIGHT_EDGE, 1.97, 32, FORECAST, align="right")
        old_error, new_error = abs(ac.u - truth), abs(ac.v - truth)
        error = label(f"Distance from truth  {fmt(old_error)} to {fmt(new_error)}", RIGHT_EDGE, 1.97, 32,
                      FORECAST, align="right")
        self.at("ac")
        self.play(*(FadeOut(obj) for obj in (ab_raw, ab_adjusted, ab_path, ab_forecast)),
                  *(obj.animate.set_opacity(0.27) for obj in (badges["AB"], raw["AB"], adjusted["AB"])),
                  FadeIn(badges["AC"]), run_time=0.35)
        self.play(TransformFromCopy(badges["AC"], raw["AC"]), FadeIn(ac_raw), run_time=0.67)
        self.mark("ac-unadjusted")
        self.at("ac", 1)
        self.show(ac_forecast)
        self.at("ac", 2)
        self.play(TransformFromCopy(raw["AC"], adjusted["AC"]), FadeIn(ac_path), run_time=0.92)
        self.show(ac_adjusted, duration=0.23)
        self.mark("ac-adjusted-farther")
        self.at("ac", 3)
        self.swap(ac_forecast, error)
        self.mark("ac-absolute-error-grows")

        remaining = [key for key in pairs if key not in {"AB", "AC"}]
        all_pairs_title = label("Treated pairs", LEFT_EDGE, 1.97, 32, MUTED, align="left")
        self.at("six")
        self.play(*(FadeOut(obj) for obj in (ac_raw, ac_adjusted, ac_path, error)),
                  ReplacementTransform(pair_title, all_pairs_title),
                  *(obj.animate.set_opacity(1) for obj in (badges["AB"], raw["AB"], adjusted["AB"])),
                  *(FadeIn(badges[key]) for key in remaining), run_time=0.42)
        self.play(LaggedStart(*(TransformFromCopy(badges[key], raw[key]) for key in remaining),
                              lag_ratio=0.28), run_time=1.05)
        self.at("six", 1)
        self.play(LaggedStart(*(TransformFromCopy(raw[key], adjusted[key]) for key in remaining),
                              lag_ratio=0.24), run_time=1.02)
        self.mark("six-equally-weighted-assignments")
        self.at("six", 2)
        tied = [key for key, row in pairs.items() if row.d == 0]
        self.play(*(Indicate(obj, color=TRUTH, scale_factor=1.2)
                    for key in tied for obj in (badges[key], raw[key], adjusted[key])), run_time=0.67)
        self.mark("stacked-tied-assignments")

        errors = [(abs(row.u - truth), abs(row.v - truth)) for row in rows]
        closer = sum(after < before for before, after in errors)
        farther = sum(after > before for before, after in errors)
        unchanged = len(rows) - closer - farther
        counts = label(f"{closer} closer    ·    {farther} farther    ·    {unchanged} unchanged",
                       0, 1.97, 34, INK)
        self.at("spread")
        self.play(*(FadeOut(badge) for badge in badges.values()), FadeOut(all_pairs_title), FadeIn(counts),
                  run_time=0.45)
        extremes = (min(pairs, key=lambda key: pairs[key].u), max(pairs, key=lambda key: pairs[key].u))
        paths = VGroup(*(trajectory(raw[key], adjusted[key]) for key in extremes))
        tips = VGroup(*(label(f"{key} started {direction}", raw[key].get_x(), plot.raw_y + 0.43, 28, FORECAST)
                        for key, direction in zip(extremes, ("lower", "higher"))))
        self.at("spread", 1)
        self.show(tips, duration=0.26)
        self.grow(*paths)
        self.mark("forecast-imbalance-explains-extremes")
        self.at("spread", 2)
        center = label(f"Both averages  {fmt(mean(row.u for row in rows), signed=True)} g/dL",
                       LEFT_EDGE, 1.97, 35, TRUTH, align="left", bold=True)
        self.play(FadeOut(tips), FadeOut(paths), FadeOut(counts), FadeIn(center), run_time=0.46)
        self.mark("both-means-at-truth")
        self.at("spread", 3)
        self.show(plot.sd((row.u for row in rows), adjusted=False))
        self.mark("unadjusted-standard-deviation")
        self.at("spread", 4)
        adjusted_sd = plot.sd((row.v for row in rows), adjusted=True)
        self.show(adjusted_sd)
        self.mark("standard-deviations-on-common-scale")

        triple = enumerate_assignments(people, b=3)
        tripled = plot.points(triple, adjusted=True)
        triple_rule = label("Subtract 3 × the forecast gap", RIGHT_EDGE, 1.97, 32, FORECAST, align="right")
        self.at("triple")
        self.play(FadeOut(adjusted_sd), FadeIn(triple_rule), run_time=0.26)
        self.play(*(Transform(adjusted[key], tripled[key]) for key in pairs), run_time=1.36)
        self.mark("triple-correction")
        self.at("triple", 1)
        self.show(plot.sd((row.v for row in triple), adjusted=True))
        self.mark("triple-standard-deviation")
