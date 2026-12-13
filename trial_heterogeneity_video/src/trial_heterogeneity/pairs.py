"""The individual trial verdicts and the direct comparisons they can obscure."""

from manim import Create, FadeIn, FadeOut, ReplacementTransform, Transform, VGroup, linear

from trial_heterogeneity.journal_club import verdict_pair
from trial_heterogeneity.model import AXES, TRIALS, Estimate, Z
from trial_heterogeneity.style import (
    AMBER, CONTRAST_TICKS, INK, LEFT, MUTED, RAW, RIGHT, DifferenceAxis, ForestPlot,
    ForestRow, NarratedScene, arrow, ci_path, fmt, label, mortality_axis, rule,
)


ROWS = (2.40, 1.48)
PLOT_LEFT, PLOT_RIGHT = -4.65, 3.19
READOUT_LEFT = 3.57
CONTRAST_Y = -.94


def study_scale():
    axis = mortality_axis(y=.61, left=PLOT_LEFT, right=PLOT_RIGHT, tick_size=30)
    frame = VGroup(
        axis, axis.guide(0, 2.87).set_z_index(-1),
        label("28-day mortality, treatment − control (percentage points)",
              LEFT, 3.49, 37, INK, align="left", max_width=RIGHT-LEFT),
        label("Estimate and 95% CI", LEFT, 3.09, 30, MUTED, align="left"),
        label("0 = no effect", axis.x(0), 3.09, 30, MUTED),
        label("Trial verdict", READOUT_LEFT, 3.09, 32, MUTED, align="left"),
    )
    return axis, frame


def study_rows(axis, names):
    trials = tuple(TRIALS[name] for name in names)
    plot = ForestPlot(axis, trials, ROWS, LEFT, names=tuple(f"Trial {name}" for name in names),
                      radius=.089)
    values = VGroup(*(label(fmt(trial.value, int(trial.value % 1 != 0), signed=True),
                            row.center_x, y+.29, 35, INK, bold=True)
                      for row, trial, y in zip(plot.rows, trials, ROWS)))
    return plot, values


def decision(study, y):
    text = "Significant" if study.rejects else "Nonsignificant"
    return label(text, READOUT_LEFT, y, 36, INK, align="left", bold=True,
                 max_width=RIGHT-READOUT_LEFT)


def comparison_scale():
    axis = DifferenceAxis(AXES["contrast"], CONTRAST_TICKS, -1.58, left=PLOT_LEFT,
                          right=PLOT_RIGHT, tick_size=30)
    guide = axis.guide(0, -.48).set_z_index(-1)
    headings = VGroup(
        label("Difference between independent trials", LEFT, -.17, 35, INK, align="left",
              max_width=6.6),
        label("95% CI uses both standard errors", RIGHT, -.17, 30, MUTED, align="right",
              max_width=5.65),
        label("0 = equal effects", axis.x(0), -2.16, 29, MUTED),
    )
    return axis, guide, headings


def comparison_row(axis, first, second, y, color):
    difference = TRIALS[second].minus(TRIALS[first])
    name = label(f"{second} − {first}", LEFT, y, 39, INK, bold=True, align="left")
    row = ForestRow(axis, difference, y, color=color, radius=.092)
    value = label(f"{fmt(difference.value, signed=True)} pp", READOUT_LEFT, y+.16,
                  41, color, bold=True, align="left")
    low, high = difference.interval
    bounds = f"[{fmt(low, 1, signed=True)}, {fmt(high, 1, signed=True)}]"
    interval = label(bounds, READOUT_LEFT, y-.44, 36, INK,
                     align="left", max_width=RIGHT-READOUT_LEFT)
    return name, row, value, interval


class TH02(NarratedScene):
    number = "02"

    def chapter(self):
        axis, frame = study_scale()
        plot, values = study_rows(axis, "AB")
        a, b = plot.trials
        verdicts = VGroup(*(decision(study, y) for study, y in zip(plot.trials, ROWS)))
        cards = verdict_pair("AB")
        self.add(cards)
        self.mark("opening-trial-verdicts")

        self.at(1)
        self.remove(cards)
        for card in cards:
            self.add(*card)
        self.hide(*(card[1] for card in cards), duration=.14)
        self.play(*(FadeOut(card[0]) for card in cards),
                  ReplacementTransform(cards[1][2], verdicts[1]), run_time=.28)
        self.play(ReplacementTransform(cards[0][2], verdicts[0]), run_time=.34)
        self.show(frame, *plot.ids, values, *(row.estimate_dot for row in plot.rows), duration=.25)
        self.mark("both-estimates-at-minus-five")

        self.at(1, 1)
        moving = ci_path(axis, a, ROWS[1])
        matched_verdict = decision(a, ROWS[1])
        matched_note = label("At A’s precision", READOUT_LEFT, ROWS[1]-.60, 29, MUTED, align="left")
        self.hide(verdicts[1], duration=.16)
        self.play(FadeIn(matched_verdict), FadeIn(matched_note),
                  Create(plot.rows[0].interval), Create(moving), run_time=.32)
        self.mark("same-precision-in-replay")
        self.at(1, 1, offset=2.0)
        boundary = Estimate(b.value, abs(b.value) / Z)
        self.play(FadeOut(matched_note), Transform(moving, ci_path(axis, boundary, ROWS[1])),
                  rate_func=linear, run_time=2.07)
        self.remove(matched_verdict)
        self.add(verdicts[1])
        self.play(Transform(moving, plot.rows[1].interval), rate_func=linear, run_time=.90)
        self.mark("wider-interval-crosses-zero")

        self.at(1, 2, offset=2.31)
        contrast_axis, guide, headings = comparison_scale()
        contrast_frame = VGroup(contrast_axis, guide, headings)
        ab_name, ab, ab_value, ab_ci = comparison_row(contrast_axis, "A", "B", CONTRAST_Y, AMBER)
        self.show(contrast_frame, ab_name, ab.estimate_dot, ab_value, duration=.45)
        self.at(1, 3, offset=1.06)
        self.play(Create(ab.interval), FadeIn(ab_ci), run_time=.49)
        self.mark("direct-AB-difference-and-interval")

        self.at(2)
        cd, cd_values = study_rows(axis, "CD")
        c, d = cd.trials
        cd_verdicts = VGroup(*(decision(study, y) for study, y in zip(cd.trials, ROWS)))
        self.hide(*plot.ids, *verdicts, values, plot.rows[0].interval, moving,
                  plot.rows[0].estimate_dot, plot.rows[1].estimate_dot,
                  contrast_frame, ab_name, ab, ab_value, ab_ci, duration=.23)
        self.show(*cd.ids, *cd_verdicts, duration=.20)
        self.mark("two-nonsignificant-verdicts")
        self.at(2, 1, offset=-.51)
        self.show(cd.rows, cd_values, duration=.42)
        self.mark("opposing-estimates-before-the-gap")

        zero, start, end = (axis.x(value) for value in (0, c.value, d.value))
        c_y, d_y = (y-.43 for y in ROWS)
        c_arrow = arrow(zero, c_y, start, c_y, RAW)
        d_arrow = arrow(zero, d_y, end, d_y, AMBER)
        self.at(2, 1, offset=.48)
        self.draw(c_arrow, d_arrow, duration=.43)
        self.mark("both-trials-compared-with-zero")
        self.at(2, 2)
        projection = rule(start, ROWS[0]-.09, start, d_y, AMBER, 2.3, dash=.075)
        self.play(FadeOut(c_arrow), Create(projection),
                  Transform(d_arrow, arrow(start, d_y, end, d_y, AMBER)),
                  rate_func=linear, run_time=.88)
        gap = label(f"{fmt(d.minus(c).value, signed=True)} pp", end+.17, d_y,
                    35, AMBER, bold=True, align="left")
        self.show(gap, duration=.23)
        self.mark("nine-points-from-C-to-D")

        self.at(2, 3, offset=-.64)
        cd_name, difference, cd_value, cd_ci = comparison_row(contrast_axis, "C", "D", CONTRAST_Y, AMBER)
        self.play(FadeIn(contrast_frame), FadeIn(cd_name), FadeIn(difference.estimate_dot),
                  FadeIn(cd_value), FadeOut(gap), FadeOut(projection), FadeOut(d_arrow),
                  run_time=.42)
        self.at(2, 3)
        self.play(Create(difference.interval), FadeIn(cd_ci), run_time=.57)
        self.mark("direct-CD-difference-and-interval")
        self.at(3)
        self.hide(*cd_verdicts, duration=.35)
        self.remove(frame[-1])
        self.mark("trial-estimates-and-direct-comparison")
