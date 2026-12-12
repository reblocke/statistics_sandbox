"""Two trial pairs on risk-difference and between-trial contrast scales."""

from manim import Create, Rectangle, Transform, VGroup, linear

from trial_heterogeneity.model import AXES, FIXTURE, TRIALS, Estimate, Z
from trial_heterogeneity.style import (
    AMBER, CONTRAST_CAPTION, CONTRAST_TICKS, EFFECT_CAPTION, INK, LEFT, MUTED,
    NULL, RAW, RIGHT, DifferenceAxis, ForestPlot, ForestRow, NarratedScene,
    ci_path, fmt, interval_text, label, mortality_axis, point, prompt, rule,
)


ROWS = (1.12, -.15)
PLOT_LEFT, PLOT_RIGHT = -4.56, 2.50
READOUT_LEFT = 2.96


def study_view(names):
    axis = mortality_axis(y=-.88, left=PLOT_LEFT, right=PLOT_RIGHT, caption=EFFECT_CAPTION)
    studies = tuple(TRIALS[name] for name in names)
    plot = ForestPlot(axis, studies, ROWS, LEFT+.02,
                      names=tuple(f"Trial {name}" for name in names), radius=.090)
    frame = VGroup(
        axis, axis.guide(0, 1.65).set_z_index(-1),
        label("Treatment − control", LEFT+.02, 2.06, 35, MUTED, align="left"),
        label("No effect", axis.x(0), 2.06, 35, MUTED),
    )
    values = VGroup(*(label(f"{fmt(study.value, 1, signed=True)} pp",
                            row.center_x, y+.38, 39, INK, bold=True, backdrop=True)
                      for study, row, y in zip(studies, plot.rows, ROWS)))
    return plot, frame, values


def decision(study, y):
    wording = "Significant" if study.rejects else "Nonsignificant"
    return label(wording, READOUT_LEFT, y, 38, INK, align="left", bold=True,
                 max_width=RIGHT-READOUT_LEFT)


def p_value(study, y):
    return label(f"p = {study.p:.3f}", READOUT_LEFT, y-.58, 33, MUTED, align="left")


def comparison_scale():
    axis = DifferenceAxis(AXES["contrast"], CONTRAST_TICKS, -.88,
                          left=PLOT_LEFT, right=PLOT_RIGHT, caption=CONTRAST_CAPTION)
    guide = axis.guide(0, 1.69).set_z_index(-1)
    headings = VGroup(
        label("Zero = equal effects", axis.x(0), 2.05, 36, MUTED),
        label("Gap and 95% CI", READOUT_LEFT, 2.05, 35, MUTED, align="left",
              max_width=RIGHT-READOUT_LEFT),
    )
    return axis, guide, headings


def comparison_row(axis, first, second, y, color):
    estimate = TRIALS[second].minus(TRIALS[first])
    name = label(f"{second} − {first}", LEFT+.02, y, 42, INK, bold=True, align="left")
    row = ForestRow(axis, estimate, y, color=color, radius=.093)
    value = label(f"{fmt(estimate.value, signed=True)} pp", READOUT_LEFT, y+.22,
                  43, color, bold=True, align="left")
    interval = label(interval_text(estimate), READOUT_LEFT, y-.34, 35, INK,
                     align="left", max_width=RIGHT-READOUT_LEFT)
    return name, row, value, interval


class TH01(NarratedScene):
    number = "01"

    def chapter(self):
        self.title("Two hypothetical sepsis trials")
        plot, frame, values = study_view("AB")
        a, b = plot.trials
        matched_x = plot.axis.x(a.value)
        guide = rule(matched_x, ROWS[1]-.14, matched_x, ROWS[0]-.12, AMBER,
                     2.7, dash=.10).set_z_index(-1)
        self.add(frame, guide, plot.ids, values, *(row.estimate_dot for row in plot.rows))
        self.mark("two-estimates-at-minus-five")

        self.at(2)
        moving = ci_path(plot.axis, a, ROWS[1])
        key = label("95% confidence intervals", 0, -2.03, 40, MUTED)
        self.play(Create(plot.rows[0].interval), Create(moving), run_time=.69)
        self.show(key, duration=.28)
        self.at(2, 1)
        decision_a = decision(a, ROWS[0])
        initial_b = decision(a, ROWS[1])
        self.show(decision_a, initial_b, p_value(a, ROWS[0]), duration=.42)
        self.mark("starting-precision")

        # At the unrounded boundary the strict two-sided rule stops rejecting.
        self.at(2, 2)
        boundary = Estimate(b.value, abs(b.value)/Z)
        near = Estimate(b.value, FIXTURE["threshold"]["before"])
        self.play(Transform(moving, ci_path(plot.axis, near, ROWS[1])),
                  rate_func=linear, run_time=1.64)
        self.at(2, 3)
        self.play(Transform(moving, ci_path(plot.axis, boundary, ROWS[1])),
                  rate_func=linear, run_time=.48)
        self.remove(initial_b)
        self.add(decision(b, ROWS[1]))
        self.play(Transform(moving, plot.rows[1].interval), rate_func=linear, run_time=1.18)
        self.show(p_value(b, ROWS[1]), duration=.28)
        self.mark("one-interval-crosses-zero")

        self.at(3)
        result = label(f"Both estimates   {fmt(a.value)} pp", 0, -2.03, 44, AMBER, bold=True)
        self.swap(key, result)
        self.mark("different-decisions-identical-estimates")


class TH02(NarratedScene):
    number = "02"

    def chapter(self):
        self.title("Two further synthetic trials")
        plot, frame, values = study_view("CD")
        verdicts = VGroup(*(decision(study, y) for study, y in zip(plot.trials, ROWS)),
                          *(p_value(study, y) for study, y in zip(plot.trials, ROWS)))
        self.add(frame, plot.ids, plot.rows, values, verdicts)
        self.mark("matching-decisions-opposite-estimates")

        self.at(1, 3)
        left = plot.axis.x(TRIALS["D"].interval[0])
        right = plot.axis.x(TRIALS["C"].interval[1])
        top, bottom = ROWS[0]+.09, ROWS[1]-.09
        overlap = Rectangle(width=right-left, height=top-bottom, fill_color=NULL,
                            fill_opacity=.31, stroke_width=0).move_to(
                                point((left+right)/2, (top+bottom)/2))
        question = prompt("How far apart are the estimates?")
        self.show(overlap.set_z_index(-1), question, duration=.38)
        self.mark("overlapping-study-intervals")

        self.at(2)
        self.hide(*self.body(), duration=.24)
        axis, guide, headings = comparison_scale()
        cd_name, cd, cd_value, cd_ci = comparison_row(axis, "C", "D", ROWS[1], AMBER)
        self.show(axis, guide, headings, cd_name, cd.estimate_dot, cd_value, duration=.40)
        self.mark("nine-point-direct-difference")
        self.at(2, 2)
        self.draw(cd.interval, duration=.65)
        self.show(cd_ci, duration=.30)
        self.mark("direct-CD-interval")

        self.at(3)
        ab_name, ab, ab_value, ab_ci = comparison_row(axis, "A", "B", ROWS[0], RAW)
        self.show(ab_name, ab.estimate_dot, ab_value, duration=.42)
        self.at(3, 1)
        self.draw(ab.interval, duration=.56)
        self.show(ab_ci, duration=.28)
        self.mark("both-direct-intervals-on-one-scale")
