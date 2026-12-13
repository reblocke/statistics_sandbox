"""Two trial pairs on risk-difference and between-trial contrast scales."""

from manim import Create, Transform, VGroup, linear

from trial_heterogeneity.model import ALPHA, AXES, FIXTURE, TRIALS, Estimate, Z
from trial_heterogeneity.style import (
    AMBER, CONTRAST_CAPTION, CONTRAST_TICKS, EFFECT_CAPTION, INK, LEFT, MUTED,
    NULL, RAW, RIGHT, DifferenceAxis, ForestPlot, ForestRow, NarratedScene,
    arrow, ci_path, fmt, interval_text, label, mortality_axis, panel, prompt, rule,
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


def verdict_text(study):
    return "Significant" if study.rejects else "Nonsignificant"


def decision(study, y):
    return label(verdict_text(study), READOUT_LEFT, y, 38, INK, align="left", bold=True,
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


def headline_cards(names):
    cards = VGroup()
    for name, x in zip(names, (-3.16, 3.16)):
        card = panel(x, .94, 5.85, 1.88)
        title = label(f"Trial {name}", x, 1.36, 39, MUTED)
        result = label(verdict_text(TRIALS[name]), x, .66, 50, INK, bold=True, max_width=5.30)
        cards.add(VGroup(card, title, result))
    return cards


class TH01(NarratedScene):
    number = "01"

    def chapter(self):
        self.title("Hypothetical sepsis trials  ·  Groups as randomized")
        self.add(headline_cards("AB"))
        self.mark("different-verdicts-before-estimates")
        self.at(1, 2)
        hypotheses = label("Could illness severity or treatment timing differ?", 0, -.66,
                           42, MUTED, max_width=11.90)
        self.show(hypotheses)
        self.at(1, 3)
        self.show(prompt("How far apart are the estimates?"))
        self.mark("predict-the-opening-gap")

        self.at(2)
        self.hide(*self.body(), duration=.27)
        plot, frame, values = study_view("AB")
        a, b = plot.trials
        guide_x = plot.axis.x(a.value)
        guide = rule(guide_x, ROWS[1]-.14, guide_x, ROWS[0]-.12, AMBER,
                     2.7, dash=.10).set_z_index(-1)
        self.show(frame, plot.ids, guide, values, *(row.estimate_dot for row in plot.rows), duration=.40)
        self.mark("two-estimates-at-minus-five")

        self.at(2, 1)
        moving = ci_path(plot.axis, a, ROWS[1])
        initial_b = decision(a, ROWS[1])
        cutoff = label(f"Cutoff   p < {ALPHA:.2f}", READOUT_LEFT, 2.06, 35, MUTED,
                       align="left", max_width=RIGHT-READOUT_LEFT)
        replay = label("95% intervals with the same starting precision", 0, -2.03, 40, MUTED)
        self.show(replay, cutoff, decision(a, ROWS[0]), initial_b, p_value(a, ROWS[0]), duration=.25)
        self.draw(plot.rows[0].interval, moving, duration=.52)
        self.mark("matched-precision-in-replay")
        self.at(2, 2)
        widening = label("Widening B’s 95% interval", 0, -2.03, 40, MUTED)
        self.swap(replay, widening, duration=.28)
        near = Estimate(b.value, FIXTURE["threshold"]["before"])
        boundary = Estimate(b.value, abs(b.value)/Z)
        self.play(Transform(moving, ci_path(plot.axis, near, ROWS[1])), rate_func=linear, run_time=1.18)
        self.play(Transform(moving, ci_path(plot.axis, boundary, ROWS[1])), rate_func=linear, run_time=.28)
        self.remove(initial_b)
        self.add(decision(b, ROWS[1]))
        self.play(Transform(moving, plot.rows[1].interval), rate_func=linear, run_time=.73)
        self.show(p_value(b, ROWS[1]), duration=.22)
        self.mark("one-interval-crosses-zero")
        self.at(2, 3)
        result = label(f"Both estimates   {fmt(a.value)} pp", 0, -2.03, 44, AMBER, bold=True)
        self.swap(widening, result)

        self.at(3)
        self.hide(*self.body(), duration=.26)
        self.show(headline_cards("CD"), duration=.35)
        self.mark("matching-verdicts-before-estimates")
        self.at(3, 1)
        self.show(prompt("How close are these two estimates?"))
        self.mark("predict-the-second-gap")
        self.at(3, 2)
        self.hide(*self.body(), duration=.25)
        plot, frame, values = study_view("CD")
        c, d = plot.trials
        self.show(frame, cutoff, plot.ids, plot.rows[0], values[0], decision(c, ROWS[0]),
                  p_value(c, ROWS[0]), duration=.39)
        self.at(3, 3)
        self.show(plot.rows[1], values[1], decision(d, ROWS[1]), p_value(d, ROWS[1]), duration=.47)
        gap = d.minus(c).value
        gap_note = label(f"Gap between the estimates   {fmt(gap)} pp", 0, -2.03, 43, AMBER, bold=True)
        self.show(gap_note, duration=.35)
        self.mark("opposite-estimates-nine-points-apart")
        self.at(3, 4)
        self.swap(gap_note, prompt("How much could estimates differ by chance?"))
        self.mark("question-for-replication")


class TH03(NarratedScene):
    number = "03"

    def chapter(self):
        self.title("A direct comparison of independent sepsis trials")
        plot, frame, values = study_view("CD")
        c, d = plot.trials
        zero, c_x, d_x = (plot.axis.x(value) for value in (0, c.value, d.value))
        c_y, d_y = (y-.22 for y in ROWS)
        compare_c = arrow(zero, c_y, c_x, c_y, RAW)
        compare_d = arrow(zero, d_y, d_x, d_y, AMBER)
        self.add(frame, plot.ids, values, *(row.estimate_dot for row in plot.rows))
        self.draw(compare_c, compare_d, duration=.70)
        self.mark("each-estimate-referenced-to-zero")
        self.at(1, 1)
        question = prompt("Where should the comparison start?")
        self.show(question)
        self.mark("predict-the-reference")
        self.at(1, 2)
        projection = rule(c_x, ROWS[0]-.10, c_x, d_y, AMBER, 2.3, dash=.10)
        self.hide(question, compare_c, duration=.32)
        self.play(Create(projection), Transform(compare_d, arrow(c_x, d_y, d_x, d_y, AMBER)),
                  rate_func=linear, run_time=1.32)
        difference = d.minus(c)
        gap = label(f"D − C   {fmt(difference.value, signed=True)} pp", 0, -2.03, 44, AMBER, bold=True)
        self.show(gap, duration=.28)
        self.mark("arrow-from-C-to-D")

        self.at(2)
        self.hide(*self.body(), duration=.26)
        axis, guide, headings = comparison_scale()
        cd_name, cd, cd_value, cd_ci = comparison_row(axis, "C", "D", ROWS[1], AMBER)
        self.show(axis, guide, headings, cd_name, cd.estimate_dot, cd_value, duration=.43)
        self.mark("zero-is-equality-on-the-contrast-axis")
        self.at(2, 1)
        self.draw(cd.interval, duration=.62)
        self.show(cd_ci, duration=.26)
        self.mark("direct-CD-interval")

        self.at(3)
        ab_name, ab, ab_value, ab_ci = comparison_row(axis, "A", "B", ROWS[0], RAW)
        self.show(ab_name, ab.estimate_dot, ab_value, duration=.39)
        self.at(3, 1)
        self.draw(ab.interval, duration=.54)
        self.show(ab_ci, duration=.31)
        self.mark("both-direct-intervals-on-one-scale")
