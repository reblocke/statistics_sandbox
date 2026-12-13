"""Compare each pair directly, using the same observations the viewer has seen."""

from manim import Create, FadeIn, FadeOut, Transform, linear

from trial_heterogeneity.model import TRIALS
from trial_heterogeneity.pair_plots import (
    ROWS, PairResults, comparison_row, comparison_scale, study_scale,
)
from trial_heterogeneity.style import AMBER, INK, RAW, NarratedScene, arrow, fmt, label, rule


class TH02(NarratedScene):
    number = "02"

    def chapter(self):
        axis, frame = study_scale()
        first = PairResults(axis, "AB")
        self.add(frame, first.group)
        self.mark("opening-results-in-the-same-positions")

        direct_axis, direct_frame = comparison_scale()
        ab = comparison_row(direct_axis, "A", "B")
        self.at(1)
        self.show(direct_frame, ab[0], ab[1].estimate_dot, ab[2], duration=.44)
        self.at(1, 1)
        self.play(Create(ab[1].interval), FadeIn(ab[3]), run_time=.50)
        self.mark("direct-AB-difference-and-interval")

        self.at(2)
        second = PairResults(axis, "CD")
        ci_heading = frame[-1]
        self.hide(first.group, direct_frame, *ab, ci_heading, duration=.23)
        self.show(second.title, second.ids, second.verdicts, duration=.29)
        self.mark("second-pair-introduced-with-its-two-verdicts")

        self.at(2, 1)
        question = label("How close are these two estimates?", 0, -1.13, 48, INK, bold=True)
        self.show(question, duration=.32)
        self.mark("question-before-the-second-pair-is-revealed")
        self.at(2, 2)
        self.hide(question, duration=.20)
        c, d = TRIALS["C"], TRIALS["D"]
        zero, start, end = (axis.x(value) for value in (0, c.value, d.value))
        c_y, d_y = (y-.40 for y in ROWS)
        c_arrow = arrow(zero, c_y, start, c_y, RAW)
        d_arrow = arrow(zero, d_y, end, d_y, AMBER)
        self.play(FadeIn(ci_heading), FadeIn(second.estimates[0]), Create(c_arrow), run_time=.50)
        self.mark("C-estimates-fewer-deaths")
        self.at(2, 3)
        self.play(FadeIn(second.estimates[1]), Create(d_arrow), run_time=.51)
        self.mark("D-estimates-more-deaths")

        self.at(2, 4)
        projection = rule(start, ROWS[0]-.10, start, d_y, AMBER, 2.3, dash=.075)
        self.play(FadeOut(c_arrow), Create(projection),
                  Transform(d_arrow, arrow(start, d_y, end, d_y, AMBER)),
                  rate_func=linear, run_time=.87)
        gap = label(f"{fmt(d.minus(c).value, signed=True)} pp", end+.17, d_y,
                    35, AMBER, bold=True, align="left")
        self.show(gap, duration=.23)
        self.mark("measure-nine-points-from-C-to-D")

        self.at(2, 5)
        cd = comparison_row(direct_axis, "C", "D")
        self.play(FadeOut(gap), FadeOut(projection), FadeOut(d_arrow),
                  FadeIn(direct_frame), FadeIn(cd[0]), FadeIn(cd[1].estimate_dot),
                  FadeIn(cd[2]), run_time=.32)
        self.play(Create(cd[1].interval), FadeIn(cd[3]), run_time=.57)
        self.mark("direct-CD-difference-and-interval")
        self.at(2, 6)
        self.hide(second.verdicts, duration=.30)
        self.mark("gap-and-uncertainty-remain-as-the-verdicts-clear")
