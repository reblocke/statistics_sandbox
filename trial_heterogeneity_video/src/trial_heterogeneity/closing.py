"""Resolve the journal-club question with the estimates and their uncertainty."""

from manim import Create, FadeIn, FadeOut, VGroup

from trial_heterogeneity.pair_plots import PairResults, comparison_row, comparison_scale, study_scale
from trial_heterogeneity.style import AMBER, COMMON, INK, MUTED, NarratedScene, arrow, label


class TH05(NarratedScene):
    number = "05"

    def chapter(self):
        axis, frame = study_scale()
        first = PairResults(axis, "AB")
        direct_axis, direct_frame = comparison_scale()
        ab = comparison_row(direct_axis, "A", "B")
        self.add(frame, first.group, direct_frame, ab)
        self.mark("return-to-the-original-trial-results-and-zero-gap")

        self.at(1, 1)
        second = PairResults(axis, "CD")
        cd = comparison_row(direct_axis, "C", "D")
        self.hide(first.group, ab, duration=.20)
        self.show(second.group, cd, duration=.38)
        self.mark("the-second-pairs-nine-point-gap")

        self.at(1, 2)
        self.hide(direct_frame, cd, duration=.23)
        bias = label("Bias can shift an estimate", 0, -.75, 46, INK, bold=True)
        uncertainty = label("Understated uncertainty makes the same gap look rarer",
                            0, -1.49, 38, MUTED, max_width=12.10)
        self.show(bias, duration=.33)
        self.at(1, 3)
        self.show(uncertainty, duration=.36)
        self.mark("uncertainty-changes-how-unusual-the-gap-looks")

        self.at(1, 4)
        evidence = VGroup(
            label("Does timing change the treatment benefit?", 0, -.75, 46, INK,
                  bold=True, max_width=12.10),
            label("Requires independent evidence in either pair", 0, -1.49, 38, AMBER),
        )
        self.hide(bias, uncertainty, duration=.20)
        self.show(evidence, duration=.36)
        self.mark("an-explanation-needs-independent-evidence")

        self.at(1, 5)
        question = label("How often would this spread recur under one effect?",
                         0, 2.24, 53, INK, bold=True, max_width=12.16)
        continuum = arrow(-5.33, -.53, 5.33, -.53, COMMON)
        anchors = VGroup(
            label("Common in repeats", -5.33, .13, 39, MUTED, align="left"),
            label("Rare in repeats", 5.33, .13, 39, MUTED, align="right"),
        )
        self.hide(frame, second.group, duration=.23)
        self.play(FadeOut(evidence), FadeIn(question), FadeIn(anchors), run_time=.38)
        self.play(Create(continuum), run_time=.35)
        self.mark("compatibility-with-one-effect-is-graded")

        self.at(1, 7)
        common = label("Sampling may suffice", -5.33, -1.17, 38,
                       COMMON, align="left", max_width=4.30)
        unusual = label("More reason to investigate", 5.33, -1.17, 38,
                        AMBER, align="right", max_width=4.76)
        self.show(common, unusual, duration=.43)
        self.mark("when-sampling-is-a-sufficient-explanation")

        self.at(2)
        final = label("Establish the phenomenon\nbefore explaining it.", 0, .59, 81, INK,
                      bold=True, max_width=12.00)
        self.hide(question, anchors, common, unusual, duration=.19)
        self.play(FadeOut(continuum), FadeIn(final), run_time=.48)
        self.mark("closing-title")
