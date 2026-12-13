"""Resolve the opening journal-club claim using the original pair of trials."""

from manim import Create, FadeIn, FadeOut, ReplacementTransform, VGroup

from trial_heterogeneity.journal_club import CARD_CENTERS, JournalClaim
from trial_heterogeneity.model import TRIALS
from trial_heterogeneity.style import AMBER, COMMON, INK, MUTED, NarratedScene, arrow, fmt, label


class TH05(NarratedScene):
    number = "05"

    def chapter(self):
        diagram = JournalClaim()
        diagram.inference.set_color(AMBER)
        self.add(*diagram)
        self.mark("return-to-journal-club-claim")

        self.at(1, 0, offset=1.02)
        both = VGroup(
            label("Estimated 28-day mortality difference in both trials", 0, .23, 38, MUTED),
            label(f"{fmt(TRIALS['A'].value)} percentage points", 0, -.48, 56, COMMON, bold=True),
        )
        self.hide(diagram.clinical_links, diagram.hypotheses, diagram.assumption, diagram.claim,
                  duration=.24)
        self.play(FadeIn(both), diagram.inference.animate.set_color(COMMON), run_time=.39)
        self.mark("opening-estimates-coincide")

        self.at(1, 1)
        precision = VGroup(label("A had the narrower interval", CARD_CENTERS[0], -1.56,
                                 36, MUTED, max_width=5.5),
                           label("B had the wider interval", CARD_CENTERS[1], -1.56,
                                 36, MUTED, max_width=5.5))
        self.show(precision, duration=.44)
        self.mark("different-precision-explains-verdicts")

        self.at(1, 2)
        observed = label("Observed spread between estimates", 0, 2.17, 54, INK,
                         bold=True, max_width=12.16)
        question = label("How unusual under one common effect?", 0, .54, 48, INK,
                         bold=True, max_width=12.16)
        connector = arrow(0, 1.70, 0, 1.02, COMMON)
        self.hide(diagram.verdicts, both, precision, duration=.26)
        self.play(FadeIn(observed), FadeIn(question),
                  ReplacementTransform(diagram.inference, connector), run_time=.42)
        self.mark("insert-sampling-expectation")

        self.at(1, 3)
        continuum = arrow(-4.92, -.38, 4.92, -.38, COMMON)
        anchors = VGroup(
            label("Common in repeats", -4.92, -.86, 37, MUTED, align="left", max_width=4.2),
            label("Rare in repeats", 4.92, -.86, 37, MUTED, align="right", max_width=4.2),
        )
        self.play(Create(continuum), FadeIn(anchors), run_time=1.21)
        self.mark("graded-common-effect-expectation")

        self.at(1, 4)
        comparability = label("Did the trials measure comparable effects?", 0, -1.92,
                              40, MUTED, max_width=12.12)
        self.show(comparability, duration=.43)
        self.mark("investigate-alternative-explanations")

        self.at(1, 5)
        independent = VGroup(
            label("Independent evidence", -6.04, -1.92, 39, AMBER, align="left",
                  bold=True, max_width=4.52),
            arrow(-1.39, -1.92, -.85, -1.92, AMBER),
            label("Does severity change the benefit?", -.58, -1.92, 39, INK,
                  align="left", max_width=6.56),
        )
        self.swap(comparability, independent, duration=.49)
        self.mark("independent-evidence-about-severity")

        self.at(2)
        final = label("Establish the phenomenon\nbefore explaining it.", 0, .59, 81, INK,
                      bold=True, max_width=12.00)
        self.hide(*(obj for obj in self.mobjects if obj is not continuum), duration=.25)
        self.play(FadeOut(continuum), FadeIn(final), run_time=.45)
        self.mark("closing-title")
