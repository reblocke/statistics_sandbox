"""The journal-club inference that opens the film and returns in the closing."""

from manim import Create, FadeIn, FadeOut, VGroup

from trial_heterogeneity.model import TRIALS
from trial_heterogeneity.style import (
    AMBER, INK, MUTED, NarratedScene, arrow, label, panel, rule,
)


CARD_CENTERS = (-3.04, 3.04)


def verdict_pair(names="AB"):
    """Two trials' significance classifications in the shared handoff position."""
    cards = VGroup()
    for name, x in zip(names, CARD_CENTERS, strict=True):
        verdict = "Significant" if TRIALS[name].rejects else "Nonsignificant"
        cards.add(VGroup(
            panel(x, 2.17, 5.68, 1.42),
            label(f"Trial {name}", x, 2.54, 37, MUTED),
            label(verdict, x, 1.89, 48, INK, bold=True, max_width=5.22),
        ))
    return cards


class JournalClaim(VGroup):
    """One diagram, with its two reasoning steps available for separate reveals."""

    def __init__(self):
        super().__init__()
        left, right = CARD_CENTERS
        self.verdicts = verdict_pair()
        self.inference = VGroup(
            rule(left, 1.46, left, 1.22, MUTED),
            rule(right, 1.46, right, 1.22, MUTED),
            rule(left, 1.22, right, 1.22, MUTED),
            arrow(0, 1.22, 0, .66, MUTED),
        )
        self.claim = label("“The treatment worked differently.”", 0, .24, 54,
                           INK, bold=True, max_width=12.16)
        self.assumption = label("Assumption", .29, .91, 34, AMBER, align="left", bold=True)
        self.clinical_links = VGroup(
            rule(0, -.12, 0, -.57),
            rule(left, -.57, right, -.57),
            arrow(left, -.57, left, -.99, MUTED),
            arrow(right, -.57, right, -.99, MUTED),
        )
        self.hypotheses = VGroup(label("Sicker patients?", left, -1.39, 42, MUTED),
                                 label("Later treatment?", right, -1.39, 42, MUTED))
        self.add(self.verdicts, self.inference, self.claim, self.assumption,
                 self.clinical_links, self.hypotheses)


class TH01(NarratedScene):
    number = "01"

    def chapter(self):
        diagram = JournalClaim()
        case = VGroup(
            label("At journal club", 0, 1.45, 72, INK, bold=True),
            label("Two hypothetical sepsis trials", 0, .43, 42, MUTED),
            label("28-day mortality by randomized assignment", 0, -.36, 37, MUTED),
        )
        self.add(case)
        self.mark("journal-club-case")

        self.at(1, 1)
        self.hide(case[0], duration=.20)
        self.play(FadeOut(case[1]), FadeOut(case[2]), FadeIn(diagram.verdicts), run_time=.35)
        self.mark("two-reported-verdicts")

        self.at(1, 2)
        self.play(Create(diagram.inference), FadeIn(diagram.claim), run_time=.66)
        self.mark("colleague-claims-different-effects")

        self.at(1, 3)
        self.play(Create(diagram.clinical_links), FadeIn(diagram.hypotheses),
                  diagram.inference.animate.set_color(AMBER), FadeIn(diagram.assumption),
                  run_time=.67)
        self.mark("unsupported-inference-highlighted")

        self.at(1, 4)
        self.hide(diagram.clinical_links, diagram.hypotheses, duration=.42)
        self.mark("predict-from-the-verdicts")
        question_end = self.beats["1"]["cues"][-1]["end"]
        self.advance(question_end + .70, "prediction pause")
        self.hide(diagram.inference, diagram.claim, diagram.assumption, duration=.38)
        self.mark("verdict-pair-handoff")
