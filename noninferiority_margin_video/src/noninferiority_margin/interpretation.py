"""Show what could justify a margin, then report the observed mortality difference."""

from manim import FadeOut, VGroup

from .fixtures import ILLUSTRATIVE_MARGINS, OBSERVED, PRESPECIFIED_EXAMPLE_MARGIN
from .observed import ORIGINAL_CONCLUSION, TRIAL, abstract_excerpt, trial_display
from .style import MUTED, NarratedScene, fmt, header, label, panel, prompt


def decision_card(x, heading, value):
    return VGroup(
        panel(x, .30, 5.92, 1.80),
        label(heading, x - 2.70, .74, 34, MUTED, align="left", width=5.40),
        label(value, x - 2.70, .08, 48, bold=True, align="left", width=5.40),
    )


class DecisionMargin(NarratedScene):
    def chapter(self):
        self.add(header("When a margin earns its place", "Two decisions about a new treatment"))
        switching = label("Should this patient switch treatments?", 0, 1.68, 49, bold=True)
        outcomes = VGroup(decision_card(-3.16, "Possible loss", "Higher one-year mortality"),
                          decision_card(3.16, "Proposed gain", "Fewer serious toxicities"))
        self.add(switching, outcomes)
        self.mark("switching-trade-off")

        self.at("tradeoff", 2)
        rationale = prompt("How much loss would that benefit justify?", y=-1.44)
        self.show(rationale)
        self.mark("acceptable-loss-before-trial")

        self.at("evidence", 0)
        measured = prompt("Did the new treatment reduce toxicity?", y=-1.44)
        self.swap(rationale, measured)
        self.mark("measure-the-benefit")

        self.at("access", 0)
        access = label("What if standard care is unavailable?", 0, 1.68, 49, bold=True)
        comparator = label("New treatment compared with no treatment", 0, .48, 50, bold=True)
        self.play(FadeOut(outcomes), FadeOut(measured), FadeOut(switching), run_time=.30)
        self.show(access, comparator)
        self.mark("new-option-versus-no-treatment")

        self.at("basis", 0)
        applies = decision_card(-3.16, "Historical evidence", "Does the past benefit apply?")
        detects = decision_card(3.16, "Today's trial", "Could it detect a difference?")
        self.hide(comparator, seconds=.24)
        self.show(applies)
        self.at("basis", 1)
        self.show(detects)
        self.mark("applicability-and-detection")

        self.at("basis", 2)
        floor = prompt("Justify the retained benefit and assess safety.", y=-1.44)
        self.show(floor)
        self.at("basis", 3)
        decisions = VGroup(
            label("Which decision are we making?", 0, 1.68, 49, bold=True),
            decision_card(-3.16, "Offer another option", "New drug vs no treatment"),
            decision_card(3.16, "Replace standard care", "New drug vs standard care"),
        )
        self.swap(VGroup(access, applies, detects, floor), decisions)
        self.mark("availability-and-switching")


class Reporting(NarratedScene):
    def chapter(self):
        axis, zero, ci = trial_display()
        original = abstract_excerpt(ORIGINAL_CONCLUSION)
        self.add(header("What should the abstract say?", TRIAL), axis, zero, ci, original)
        self.mark("original-abstract")

        self.at("estimate", 0)
        low, high = OBSERVED.interval.lower, OBSERVED.interval.upper
        revised = abstract_excerpt(f"Estimated {fmt(OBSERVED.estimate)} more deaths per 100",
                                   f"95% CI from {fmt(low, 1)} to {fmt(high, 1)} more per 100 at one year")
        self.swap(original, revised)
        self.mark("estimate-led-abstract")

        self.at("estimate", 2)
        direction = prompt("The entire interval favors standard care for survival")
        self.show(direction)
        self.at("claim", 0)
        excluded = prompt(f"An increase of {fmt(PRESPECIFIED_EXAMPLE_MARGIN)} pp lies outside the interval")
        self.swap(direction, excluded)
        self.at("claim", 1)
        compatible = prompt(f"An increase of {fmt(ILLUSTRATIVE_MARGINS[0])} pp remains compatible")
        self.swap(excluded, compatible)
        self.mark("whole-interval-claims")

        self.at("claim", 2)
        decision = prompt("What would patients gain in return?")
        self.swap(compatible, decision)
        self.at("closing", 2)
        takeaway = VGroup(label("A hypothesis test cannot make", 0, 1.75, 49, bold=True),
                          label("an arbitrary boundary meaningful.", 0, 1.15, 49, bold=True))
        self.swap(VGroup(revised, decision), takeaway)
        self.mark("meaningful-boundary")
