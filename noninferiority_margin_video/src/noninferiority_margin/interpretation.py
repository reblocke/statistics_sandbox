"""Compare a patient-specific threshold with the trial result and report both."""

from manim import FadeIn, FadeOut, PI, ReplacementTransform, Square, Transform, VGroup

from .calculations import break_even_loss
from .fixtures import OBSERVED, PRESPECIFIED_EXAMPLE_MARGIN, TOXICITIES_PER_DEATH, WORLD_A
from .observed import ORIGINAL_CONCLUSION, TRIAL, abstract_excerpt, protocol_marker, trial_display
from .style import (
    INK, MUTED, NEW, TEAL, NarratedScene, bracket, fmt, header, label, line, point, prompt,
)

TOXICITIES_AVOIDED = round(WORLD_A.toxicities_avoided)
BREAK_EVEN = break_even_loss(TOXICITIES_AVOIDED, TOXICITIES_PER_DEATH)


def patient_threshold(axis):
    x = axis.x(BREAK_EVEN)
    return VGroup(
        line(x, axis.y, x, 1.05, TEAL, 4.6),
        label(f"Patient break-even {fmt(BREAK_EVEN, signed=True)} pp", x - .12, 1.05,
              32, TEAL, align="right", width=4.12),
    )


def toxicity_marks():
    """Start with fifteen events in one row, then gather them into groups of five."""
    events, grouped, braces, equivalents = VGroup(), VGroup(), VGroup(), VGroup()
    weight = TOXICITIES_PER_DEATH
    for group in range(round(BREAK_EVEN)):
        centre = .92 + 2.12 * group
        before, after = VGroup(), VGroup()
        for member in range(weight):
            shape = Square(side_length=.22, stroke_width=2, color=NEW, fill_opacity=.65)
            index = group * weight + member
            before.add(shape.move_to(point(.19 + .39 * index, 1.68)))
            after.add(shape.copy().move_to(point(centre + .30 * (member - (weight - 1) / 2), 1.68)))
        events.add(before)
        grouped.add(after)
        braces.add(bracket(centre - .72, centre + .72, 1.40, MUTED, height=.065, width=2.5))
        unit = Square(side_length=.31, stroke_width=3, color=INK, fill_opacity=.40).rotate(PI / 4)
        equivalents.add(unit.move_to(point(centre, 1.68)))
    return events, grouped, braces, equivalents


class Utility(NarratedScene):
    def chapter(self):
        axis, zero, ci = trial_display()
        events, grouped, braces, equivalents = toxicity_marks()
        assumption = VGroup(
            label(f"{TOXICITIES_AVOIDED} fewer serious nonfatal toxicities", -6.12, 1.82, 40,
                  bold=True, align="left", width=5.95),
            label("Assumed per 100 patients over one year", -6.12, 1.39, 34, MUTED,
                  align="left", width=5.95),
        )
        self.add(header("What would make the loss acceptable?",
                        "Hypothetical patient preference  ·  1-year outcomes"),
                 axis, zero, ci, protocol_marker(axis), assumption, events)
        self.mark("assumed-benefit-and-protocol")

        self.at("benefit", 1)
        question = prompt("How would this patient weigh the two outcomes?")
        self.show(question)
        self.at("preference", 0)
        weight = TOXICITIES_PER_DEATH
        preference = label(f"Avoiding {weight} toxicities matters as much as preventing 1 death",
                           0, -2.02, 42, bold=True, width=12.10)
        self.swap(question, preference)
        self.mark("five-to-one-preference")
        self.at("preference", 1)
        self.play(Transform(events, grouped), FadeIn(braces), run_time=.68)
        self.mark("three-groups-of-five")

        self.at("preference", 2)
        exchanged = VGroup(
            label(f"{TOXICITIES_AVOIDED} fewer toxicities per 100", -6.12, 1.82, 42, bold=True,
                  align="left", width=5.98),
            label(f"Equal in value here to avoiding {fmt(BREAK_EVEN)} deaths", -6.12, 1.39, 34,
                  MUTED, align="left", width=5.98),
        )
        self.play(ReplacementTransform(events, equivalents), FadeOut(braces),
                  FadeOut(assumption), FadeIn(exchanged), run_time=.63)
        self.mark("three-preference-units")
        self.show(patient_threshold(axis))
        self.mark("patient-threshold-plus-protocol")
        self.at("preference", 3)
        prediction = prompt("Would every value in the interval favor switching?")
        self.swap(preference, prediction)
        self.mark("threshold-prediction")

        self.at("decision", 0)
        estimated = label(f"Estimated mortality increase  {fmt(OBSERVED.estimate, signed=True)} pp"
                          f"   <   patient’s break-even  {fmt(BREAK_EVEN, signed=True)} pp",
                          0, -2.02, 41, bold=True, width=12.12)
        self.swap(prediction, estimated)
        self.mark("estimate-below-break-even")
        self.at("decision", 2)
        uncertain = label("The interval allows both net gain and net loss for this patient",
                          0, -2.02, 42, bold=True, width=12.12)
        self.swap(estimated, uncertain)
        self.mark("gain-or-loss-compatible")

        self.at("evidence", 2)
        evidence = label(f"The example assumes {TOXICITIES_AVOIDED} fewer serious nonfatal toxicities per 100",
                         0, 1.67, 42, width=12.12)
        self.swap(VGroup(exchanged, equivalents), evidence)
        self.at("evidence", 3)
        joint = label("Carry uncertainty in mortality and toxicity into the comparison",
                      0, -2.02, 40, bold=True, width=12.12)
        self.swap(uncertain, joint)
        self.mark("joint-outcome-uncertainty")


class Reporting(NarratedScene):
    def chapter(self):
        axis, zero, ci = trial_display()
        abstract = abstract_excerpt(ORIGINAL_CONCLUSION)
        self.add(header("What should the abstract say?", TRIAL), axis, zero, ci,
                 protocol_marker(axis), abstract)
        self.mark("original-abstract")

        self.at("abstract", 0, offset=.80)
        low, high = OBSERVED.interval.lower, OBSERVED.interval.upper
        revised = abstract_excerpt(f"Estimated {fmt(OBSERVED.estimate)} more deaths per 100",
                                   f"95% CI from {fmt(low, 1)} to {fmt(high, 1)} more per 100 at one year")
        self.swap(abstract, revised)
        self.mark("estimate-led-abstract")

        self.at("conclusion", 0)
        margin = PRESPECIFIED_EXAMPLE_MARGIN
        excluded = label(f"An increase of {fmt(margin)} deaths per 100 falls outside the interval",
                         0, -2.02, 41, width=12.12)
        self.show(excluded)
        self.at("conclusion", 1)
        compatible = label(f"An increase of {fmt(BREAK_EVEN)} deaths per 100 remains compatible",
                           0, -2.02, 42, bold=True, width=12.12)
        self.show(patient_threshold(axis), seconds=.31)
        self.swap(excluded, compatible)
        self.mark("five-outside-three-inside")

        self.at("conclusion", 2)
        question = prompt("Did the trial show fewer serious nonfatal toxicities?")
        self.swap(compatible, question)
        self.mark("toxicity-evidence-question")
