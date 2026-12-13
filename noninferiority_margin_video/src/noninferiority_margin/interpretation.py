"""Juxtapose a protocol result with the question it leaves open for a patient."""

from manim import VGroup

from .fixtures import ILLUSTRATIVE_MARGINS, OBSERVED, PRESPECIFIED_EXAMPLE_MARGIN
from .observed import ORIGINAL_CONCLUSION, TRIAL, abstract_excerpt, trial_display
from .style import AMBER, TEAL, NarratedScene, fmt, header, label, line, prompt


class DecisionMargin(NarratedScene):
    def chapter(self):
        axis, zero, ci = trial_display()
        reference = label("At zero, mortality is the same with either treatment", 0, 1.65, 43)
        self.add(header("When would a threshold matter?", TRIAL), axis, zero, ci, reference)
        self.mark("zero-reference")

        self.at("patient", 0)
        proposal = label("Suppose a patient would switch for fewer serious toxicities",
                         0, 1.72, 41, bold=True, width=12.12)
        self.swap(reference, proposal)
        self.at("patient", 1)
        threshold = ILLUSTRATIVE_MARGINS[0]
        patient_x = axis.x(threshold)
        patient = VGroup(line(patient_x, axis.y, patient_x, .99, TEAL, 4.8),
                         label(f"Patient’s limit   +{fmt(threshold)} pp", patient_x+.06, 1.14,
                               34, TEAL, align="right", width=4.72, bold=True))
        self.show(patient)
        self.mark("patient-threshold")

        self.at("contrast", 0)
        protocol_x = axis.x(PRESPECIFIED_EXAMPLE_MARGIN)
        protocol = VGroup(line(protocol_x, axis.y, protocol_x, .99, AMBER, 5.5, dashed=True),
                          label(f"Protocol   +{fmt(PRESPECIFIED_EXAMPLE_MARGIN)} pp", protocol_x-.05,
                                1.14, 34, AMBER, align="left", width=3.45, bold=True))
        self.show(protocol)
        self.mark("protocol-and-patient")
        self.at("contrast", 1)
        question = prompt(f"The interval still includes {fmt(threshold)} extra deaths per 100")
        self.show(question)
        self.at("gain", 0)
        benefit = prompt("Did the trial establish the reduction in toxicity?")
        self.swap(question, benefit)
        self.mark("measure-the-benefit")


class Reporting(NarratedScene):
    def chapter(self):
        axis, zero, ci = trial_display()
        original = abstract_excerpt(ORIGINAL_CONCLUSION)
        self.add(header("What did we learn?", TRIAL), axis, zero, ci, original)
        self.mark("original-abstract")

        self.at("estimate", 0)
        low, high = OBSERVED.interval.lower, OBSERVED.interval.upper
        revised = abstract_excerpt(f"Estimated {fmt(OBSERVED.estimate)} more deaths per 100",
                                   f"95% CI from {fmt(low, 1)} to {fmt(high, 1)} more per 100 at one year")
        self.swap(original, revised)
        self.mark("estimate-led-abstract")

        self.at("claim", 0)
        claims = prompt(f"+{fmt(PRESPECIFIED_EXAMPLE_MARGIN)} pp lies outside the interval."
                        f"  +{fmt(ILLUSTRATIVE_MARGINS[0])} pp remains compatible.")
        self.show(claims)
        self.mark("whole-interval-claims")
        self.at("claim", 1)
        decision = prompt("What would patients gain in exchange?")
        self.swap(claims, decision)

        self.at("closing", 1)
        self.hide(decision)
        self.at("closing", 2)
        takeaway = VGroup(label("A hypothesis test cannot make", 0, 1.75, 49, bold=True),
                          label("an arbitrary boundary meaningful.", 0, 1.15, 49, bold=True))
        self.swap(revised, takeaway)
        self.mark("meaningful-boundary")
