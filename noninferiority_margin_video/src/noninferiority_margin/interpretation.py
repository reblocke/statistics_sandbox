"""Compare the protocol verdict with the evidence about survival."""

from manim import Circle, VGroup

from .fixtures import ILLUSTRATIVE_MARGINS, OBSERVED, PRESPECIFIED_EXAMPLE_MARGIN
from .observed import ORIGINAL_CONCLUSION, TRIAL, abstract_excerpt, trial_display
from .style import AMBER, TEAL, NarratedScene, fmt, header, label, line, point, prompt


class DecisionMargin(NarratedScene):
    def chapter(self):
        axis, zero, ci = trial_display()
        reference = label("At zero, one-year mortality is equal", 0, 1.65, 43)
        self.add(header("Which treatment favors survival?", TRIAL), axis, zero, ci, reference)
        self.mark("zero-reference")
        self.at("zero", 1)
        direction = prompt("The whole interval favors standard care")
        self.show(direction)

        self.at("excess", 0)
        effect = ILLUSTRATIVE_MARGINS[0]
        x = axis.x(effect)
        # Keep the interval visible inside the ring. Only the protocol gets a boundary.
        ring = Circle(radius=.13, color=TEAL, stroke_width=4.5).move_to(
            point(x, ci[1].get_center()[1])
        ).set_z_index(4)
        possible = label(f"Possible increase   +{fmt(effect)} pp", x+.06, 1.15, 34,
                         TEAL, align="right", width=5.65, bold=True)
        self.swap(reference, label("How much higher could mortality be?", 0, 1.76, 43))
        self.show(ring, possible)
        self.mark("compatible-increase")

        self.at("protocol", 0)
        protocol_x = axis.x(PRESPECIFIED_EXAMPLE_MARGIN)
        protocol = VGroup(line(protocol_x, axis.y, protocol_x, .99, AMBER, 5.5, dashed=True),
                          label(f"Protocol   +{fmt(PRESPECIFIED_EXAMPLE_MARGIN)} pp", protocol_x-.05,
                                1.14, 34, AMBER, align="left", width=3.45, bold=True))
        self.show(protocol)
        question = prompt("What justifies accepting extra deaths?")
        self.swap(direction, question)
        self.mark("protocol-and-evidence")

        self.at("outcomes", 0)
        fatal = prompt("All-cause mortality includes fatal toxicities")
        self.swap(question, fatal)
        self.at("outcomes", 1)
        separate = prompt("Fewer nonfatal events leave the survival loss in place")
        self.swap(fatal, separate)
        self.at("outcomes", 2)
        self.swap(separate, prompt("The survival evidence favors standard care"))
        self.mark("survival-conclusion")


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
        decision = prompt("Standard care offers the better chance of one-year survival")
        self.swap(claims, decision)

        self.at("closing", 1)
        self.hide(decision)
        self.at("closing", 2)
        takeaway = VGroup(label("A hypothesis test cannot make", 0, 1.75, 49, bold=True),
                          label("an arbitrary boundary meaningful.", 0, 1.15, 49, bold=True))
        self.swap(revised, takeaway)
        self.mark("meaningful-boundary")
