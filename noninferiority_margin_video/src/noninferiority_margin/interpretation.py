"""Scientific relevance, clinical trade-offs, regulatory judgment and reporting."""

from manim import PI, FadeIn, FadeOut, Square, TransformFromCopy, VGroup

from .calculations import Interval, break_even_loss, net_benefit
from .fixtures import (
    OBSERVED, PRESPECIFIED_EXAMPLE_MARGIN, SMALLER_TOXICITY_GAIN, TOXICITIES_PER_DEATH, WORLD_A,
)
from .historical import fixed_consequences
from .observed import TRIAL, trial_display
from .style import (
    AMBER, GUIDE, INK, MUTED, NEW, TEAL, NarratedScene, IntervalGlyph, arrow, bracket,
    fmt, header, label, limit_line, line, panel, plain_result, point, prompt, region,
)

STIPULATED_BENEFIT = 3
UTILITY_BREAK_EVEN = break_even_loss(WORLD_A.toxicities_avoided, TOXICITIES_PER_DEATH)


def axis_directions():
    return VGroup(
        label("Lower mortality", -4.95, -1.99, 37, MUTED),
        label("Higher mortality", 4.95, -1.99, 37, MUTED),
    )


class Relevance(NarratedScene):
    def chapter(self):
        title = "What makes a hypothesis worth testing?"
        heading = header(title, "Schematic results  ·  1-year mortality")
        axis, zero, ci = trial_display()
        self.add(heading, axis, zero)
        directions = axis_directions()
        self.at("zero", 0)
        self.show(directions)
        self.at("zero", 3)
        example = IntervalGlyph(axis, -2, Interval(-3.3, -.7), annotated=False)
        first = label("Schematic 95% CI", 1.13, .45, 37)
        self.show(example, first)
        self.mark("effect-below-zero")

        self.at("burden", 2)
        needed = label("Stipulated benefit  ·  3 fewer deaths per 100", 0, 1.67, 45, bold=True)
        self.show(needed)
        self.at("burden", 3)
        q = prompt("Does ruling out zero answer that question?")
        self.swap(directions, q)
        self.mark("scientific-or-clinical-question")

        self.at("claims", 0)
        boundary = -STIPULATED_BENEFIT
        null = region(axis, boundary)
        statement = label(f"Null  ·  mortality difference ≥ {fmt(boundary)} pp", 0, 1.62, 44)
        self.swap(VGroup(needed, q), VGroup(null, statement))
        self.mark("meaningful-superiority-null")
        self.at("claims", 3)
        second = IntervalGlyph(axis, -3.55, Interval(-3.88, -3.22), annotated=False)
        another = label("A different schematic 95% CI", 1.32, .45, 37)
        self.swap(VGroup(example, first), VGroup(second, another))
        self.mark("entirely-beyond-required-benefit")
        self.at("claims", 4)
        excess = label("Claim  ·  loss below a chosen threshold", 0, 1.62, 45)
        loss = region(axis, PRESPECIFIED_EXAMPLE_MARGIN, right=False)
        self.swap(VGroup(null, statement, second, another), VGroup(excess, loss))
        self.mark("exclude-specified-loss")
        self.at("claims", 5)
        eq = VGroup(
            limit_line(axis, -STIPULATED_BENEFIT), limit_line(axis, STIPULATED_BENEFIT),
            bracket(axis.x(-STIPULATED_BENEFIT), axis.x(STIPULATED_BENEFIT), .28, AMBER, height=.10),
            label("Equivalence claim  ·  between two stipulated bounds", 0, 1.62, 43),
            label("−3 pp", axis.x(-STIPULATED_BENEFIT), 1.20, 37, AMBER),
            label("+3 pp", axis.x(STIPULATED_BENEFIT), 1.20, 37, AMBER),
        )
        self.swap(VGroup(excess, loss), eq)
        self.mark("two-bound-equivalence")

        self.at("reason", 1)
        why = prompt("What would change if we knew the answer?")
        self.swap(eq, why)
        self.at("reason", 2)
        self.hide(why)
        self.swap(heading, header(title, TRIAL))
        self.show(ci)
        self.mark("original-result-restored")


def token_bundles(reduction, weight):
    tokens, equivalents = VGroup(), VGroup()
    n_groups = round(reduction / weight)
    for x in (-3.85, 0, 3.85)[:n_groups]:
        marks = []
        for k in range(weight):
            icon = Square(side_length=.24, stroke_width=2, color=NEW, fill_opacity=.66)
            marks.append(icon.move_to(point(x + .35*(k-(weight-1)/2), .41)))
        tokens.add(VGroup(*marks))
        marker = Square(side_length=.29, stroke_width=3, color=INK, fill_opacity=.19).rotate(PI / 4)
        equivalents.add(marker.move_to(point(x, -.64)))
    return tokens, equivalents


def gain_axis(axis, value):
    return VGroup(limit_line(axis, value, color=TEAL, top=1.05),
                  label(f"Break-even {fmt(value, signed=True)} pp", axis.x(value), 1.29, 41, TEAL))


class Utility(NarratedScene):
    def chapter(self):
        self.add(header("What would justify a switching threshold?",
                        "Stipulated trade-off  ·  1-year outcomes"))
        facts = fixed_consequences(WORLD_A, y=.54)
        self.at("consequences", 1)
        self.show(facts[0])
        self.at("consequences", 2)
        self.show(facts[1])
        self.at("consequences", 3)
        question = prompt("How would we weigh those consequences?")
        self.show(question)
        self.mark("active-treatment-trade-off")

        self.at("derive", 0)
        gain = WORLD_A.toxicities_avoided
        tokens, equivalents = token_bundles(gain, TOXICITIES_PER_DEATH)
        trade_header = label(
            "Avoiding five toxicities is valued like avoiding one death", 0, 1.64, 44, bold=True,
        )
        token_guide = label(f"{fmt(gain)} toxicities avoided  ·  groups of {TOXICITIES_PER_DEATH}",
                            0, .94, 39, NEW)
        self.swap(VGroup(facts, question), VGroup(trade_header, token_guide, tokens))
        self.at("derive", 2)
        preferences = label("Hypothetical preference weights  ·  additive utility", 0, -1.85, 38, MUTED)
        self.show(preferences)
        self.at("derive", 4)
        guides = VGroup(*(arrow(x, .16, x, -.35, MUTED) for x in (-3.85, 0, 3.85)))
        self.play(FadeIn(guides),
                  *[TransformFromCopy(group, unit) for group, unit in zip(tokens, equivalents, strict=True)],
                  run_time=.56)
        units = label(f"{fmt(UTILITY_BREAK_EVEN)} death-equivalent units per 100", 0, -1.14, 44, bold=True)
        self.show(units)
        self.mark("three-preference-units")
        self.at("derive", 5)
        break_even = label(f"Break-even mortality loss  ·  {fmt(UTILITY_BREAK_EVEN)} pp", 0, -1.88, 49, TEAL)
        self.swap(preferences, break_even)
        self.mark("break-even-three")

        self.at("apply", 0)
        axis, zero, ci = trial_display()
        threshold = gain_axis(axis, UTILITY_BREAK_EVEN)
        assumption = label("Trial estimate  ·  assume the toxicity gain is known", 0, 1.83, 42)
        self.swap(VGroup(trade_header, token_guide, tokens, equivalents, guides, units, break_even),
                  VGroup(axis, zero, ci, threshold, assumption))
        self.mark("threshold-crosses-observed-ci")
        self.at("apply", 2)
        estimate, benefit_ci = net_benefit(OBSERVED, UTILITY_BREAK_EVEN)
        summary = VGroup(
            label("Net gain  ·  death-equivalent units per 100", -3.05, -1.99, 37,
                  MUTED, width=5.85),
            label(f"{fmt(estimate, signed=True)}   ·   "
                  f"95% CI {fmt(benefit_ci.lower, 1, signed=True)} to "
                  f"{fmt(benefit_ci.upper, 1, signed=True)}", 3.12, -1.99, 44, bold=True, width=5.9),
        )
        self.show(summary)
        self.mark("net-gain-and-uncertainty")

        self.at("uncertain", 0)
        lower = gain_axis(axis, break_even_loss(SMALLER_TOXICITY_GAIN, TOXICITIES_PER_DEATH))
        smaller_gain_label = label("Only five toxicities avoided per 100", 0, 1.85, 45)
        self.swap(VGroup(threshold, summary, assumption), VGroup(lower, smaller_gain_label))
        self.mark("break-even-one")
        self.at("uncertain", 2)
        joint = VGroup(
            plain_result("Measure jointly", "Mortality difference", -3.16, 1.13),
            plain_result("Measure jointly", "Toxicity difference", 3.16, 1.13),
            line(-3.16, .65, -3.16, .11), line(3.16, .65, 3.16, .11),
            bracket(-3.16, 3.16, .11, GUIDE, height=.095, width=2.4),
            label("Carry the covariance into net benefit", 0, -.53, 47, bold=True),
        )
        self.swap(VGroup(axis, zero, ci, lower, smaller_gain_label), joint)
        self.at("uncertain", 4)
        self.show(label("Use the original margin for the confirmatory test", 0, -1.76, 39, MUTED))
        self.mark("joint-uncertainty")


class Regulation(NarratedScene):
    def chapter(self):
        self.add(header("The case for a regulatory efficacy floor",
                        "Two decisions with different consequences"))
        available = VGroup(
            panel(-3.17, .57, 5.93, 2.04),
            label("Regulatory decision", -3.17, 1.21, 40, MUTED),
            label("Make available?", -3.17, .54, 53, bold=True),
            label("Another effective option", -3.17, -.10, 38, MUTED),
        )
        choose = VGroup(
            panel(3.17, .57, 5.93, 2.04),
            label("Clinical decision", 3.17, 1.21, 40, MUTED),
            label("Switch this patient?", 3.17, .54, 53, bold=True, width=5.46),
            label("Outcomes across available options", 3.17, -.10, 37, MUTED, width=5.46),
        )
        self.at("availability", 1)
        self.show(available)
        self.at("availability", 3)
        self.show(choose)
        self.mark("approval-and-switching")

        self.at("margins", 0)
        scale = VGroup(
            label("Efficacy loss versus standard", 0, 1.78, 44, bold=True),
            arrow(-5.47, -.06, 5.64, -.06, GUIDE),
            label("No loss", -5.47, -.41, 35, MUTED),
            label("Increasing loss", 4.47, -.41, 35, MUTED),
        )
        self.swap(VGroup(available, choose), scale)
        self.at("margins", 2)
        m1 = VGroup(
            line(4.08, -.19, 4.08, .10, GUIDE, 4, dashed=True),
            label("M1", 4.08, 1.18, 47, bold=True),
            label("Conservative benefit", 4.08, .63, 36, MUTED, width=4.38),
            label("of standard over placebo", 4.08, .25, 34, MUTED, width=4.38),
        )
        self.show(m1)
        self.mark("conservative-m1")
        self.at("margins", 4)
        m2 = VGroup(
            line(-1.32, -.19, -1.32, .14, AMBER, 4, dashed=True),
            label("M2", -1.32, 1.18, 47, AMBER, bold=True),
            label("Justified loss limit", -1.32, .61, 38, AMBER),
            bracket(-1.32, 4.08, -.73, INK, width=3.3),
            label("Benefit retained at that boundary", 1.38, -1.07, 37, MUTED),
        )
        self.show(m2)
        self.mark("m2-retains-efficacy")
        self.at("margins", 5)
        assumptions = label("Comparable trials, constancy and assay sensitivity", 0, -1.60, 40, MUTED)
        self.show(assumptions)
        self.at("margins", 7)
        safety = label("Evaluate safety separately", 0, -2.11, 37, bold=True)
        self.show(safety)
        self.mark("historical-assumptions-and-safety")

        self.at("why", 0)
        q = label("Why this efficacy floor?", 0, 1.35, 57, bold=True)
        self.swap(VGroup(scale, m1, m2, assumptions, safety), q)
        self.at("why", 1)
        retained = VGroup(
            *(plain_result("Benefit retained", fraction, x, .13, width=3.17)
              for x, fraction in ((-3.7, "One third"), (0, "One half"), (3.7, "90%"))),
            label("Illustrative candidates  ·  choose for the setting", 0, -1.09, 40, MUTED),
        )
        self.show(retained)
        self.mark("policy-choice")

        self.at("floor", 0)
        costs = VGroup(
            label("Regulatory efficacy floor", 0, 1.39, 54, bold=True),
            label("Loss of efficacy", -3.11, .51, 45),
            label("Loss of access", 3.11, .51, 45),
            label("Risk of approving a weak treatment", -3.11, -.02, 37, MUTED, width=5.74),
            label("Risk of denying a useful treatment", 3.11, -.02, 37, MUTED, width=5.74),
            line(-5.98, -.61, 5.98, -.61),
        )
        self.swap(VGroup(q, retained), costs)
        self.at("floor", 3)
        self.show(label("Clinical switching threshold", 0, -1.14, 49, TEAL, bold=True),
                  label("Patient-level trade-off between available treatments", 0, -1.74, 39, MUTED))
        self.mark("floor-and-threshold")


def truth_display(axis, *, boundary, above):
    ci = OBSERVED.interval
    supported = ci.above(boundary) if above else ci.below(boundary)
    direction = ">" if above else "<"
    side = region(axis, boundary, right=above, label_value=False)
    return VGroup(
        side,
        label(f"Claim   θ {direction} {fmt(boundary, signed=True)} pp", -3.40, 1.55, 47, bold=True),
        label("Whole interval fits" if supported else "Interval crosses boundary",
              2.88, 1.55, 44, width=6.04),
    )


class IntervalClaims(NarratedScene):
    def chapter(self):
        self.add(header("Make claims that hold across the interval", TRIAL))
        axis, zero, ci = trial_display()
        self.add(axis, zero, ci)
        self.at("whole", 3)
        question = prompt("Which statements hold across this interval?")
        self.show(question)
        self.mark("whole-interval-question")

        cases = [(0, True), (PRESPECIFIED_EXAMPLE_MARGIN, False), (3, False), (1, True)]
        old = question
        for i, (boundary, above) in enumerate(cases):
            self.at("regions", i)
            new = truth_display(axis, boundary=boundary, above=above)
            self.swap(old, new)
            old = new
            self.mark(f"truth-region-{'above' if above else 'below'}-{boundary}")
        self.at("regions", 4)
        unresolved = label("Neither stronger claim holds across the interval",
                           0, -2.00, 38, MUTED, width=12.15)
        self.show(unresolved)
        self.mark("stronger-claims-unresolved")

        self.at("coverage", 0)
        explanation = VGroup(
            label("If the interval covers the true effect,", 0, 1.71, 45, bold=True),
            label("every claim shared by its values holds for the truth.", 0, 1.12, 42),
        )
        self.swap(VGroup(old, unresolved), explanation)
        self.at("coverage", 4)
        possible = label("Values outside the interval remain possible", 0, -1.99, 40, MUTED)
        self.show(possible)
        self.mark("coverage-and-compatibility")

        self.at("decision", 0)
        rule = label("A prespecified rule governs confirmatory testing", 0, 1.61, 43, bold=True)
        self.swap(explanation, rule)
        self.at("decision", 2)
        plausible = label("Switching also depends on other outcomes and preferences",
                          0, -2.02, 39, MUTED, width=12.10)
        threshold = VGroup(limit_line(axis, UTILITY_BREAK_EVEN, color=TEAL, top=1.07),
                           label("Break-even threshold in the example", 0, 1.61, 43, TEAL))
        self.swap(VGroup(rule, possible), VGroup(threshold, plausible))
        self.mark("interpretation-is-a-separate-decision")


class Reporting(NarratedScene):
    def chapter(self):
        self.add(header("Report what the trial establishes", "Fictional abstract  ·  same synthetic trial"))
        axis, zero, ci = trial_display()
        self.add(axis, zero, ci)
        background = panel(0, 1.56, 11.68, .91)
        margin = PRESPECIFIED_EXAMPLE_MARGIN
        conventional = VGroup(
            label("Conclusion  ·  New treatment was noninferior", 0, 1.74, 48, bold=True, width=11.27),
            label(f"Prespecified margin {margin:g} pp", 0, 1.34, 35, MUTED),
        )
        self.at("label", 1)
        self.show(background, conventional)
        self.at("label", 3)
        question = prompt("What does that label tell you about mortality?")
        self.show(question)
        self.mark("label-led-abstract")

        self.at("estimate", 0)
        estimation = VGroup(
            label("Conclusion  ·  Higher estimated mortality with new treatment", 0, 1.74, 46,
                  bold=True, width=11.27),
            label(f"Upper confidence limit {fmt(OBSERVED.interval.upper, 1, signed=True)} pp",
                  0, 1.34, 35, MUTED),
        )
        self.hide(question)
        self.swap(conventional, estimation)
        self.mark("estimate-led-abstract")
        self.at("estimate", 4)
        implications = label("Smaller mortality increases could still matter", 0, -2.00, 43, MUTED)
        self.show(implications)
        self.mark("losses-still-compatible")

        self.at("questions", 0)
        prompts = (
            label("What did the trial estimate, and how precisely?", -5.68, 1.30, 51, bold=True, align="left"),
            label("Why would this boundary matter?", -5.68, .39, 51, bold=True, align="left"),
            label("What compensating benefits were demonstrated?", -5.68, -.52, 51, bold=True,
                  align="left"),
        )
        self.swap(VGroup(background, estimation, implications, axis, zero, ci), prompts[0])
        for index in (1, 2):
            self.at("questions", index)
            self.show(prompts[index])
        self.mark("three-reading-questions")

        self.at("close", 0)
        close = VGroup(
            label("What would make the answer matter?", 0, 1.14, 63, bold=True),
            label("If a margin lacks justification,", 0, .09, 52),
            label("estimate the effect and report its uncertainty.", 0, -.67, 52),
        )
        self.swap(VGroup(*prompts), close)
        self.mark("closing-hold")
