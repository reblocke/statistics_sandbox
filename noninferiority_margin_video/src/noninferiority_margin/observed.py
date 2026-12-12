"""Two questions posed to the same fixed estimator and interval."""

from manim import DOWN, FadeIn, FadeOut, Transform, VGroup

from .fixtures import ILLUSTRATIVE_MARGINS, OBSERVED, PRESPECIFIED_EXAMPLE_MARGIN
from .calculations import ALPHA, BOUNDARY_TOL_PP
from .style import (
    GUIDE, MUTED, NarratedScene, fmt, header, label, limit_line, mortality_axis, observed_glyph,
    panel, plain_result, prompt, region,
)

TRIAL = "Synthetic trial estimate  ·  1-year mortality"


def trial_display():
    axis = mortality_axis()
    return axis, limit_line(axis, 0, color=GUIDE, top=.32, width=2.5), observed_glyph(axis)


def margin_move(scene, old, new):
    """Move only the crossing and right-hand band. Keep all trial marks fixed."""
    old_label = old[2]
    scene.hide(old_label, seconds=.16)
    scene.play(Transform(old[0], new[0]), Transform(old[1], new[1]), run_time=.57)
    scene.show(new[2], seconds=.16)
    old.remove(old_label)
    old.add(new[2])
    scene.remove(new[2])
    scene.add(old)


def verdict_row():
    cards = VGroup()
    for x, threshold in zip((-4.13, 0, 4.13), ILLUSTRATIVE_MARGINS, strict=True):
        excluded = OBSERVED.meets_ni(threshold)
        cards.add(plain_result(f"{fmt(threshold, signed=True)} pp or more",
                               "Excluded" if excluded else "Still compatible",
                               x, 1.50, width=3.84))
    return cards


class Opening(NarratedScene):
    def chapter(self):
        axis, zero, ci = trial_display()
        self.add(header("You can test almost any hypothesis", TRIAL))

        self.at("opening", 0, offset=.45)
        self.show(axis, zero)
        self.at("opening", 3)
        self.show(ci[0], ci[1])
        self.at("opening", 4)
        self.show(*ci[2:])
        self.mark("opening-ci")

        self.at("candidates", 0)
        null = region(axis, ILLUSTRATIVE_MARGINS[0])
        test = label("Test increases at or beyond the boundary", 0, 1.66, 42, MUTED)
        self.show(null, test)
        self.mark("candidate-3")
        for n, value in enumerate(ILLUSTRATIVE_MARGINS[1:], 1):
            self.at("candidates", n)
            margin_move(self, null, region(axis, value))
            self.mark(f"candidate-{value}")
        self.at("candidates", 3)
        question = prompt("Which increases can we rule out?")
        self.show(question)
        self.mark("prediction-hold")

        self.at("reveal", 1)
        decisions = verdict_row()
        alpha = label(f"One-sided α = {ALPHA:.3f}", 0, -1.99, 39, MUTED)
        self.play(FadeOut(null), FadeOut(test), FadeOut(question), FadeIn(alpha), run_time=.43)
        self.show(decisions)
        self.mark("three-decisions")
        self.at("reveal", 3)
        why = prompt("Which exclusion matters?")
        self.swap(alpha, why)
        self.at("reason", 1)
        self.hide(decisions)
        self.swap(why, prompt("Why this hypothesis?"))
        self.mark("relevance-question")


def current_ni(margin):
    met = OBSERVED.meets_ni(margin)
    condition = "Upper limit below margin" if met else "Upper limit above margin"
    if abs(OBSERVED.interval.upper - margin) <= BOUNDARY_TOL_PP:
        condition = "Upper limit equals margin"
    return VGroup(
        label(condition, -3.08, 1.66, 38, MUTED, width=5.85),
        label("Criterion met" if met else "Criterion not met", 3.21, 1.66, 44, bold=True),
    )


class MovableNull(NarratedScene):
    def chapter(self):
        heading = header("Move the margin, keep the evidence", TRIAL)
        axis, zero, ci = trial_display()
        self.add(heading, axis, zero, ci)
        self.mark("restored-ci")

        self.at("restore", 1)
        margin = PRESPECIFIED_EXAMPLE_MARGIN
        null = region(axis, margin)
        null_text = label(f"Noninferiority null  ·  increase of at least {margin:g} pp", 0, 1.63, 43)
        self.show(null, null_text)
        self.mark("prespecified-margin")

        self.at("both", 0)
        ni = plain_result(f"{margin:g} pp margin", "NI criterion met", -3.08, 1.64)
        self.swap(null_text, ni)
        self.play(null[2].animate.shift(DOWN * .32), run_time=.35)
        self.at("both", 2)
        harm = plain_result("Nominal evidence", "Higher mortality", 3.08, 1.64)
        self.show(harm)
        self.at("both", 3)
        question = prompt("How can both findings hold?")
        self.show(question)
        self.mark("two-compatible-findings")

        self.at("move", 1)
        exercise = label("Sensitivity exercise  ·  same 95% CI", 0, -2.00, 40, MUTED)
        self.play(FadeOut(ni), FadeOut(harm), FadeOut(question), FadeIn(exercise), run_time=.4)
        margin_move(self, null, region(axis, 3))
        self.mark("sensitivity-3-before-verdict")
        self.at("move", 2)
        decision = current_ni(3)
        self.show(decision)
        self.mark("sensitivity-3")
        for cue, value in ((3, 8), (4, OBSERVED.interval.upper)):
            self.at("move", cue)
            self.hide(decision, seconds=.24)
            margin_move(self, null, region(axis, value))
            decision = current_ni(value)
            self.show(decision, seconds=.32)
            self.mark(f"sensitivity-{value}")

        self.at("reason", 0)
        self.hide(null, decision, exercise)
        nominal = label("Above zero  ·  nominal evidence of harm", 0, 1.60, 42, MUTED)
        self.show(nominal)
        self.at("reason", 3)
        self.show(prompt("Why would this loss be acceptable?"))
        self.mark("acceptability-question")
