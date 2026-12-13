"""Compare three mortality margins against one fixed estimate and interval."""

from manim import FadeIn, FadeOut, Transform, VGroup

from .fixtures import ILLUSTRATIVE_MARGINS, OBSERVED, PRESPECIFIED_EXAMPLE_MARGIN
from .style import (
    AMBER, BG, GUIDE, MUTED, NarratedScene, fmt, header, label, limit_line,
    line, mortality_axis, observed_glyph, panel, plain_result, prompt, region,
)

TRIAL = "Fictional trial  ·  1-year mortality"
ORIGINAL_CONCLUSION = "New treatment was noninferior"


def trial_display():
    axis = mortality_axis()
    ci = observed_glyph(axis)
    # Let a threshold cross the interval without drawing through its annotations.
    for annotation in ci[2:]:
        annotation.add_background_rectangle(color=BG, opacity=1, buff=.025)
    ci.set_z_index(3)
    return axis, limit_line(axis, 0, color=GUIDE, top=.32, width=2.5), ci


def protocol_marker(axis):
    margin = PRESPECIFIED_EXAMPLE_MARGIN
    x = axis.x(margin)
    return VGroup(
        line(x, axis.y, x, 1.03, AMBER, 4, dashed=True),
        label(f"Protocol margin {fmt(margin, signed=True)} pp", x + .12, 1.00,
              35, AMBER, align="left"),
    )


def moving_margin(axis, value):
    shade, _, number = region(axis, value)
    x = axis.x(value)
    # The opaque annotation backgrounds protect the fixed CI text as this guide crosses it.
    boundary = line(x, axis.y, x, 1.00, AMBER, 5.5, dashed=True)
    return shade, boundary, number


def abstract_excerpt(conclusion, detail=None):
    card = VGroup(
        panel(0, 1.70, 12.24, .84),
        label("Abstract conclusion", -5.94, 1.70, 35, MUTED, align="left", width=2.90),
        line(-2.86, 1.36, -2.86, 1.94),
        label(conclusion, -2.62, 1.88 if detail else 1.70, 31 if detail else 43, bold=True,
              align="left", width=8.55),
    )
    if detail:
        card.add(label(detail, -2.62, 1.48, 25, MUTED, align="left", width=8.55))
    return card


class MovableNull(NarratedScene):
    def chapter(self):
        axis, zero, ci = trial_display()
        count = label(f"Estimated {fmt(OBSERVED.estimate)} more deaths per 100", 0, 1.65, 46, bold=True)
        self.add(header("Why test this margin?", TRIAL), axis, zero, ci, count)
        self.mark("fixed-trial-interval")

        self.at("question", 1)
        protocol = PRESPECIFIED_EXAMPLE_MARGIN
        why = prompt(f"Why put the cutoff at {fmt(protocol)} extra deaths per 100?")
        self.show(why)
        self.mark("why-five-extra-deaths")
        self.at("question", 2)
        chosen = label(f"Prespecified mortality margin   {fmt(protocol, signed=True)} pp",
                       0, 1.65, 42, bold=True)
        self.swap(count, chosen)

        self.at("margins", 0)
        first, middle, last = ILLUSTRATIVE_MARGINS
        comparisons = label(f"Prespecified   {fmt(protocol, signed=True)} pp      ·      "
                            f"Illustrative   {fmt(first, signed=True)} and {fmt(last, signed=True)} pp",
                            0, 1.65, 40)
        guide = label("Shading marks increases at or above the margin", 0, -2.04, 42, MUTED)
        shade, boundary, value_label = moving_margin(axis, first)
        self.play(FadeOut(chosen), FadeOut(why), FadeIn(comparisons), FadeIn(guide),
                  FadeIn(shade), FadeIn(boundary), FadeIn(value_label), run_time=.45)
        self.mark(f"margin-{first}-settled")
        for index, (old, new) in enumerate(((first, middle), (middle, last)), 1):
            self.at("margins", index)
            self.hide(value_label, seconds=.15)
            target_shade, target_boundary, value_label = moving_margin(axis, new)
            self.mark(f"margin-{old}-to-{new}-start")
            self.play(Transform(shade, target_shade), Transform(boundary, target_boundary), run_time=.90)
            self.mark(f"margin-{old}-to-{new}-end")
            self.show(value_label, seconds=.20)
            self.mark(f"margin-{new}-settled")

        self.at("margins", 3)
        prediction = prompt("Which increases can the trial rule out?")
        self.swap(guide, prediction)
        self.advance(self.beats["margins"]["cues"][-1]["speech_end"], "prediction pause")
        self.mark("prediction-hold-start")
        self.at("verdict", 0)
        self.mark("prediction-hold-end")
        decisions = VGroup()
        for x, margin in zip((-4.13, 0, 4.13), ILLUSTRATIVE_MARGINS, strict=True):
            origin = "protocol" if margin == protocol else "illustrative"
            verdict = "Excluded" if OBSERVED.meets_ni(margin) else "Still compatible"
            decisions.add(plain_result(f"{fmt(margin, signed=True)} pp  ·  {origin}", verdict,
                                       x, 1.57, width=3.84))
        self.play(FadeOut(shade), FadeOut(boundary), FadeOut(value_label), FadeOut(comparisons),
                  FadeOut(prediction), FadeIn(decisions), run_time=.42)
        self.mark("margin-verdicts")

        self.at("verdict", 1)
        equal = label("At 0 pp, both treatments have the same mortality", 0, 1.65, 41)
        self.swap(decisions, equal)
        self.mark("zero-means-equal-mortality")
        self.at("reason", 0)
        benefit = prompt("What benefit would make a loss worth accepting?")
        self.show(benefit)
        self.at("reason", 1)
        criterion = label("A margin above the upper limit meets the test criterion", 0, 1.65, 41)
        self.swap(equal, criterion)
        self.mark("clinical-reason-for-a-loss")
