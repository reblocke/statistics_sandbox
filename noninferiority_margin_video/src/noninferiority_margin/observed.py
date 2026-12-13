"""What does a noninferiority verdict add to this trial's mortality interval?"""

from manim import FadeIn, FadeOut, Transform, VGroup

from .fixtures import ILLUSTRATIVE_MARGINS, OBSERVED, PRESPECIFIED_EXAMPLE_MARGIN
from .style import (
    AMBER, BG, GUIDE, MUTED, NarratedScene, fmt, header, label, limit_line,
    line, mortality_axis, observed_glyph, panel, prompt, region,
)

TRIAL = "Fictional trial  ·  1-year all-cause mortality"
ORIGINAL_CONCLUSION = "The new treatment was noninferior."


def trial_display():
    axis = mortality_axis()
    ci = observed_glyph(axis)
    # The boundary can cross the CI without obscuring its endpoint labels.
    for annotation in ci[2:]:
        annotation.add_background_rectangle(color=BG, opacity=1, buff=.025)
    ci.set_z_index(3)
    return axis, limit_line(axis, 0, color=GUIDE, top=.32, width=2.5), ci


def moving_margin(axis, value):
    shade, _, number = region(axis, value)
    x = axis.x(value)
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
        card.add(label(detail, -2.62, 1.48, 31, MUTED, align="left", width=8.55))
    return card


class MovableNull(NarratedScene):
    def chapter(self):
        axis, zero, ci = trial_display()
        abstract = abstract_excerpt(ORIGINAL_CONCLUSION)
        effect = prompt(f"Estimated {fmt(OBSERVED.estimate)} more deaths per 100 at one year")
        self.add(header("What did the test teach us?", TRIAL), axis, zero, ci, abstract, effect)
        self.mark("fixed-trial-interval")
        self.mark("opening-abstract")

        self.at("abstract", 2)
        question = prompt("Why switch if more people are expected to die?")
        self.swap(effect, question)
        self.mark("reason-to-switch")

        self.at("margins", 0)
        first, middle, last = ILLUSTRATIVE_MARGINS
        origins = label(f"Protocol margin   +{fmt(PRESPECIFIED_EXAMPLE_MARGIN)} pp"
                        f"     ·     Other hypotheses   +{fmt(first)} and +{fmt(last)} pp",
                        0, 1.65, 39)
        guide = prompt("Suppose we tested a different loss")
        shade, boundary, value_label = moving_margin(axis, first)
        self.play(FadeOut(abstract), FadeOut(question), FadeIn(origins), FadeIn(guide),
                  FadeIn(shade), FadeIn(boundary), FadeIn(value_label), run_time=.42)
        self.mark(f"margin-{first}-settled")
        for index, (old, new) in enumerate(((first, middle), (middle, last)), 1):
            self.at("margins", index)
            self.hide(value_label, seconds=.12)
            target_shade, target_boundary, value_label = moving_margin(axis, new)
            self.mark(f"margin-{old}-to-{new}-start")
            self.play(Transform(shade, target_shade), Transform(boundary, target_boundary), run_time=.90)
            self.mark(f"margin-{old}-to-{new}-end")
            self.show(value_label, seconds=.18)
            self.mark(f"margin-{new}-settled")

        self.at("margins", 3)
        why = prompt("Which loss would matter to rule out?")
        self.swap(guide, why)
        self.advance(self.beats["margins"]["cues"][-1]["speech_end"], "reflection pause")
        self.mark("prediction-hold-start")
        self.at("reason", 0)
        self.mark("prediction-hold-end")
        answer = label(f"+{fmt(first)} pp remains compatible."
                       f"  +{fmt(middle)} and +{fmt(last)} pp lie outside the interval.",
                       0, 1.66, 41, width=12.08, bold=True)
        self.play(FadeOut(shade), FadeOut(boundary), FadeOut(value_label), FadeOut(origins),
                  FadeIn(answer), run_time=.42)
        self.mark("margin-verdicts")
        self.at("reason", 1)
        self.swap(answer, abstract)
        self.at("reason", 2)
        relevance = prompt("What uncertainty would that answer resolve?")
        self.swap(why, relevance)
        self.mark("independent-reason")
