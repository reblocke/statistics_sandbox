"""Read the protocol margin and the mortality estimate from the same trial."""

from manim import VGroup

from .fixtures import OBSERVED, PRESPECIFIED_EXAMPLE_MARGIN
from .style import (
    AMBER, BG, GUIDE, MUTED, NarratedScene, fmt, header, label, limit_line,
    line, mortality_axis, observed_glyph, panel, prompt,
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
        abstract = abstract_excerpt(ORIGINAL_CONCLUSION)
        self.add(header("What did the trial rule out?", TRIAL), axis, zero, ci,
                 protocol_marker(axis), abstract)
        self.mark("opening-result-and-protocol")

        self.at("abstract", 1)
        count = label(f"Estimated {fmt(OBSERVED.estimate)} more deaths per 100 patients",
                      0, -2.02, 43, bold=True)
        self.show(count)
        self.mark("estimated-deaths-per-hundred")

        low, high = OBSERVED.interval.lower, OBSERVED.interval.upper
        self.at("protocol", 0)
        margin = PRESPECIFIED_EXAMPLE_MARGIN
        result = abstract_excerpt("Noninferiority criterion met",
                                  f"Upper limit {fmt(high, 1, signed=True)} pp is below {fmt(margin, signed=True)} pp")
        self.swap(abstract, result)
        self.mark("prespecified-margin-met")

        self.at("interval", 0)
        interval = label(f"95% CI from {fmt(low, 1)} to {fmt(high, 1)} more deaths per 100",
                         0, -2.02, 42)
        self.swap(count, interval)
        self.at("interval", 1)
        direction = label("The entire interval favors standard care for survival",
                          0, -2.02, 43, bold=True)
        self.swap(interval, direction)
        self.mark("interval-above-zero")

        self.at("judgment", 2)
        self.swap(direction, prompt("What benefit would justify a mortality increase?"))
        self.mark("clinical-reason-for-a-loss")
