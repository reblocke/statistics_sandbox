"""Hold the evidence fixed while changing the mortality cutoff."""

from manim import Circle, Transform, VGroup

from .fixtures import (
    ILLUSTRATIVE_MARGINS, NEW_VISITS, OBSERVED, PRESPECIFIED_EXAMPLE_MARGIN, STANDARD_VISITS,
)
from .style import (
    AMBER, BG, GUIDE, MUTED, TEAL, DifferenceAxis, IntervalGlyph, NarratedScene,
    fmt, header, label, limit_line, line, point, prompt, region,
)


def trial_display(result, caption):
    axis = DifferenceAxis(caption=caption)
    ci = IntervalGlyph(axis, result.estimate, result.interval)
    for annotation in ci[2:]:
        annotation.add_background_rectangle(color=BG, opacity=1, buff=.025)
    ci.set_z_index(3)
    return axis, limit_line(axis, 0, color=GUIDE, top=.32, width=2.5), ci


def margin_line(axis, value):
    x = axis.x(value)
    return line(x, axis.y, x, 1.00, AMBER, 5.5, dashed=True)


def moving_margin(axis, value):
    shade, _, number = region(axis, value)
    return shade, margin_line(axis, value), number


class MovableNull(NarratedScene):
    def chapter(self):
        axis, zero, ci = trial_display(OBSERVED, "Extra deaths per 100 at one year, new minus standard")
        first, middle, last = ILLUSTRATIVE_MARGINS
        protocol_x = axis.x(PRESPECIFIED_EXAMPLE_MARGIN)
        protocol = VGroup(margin_line(axis, PRESPECIFIED_EXAMPLE_MARGIN),
                          label(f"Protocol   +{fmt(PRESPECIFIED_EXAMPLE_MARGIN)} pp", protocol_x-.05,
                                1.16, 35, AMBER, align="left", width=3.60, bold=True))
        schedules = label(f"Standard care   {STANDARD_VISITS} visits      New treatment   {NEW_VISITS} visits",
                          0, 1.77, 39)
        saving = prompt(f"{STANDARD_VISITS - NEW_VISITS} fewer clinic visits per person")
        self.add(header("What if the outcome were death?",
                        "Fictional trial 2  ·  Serious illness  ·  Death from any cause by one year"),
                 schedules, axis, zero, ci, protocol, saving)
        self.mark("mortality-protocol")
        self.mark("fixed-trial-interval")

        self.at("trial", 2)
        estimate = prompt(f"Estimated {fmt(OBSERVED.estimate)} more deaths per 100")
        self.swap(saving, estimate)
        self.at("stakes", 0)
        x = axis.x(first)
        ring = Circle(radius=.13, color=TEAL, stroke_width=4.5).move_to(
            point(x, ci[1].get_center()[1])
        ).set_z_index(4)
        possible = label(f"Possible   +{fmt(first)} pp", x+.06, 1.13, 36, TEAL,
                         align="right", width=4.1, bold=True)
        self.show(ring, possible)
        self.mark("compatible-increase")
        self.at("stakes", 2)
        question = prompt("Would four fewer trips justify that mortality risk?")
        self.swap(estimate, question)
        self.mark("mortality-question")
        self.advance(self.beats["stakes"]["cues"][-1]["speech_end"], "mortality question spoken")
        self.mark("prediction-hold-start")

        self.at("margins", 0)
        self.mark("prediction-hold-end")
        origins = label(f"Only +{fmt(PRESPECIFIED_EXAMPLE_MARGIN)} pp was prespecified",
                        0, 1.77, 40, MUTED)
        shade, boundary, value_label = moving_margin(axis, first)
        verdict = prompt("A three-point increase remains possible")
        self.hide(schedules, protocol, ring, possible, question, seconds=.22)
        self.show(origins, shade, boundary, value_label, verdict, seconds=.30)
        self.mark(f"margin-{first}-settled")
        for index, (old, new) in enumerate(((first, middle), (middle, last)), 1):
            self.at("margins", index)
            self.hide(value_label, verdict, seconds=.15)
            target_shade, target_boundary, value_label = moving_margin(axis, new)
            self.mark(f"margin-{old}-to-{new}-start")
            self.play(Transform(shade, target_shade), Transform(boundary, target_boundary), run_time=.90)
            self.mark(f"margin-{old}-to-{new}-end")
            verdict = prompt(f"The interval excludes a loss of {fmt(new)} points or more")
            self.show(value_label, verdict, seconds=.20)
            self.mark(f"margin-{new}-settled")

        self.at("reason", 0)
        self.hide(origins, shade, boundary, value_label, verdict, seconds=.23)
        self.show(schedules, prompt("The survival evidence favors standard care"), seconds=.30)
        self.mark("margin-verdicts")
