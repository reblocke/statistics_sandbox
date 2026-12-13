"""Change the historical comparator while keeping the switching decision fixed."""

from manim import Rectangle, Transform, VGroup

from .calculations import PP
from .fixtures import MINIMUM_RETENTION, WORLD_A, WORLD_B
from .style import (
    AMBER, EDGE, GUIDE, INK, MUTED, NEW, STANDARD, UNTREATED, NarratedScene,
    fmt, header, label, lerp_position, line, point,
)

MORTALITY_SCALE = (0, 25)
CHART_HEIGHT = (-.56, 1.45)
CONTEXT = "Exact hypothetical risks  ·  1-year mortality"


class WorldBars:
    def __init__(self, world):
        self.origin = -5.28
        self.width = 5.38
        x = self.origin
        bottom, top = CHART_HEIGHT
        self.axes = VGroup(
            line(x, bottom, x, top, GUIDE, 2.2),
            line(x, bottom, x+self.width, bottom, GUIDE, 2.2),
        )
        for risk in range(0, 26, 5):
            y = self.y(risk)
            if risk:
                self.axes.add(line(x, y, x+self.width, y, EDGE, 1.3))
            self.axes.add(label(f"{risk}%", x-.16, y, 34, MUTED, align="right"))
        self.untreated = self.bar("Untreated", world.untreated, .18, UNTREATED, .64)
        self.standard = self.bar("Standard", world.standard, .48, STANDARD, .88)
        self.new = self.bar("New", world.new, .78, NEW, .93)

    def y(self, risk_percent):
        return lerp_position(risk_percent, MORTALITY_SCALE, CHART_HEIGHT)

    def bar(self, name, risk, position, color, opacity):
        x = self.origin + position * self.width
        bottom = CHART_HEIGHT[0]
        top = self.y(PP*risk)
        width = self.width*.14
        rect = Rectangle(
            width=width, height=top-bottom, fill_color=color, fill_opacity=opacity,
            stroke_color=color, stroke_width=2,
        ).move_to(point(x, (bottom+top)/2))
        return VGroup(rect, label(f"{PP*risk:.0f}%", x, top+.23, 34, bold=True),
                      label(name, x, bottom-.28, 35, MUTED, width=self.width*.24))


def world_title(name):
    return label(f"World {name}", -2.63, 1.81, 41, bold=True)


def fixed_consequences(world):
    x = 3.35
    return VGroup(
        label("Switch from standard to new", x, 1.79, 38, MUTED, width=5.72),
        label(f"{fmt(world.switching_loss, signed=True)} deaths per 100", x, 1.06, 55,
              INK, bold=True, width=5.72),
        label(f"{fmt(world.toxicities_avoided)} fewer serious nonfatal", x, .38, 40,
              bold=True, width=5.72),
        label("toxicities per 100", x, -.20, 40, bold=True, width=5.72),
    )


def rule_labels(name, world, x):
    allowance = fmt(world.permitted_loss(MINIMUM_RETENTION), 1, signed=True)
    verdict = "Meets" if world.meets_point_rule(MINIMUM_RETENTION) else "Fails"
    return VGroup(
        label(f"World {name}  ·  {allowance} pp", x+.42, -1.98, 41,
              AMBER, bold=True, align="right", width=3.65),
        label(verdict, x+.72, -1.98, 37, bold=True, align="left", width=1.76),
    )


class HistoricalEfficacy(NarratedScene):
    def chapter(self):
        bars = WorldBars(WORLD_A)
        world = world_title("A")
        fixed = fixed_consequences(WORLD_A)
        self.add(header("Would the treatment choice change?", CONTEXT),
                 bars.axes, *bars.untreated, bars.standard, bars.new, world, fixed)
        rule = label(f"Loss allowed under {MINIMUM_RETENTION:.0%} preservation",
                     0, -1.40, 37, MUTED)
        self.add(rule)
        self.mark("world-a-start")

        self.at("world", 3)
        first = rule_labels("A", WORLD_A, 0)
        self.show(first, seconds=.32)
        self.mark("world-a-preservation-and-toxicity")

        self.at("change", 0)
        other = WorldBars(WORLD_B)
        self.hide(rule, first, bars.untreated[1], world, seconds=.20)
        self.mark("untreated-change-start")
        self.play(Transform(bars.untreated[0], other.untreated[0]), run_time=1.0)
        self.mark("untreated-change-end")
        self.show(other.untreated[1], world_title("B"), seconds=.27)
        self.mark("world-b-active-bars-fixed")

        self.at("change", 1)
        question = label("Would switching now improve survival?", 0, -1.66, 49,
                         bold=True, width=11.80)
        self.show(question, seconds=.32)
        self.mark("world-b-question")
        self.advance(self.beats["change"]["cues"][-1]["speech_end"], "world B question spoken")
        self.mark("world-b-prediction-hold-start")

        self.at("consequence", 0)
        self.mark("world-b-prediction-hold-end")
        comparison = VGroup(rule, rule_labels("A", WORLD_A, -3.20),
                            rule_labels("B", WORLD_B, 3.20))
        self.swap(question, comparison, seconds=.45)
        self.mark("different-historical-allowances")
        self.mark("opposite-rule-verdicts")
        self.at("consequence", 1)
        self.mark("same-nonfatal-outcomes")
        self.at("consequence", 2)
        survival = label("Mortality is lower with standard care in both worlds",
                         0, -1.66, 46, bold=True, width=12.05)
        self.swap(comparison, survival)
        self.mark("same-survival-loss")

        self.at("availability", 0)
        availability = label("Availability  ·  New treatment or no treatment",
                             0, -1.46, 46, bold=True, width=11.90)
        self.swap(survival, availability)
        self.mark("availability-comparison")
        self.at("availability", 1)
        self.show(label("Justify the efficacy threshold", 0, -2.02, 38, MUTED))
        self.mark("availability-justification")
