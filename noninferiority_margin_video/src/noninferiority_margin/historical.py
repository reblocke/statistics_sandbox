"""The two active strategies keep the same outcomes when untreated risk changes."""

from fractions import Fraction

from manim import FadeIn, FadeOut, Rectangle, Transform, VGroup

from .fixtures import MINIMUM_RETENTION, WORLD_A, WORLD_B
from .calculations import PP
from .style import (
    AMBER, EDGE, GUIDE, INK, MUTED, NEW, STANDARD, UNTREATED, NarratedScene,
    fmt, header, label, lerp_position, line, panel, point, prompt,
)

MORTALITY_SCALE = (0, 25)
CHART_HEIGHT = (-.56, 1.45)


class WorldBars:
    def __init__(self, world, *, x=-5.28, width=5.38):
        self.world = world
        self.origin = x
        self.width = width
        bottom, top = CHART_HEIGHT
        self.axes = VGroup(
            line(x, bottom, x, top, GUIDE, 2.2),
            line(x, bottom, x+width, bottom, GUIDE, 2.2),
        )
        for risk in range(0, 26, 5):
            y = self.y(risk)
            if risk:
                self.axes.add(line(x, y, x+width, y, EDGE, 1.3))
            self.axes.add(label(f"{risk}%", x-.16, y, 34, MUTED, align="right"))
        self.untreated = self.bar("None", world.untreated, .18, UNTREATED, .64)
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
                      label(name, x, bottom-.28, 35, MUTED, width=self.width*.28))

    def all(self):
        return VGroup(self.axes, self.untreated, self.standard, self.new)

    def braces(self, world):
        def vertical_brace(x, from_risk, to_risk, color):
            y0, y1 = self.y(PP*from_risk), self.y(PP*to_risk)
            return VGroup(line(x, y0, x, y1, color, 2.5),
                          line(x-.055, y0, x+.055, y0, color, 2.5),
                          line(x-.055, y1, x+.055, y1, color, 2.5))

        x = self.origin + self.width
        return VGroup(
            vertical_brace(x-.60, world.standard, world.untreated, GUIDE),
            vertical_brace(x-.34, world.new, world.untreated, MUTED),
            vertical_brace(x-.08, world.standard, world.new, NEW),
        )


def retention_percent(world):
    fraction = Fraction(PP * world.fraction_retained()).limit_denominator(100)
    return "33⅓%" if fraction == Fraction(100, 3) else f"{float(fraction):.0f}%"


def stat_row(title, value, y, color=MUTED):
    return VGroup(
        label(title, .58, y, 36, color, align="left", width=3.64),
        label(value, 6.05, y, 35, bold=True, align="right"),
    )


def historical_rows(world):
    return VGroup(
        stat_row("Standard benefit", f"{fmt(world.historical_benefit)} pp", 1.12),
        stat_row("New benefit", f"{fmt(world.retained_benefit)} pp", .64),
    )


def historical_rule(world):
    allowed = world.permitted_loss(MINIMUM_RETENTION)
    return VGroup(
        stat_row("Benefit retained", retention_percent(world), .20),
        stat_row("50% rule allows", f"{fmt(allowed, 1)} pp", -.30, AMBER),
    )


def fixed_consequences(world, *, y=-1.78):
    return VGroup(
        label(f"{fmt(world.switching_loss, signed=True)} deaths per 100", -3.05, y, 45, INK, bold=True),
        label(f"{fmt(world.toxicities_avoided)} fewer serious toxicities per 100", 2.91, y, 41,
              bold=True, width=6.1),
    )


class HistoricalEfficacy(NarratedScene):
    def chapter(self):
        self.add(header("Historical efficacy and the decision to switch",
                        "Exact hypothetical risks  ·  1-year outcomes"))
        bars = WorldBars(WORLD_A)
        world_label = label("World A", 3.44, 1.70, 45, bold=True)
        self.add(bars.axes, world_label)
        for i, bar in enumerate((bars.untreated, bars.standard, bars.new), 1):
            self.at("world_a", i)
            self.show(bar)
            self.mark(f"world-a-{i}")

        self.at("world_a", 4)
        braces = bars.braces(WORLD_A)
        history = historical_rows(WORLD_A)
        switch_row = stat_row("Switching loss", f"{fmt(WORLD_A.switching_loss, signed=True)} pp", -.80)
        self.show(braces, history, switch_row)
        self.mark("world-a-benefits")

        self.at("rule", 0)
        rule_a = historical_rule(WORLD_A)
        self.show(rule_a)
        self.at("rule", 2)
        toxicity = label(f"Serious nonfatal toxicity falls from {PP*WORLD_A.standard_toxicity:g}% "
                         f"to {PP*WORLD_A.new_toxicity:g}%", 0, -1.86, 42, MUTED)
        self.show(toxicity)
        self.mark("world-a-preservation-and-toxicity")

        self.at("change", 1)
        other = WorldBars(WORLD_B)
        old_number, next_number = bars.untreated[1], other.untreated[1]
        self.hide(history, rule_a, old_number, world_label, seconds=.25)
        self.play(Transform(bars.untreated[0], other.untreated[0]),
                  Transform(braces, bars.braces(WORLD_B)), run_time=.72)
        world_label = label("World B", 3.44, 1.70, 45, bold=True)
        self.show(next_number, world_label, seconds=.28)
        bars.untreated.remove(old_number).add(next_number)
        self.remove(next_number)
        self.add(bars.untreated)
        self.mark("world-b-active-bars-fixed")
        self.at("change", 2)
        fixed_note = label("Same active outcomes and preferences", 3.36, .45, 40, MUTED, width=5.55)
        self.show(fixed_note)
        self.at("change", 4)
        question = prompt("Does the 50% rule give the same answer?", y=-2.10)
        self.swap(toxicity, question)
        self.mark("world-b-question")

        self.at("compare", 0)
        left = WorldBars(WORLD_A, x=-5.29, width=4.94)
        right = WorldBars(WORLD_B, x=1.12, width=4.94)
        worlds = VGroup(
            left.all(), right.all(), line(0, -1.33, 0, 1.82),
            label("World A", -3.18, 1.74, 41, bold=True),
            label("World B", 3.26, 1.74, 41, bold=True),
        )
        self.swap(VGroup(bars.all(), world_label, braces, switch_row, fixed_note, question), worlds)
        self.at("compare", 2)
        fractions = VGroup(*(label(f"{retention_percent(world)} retained", x, -1.26, 40, bold=True)
                             for x, world in ((-3.13, WORLD_A), (3.32, WORLD_B))))
        self.show(fractions)
        self.at("compare", 3)
        allowances = VGroup(*(label(
            f"{retention_percent(world)} retained  ·  "
            f"{fmt(world.permitted_loss(MINIMUM_RETENTION), 1)} pp allowed",
            x, -1.26, 37, AMBER, width=5.68,
        ) for x, world in ((-3.13, WORLD_A), (3.32, WORLD_B))))
        self.swap(fractions, allowances)
        self.mark("different-historical-allowances")
        self.at("compare", 4)
        rules = VGroup(*(label(
            "Meets point-value rule" if world.meets_point_rule(MINIMUM_RETENTION)
            else "Fails point-value rule", x, -1.68, 37, bold=True,
        ) for x, world in ((-3.14, WORLD_A), (3.24, WORLD_B))))
        self.show(rules)
        self.mark("opposite-rule-verdicts")
        self.at("compare", 5)
        fixed = label(f"Both worlds  ·  {fmt(WORLD_A.switching_loss, signed=True)} deaths and "
                      f"{fmt(WORLD_A.toxicities_avoided)} fewer toxicities per 100", 0, -2.16, 35)
        self.show(fixed)
        self.mark("same-switching-trade-off")

        self.at("third", 0)
        pair = WorldBars(WORLD_B)
        contrast = VGroup(
            panel(3.38, .66, 5.70, 1.06),
            label("Switch to the new treatment?", 3.38, .87, 41, bold=True, width=5.25),
            label("Two active options", 3.38, .38, 37, MUTED),
            panel(3.38, -.62, 5.70, 1.06),
            label("Does new beat no treatment?", 3.38, -.39, 41, bold=True, width=5.25),
            label("A separate efficacy comparison", 3.38, -.87, 37, MUTED, width=5.25),
        )
        self.swap(VGroup(worlds, allowances, rules),
                  VGroup(pair.axes, pair.standard, pair.new, contrast[0], contrast[1], contrast[2]))
        self.at("third", 1)
        self.show(pair.untreated, *contrast[3:])
        self.mark("third-option-restored")
