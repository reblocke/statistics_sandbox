"""Isolate untreated mortality, then ask when the untreated option matters."""

from fractions import Fraction

from manim import Rectangle, Transform, VGroup

from .calculations import PP
from .fixtures import MINIMUM_RETENTION, WORLD_A, WORLD_B
from .style import (
    AMBER, EDGE, GUIDE, INK, MUTED, NEW, STANDARD, UNTREATED, NarratedScene,
    fmt, header, label, lerp_position, line, panel, point,
)

MORTALITY_SCALE = (0, 25)
CHART_HEIGHT = (-.56, 1.45)
CONTEXT = "Exact hypothetical risks  ·  1-year mortality"
TABLE_LABEL_LEFT = .58
TABLE_LABEL_WIDTH = 2.30
TABLE_COLUMNS = (3.88, 5.61)
TABLE_COLUMN_WIDTH = 1.40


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


def world_title(name):
    return label(f"World {name}", -2.63, 1.81, 41, bold=True)


def retention_percent(world):
    fraction = Fraction(PP * world.fraction_retained()).limit_denominator(100)
    return "33⅓%" if fraction == Fraction(100, 3) else f"{float(fraction):.0f}%"


def stat_row(title, value, y, color=MUTED):
    return VGroup(
        label(title, .58, y, 36, color, align="left", width=3.83),
        label(value, 6.05, y, 37, bold=True, align="right"),
    )


def fixed_consequences(world, *, y=-1.78):
    return VGroup(
        label(f"{fmt(world.switching_loss, signed=True)} deaths per 100", -3.05, y, 45, INK, bold=True),
        label(f"{fmt(world.toxicities_avoided)} fewer serious toxicities per 100", 2.91, y, 41,
              bold=True, width=6.1),
    )


def comparison_row(title, values, y, *, color=MUTED):
    return VGroup(
        label(title, TABLE_LABEL_LEFT, y, 35, color, align="left", width=TABLE_LABEL_WIDTH),
        *(label(value, x, y, 37, color if color == AMBER else INK, bold=True, width=TABLE_COLUMN_WIDTH)
          for x, value in zip(TABLE_COLUMNS, values, strict=True)),
    )


class HistoricalEfficacy(NarratedScene):
    def chapter(self):
        self.add(header("Change only untreated mortality", CONTEXT))
        bars = WorldBars(WORLD_A)
        world = world_title("A")
        self.add(bars.axes, *bars.untreated, bars.standard, bars.new, world)
        self.mark("world-a-start")

        braces = bars.braces(WORLD_A)
        benefits = label("Benefit over no treatment", .58, 1.71, 47, align="left", bold=True)
        standard = stat_row("Standard benefit", f"{fmt(WORLD_A.historical_benefit)} pp", 1.14)
        new = stat_row("New benefit", f"{fmt(WORLD_A.retained_benefit)} pp", .65)
        self.at("world_a", 3)
        self.show(braces[0], benefits, standard)
        self.at("world_a", 4)
        self.show(braces[1], new)
        self.mark("world-a-benefits")

        allowed_a = WORLD_A.permitted_loss(MINIMUM_RETENTION)
        rule_caption = f"{MINIMUM_RETENTION:.0%} preservation rule"
        self.at("rule", 0)
        rule_name = label(rule_caption, .58, .14, 36, AMBER, align="left")
        self.show(rule_name)
        self.at("rule", 2)
        allowed = stat_row("Allowed loss", f"{fmt(allowed_a, 1)} pp", -.31, AMBER)
        retained = stat_row("Benefit retained", retention_percent(WORLD_A), -.77)
        self.show(allowed, retained)
        fixed = fixed_consequences(WORLD_A, y=-1.73)
        self.at("rule", 3)
        self.show(braces[2], fixed[0])
        self.at("rule", 4)
        self.show(fixed[1])
        self.at("rule", 5)
        first_verdict = label("Meets point-value rule", 3.32, -1.20, 37, bold=True)
        self.show(first_verdict)
        self.mark("world-a-preservation-and-toxicity")

        self.at("change", 0)
        other = WorldBars(WORLD_B)
        other_braces = other.braces(WORLD_B)
        self.hide(benefits, standard, new, retained, rule_name, allowed, first_verdict,
                  bars.untreated[1], world, seconds=.20)
        self.play(Transform(bars.untreated[0], other.untreated[0]),
                  Transform(braces[0], other_braces[0]),
                  Transform(braces[1], other_braces[1]), run_time=1.0)
        self.show(other.untreated[1], world_title("B"), seconds=.27)
        self.mark("world-b-active-bars-fixed")
        self.at("change", 1)
        assumptions = VGroup(
            label("Same active treatment outcomes", 3.40, 1.06, 43, bold=True, width=5.60),
            label("Same preferences", 3.40, .49, 40, MUTED),
        )
        self.show(assumptions)
        self.at("change", 2)
        question = VGroup(
            label("Does the same switch", 3.40, 1.06, 44, bold=True, width=5.55),
            label("meet the 50% rule?", 3.40, .49, 44, bold=True, width=5.55),
        )
        self.swap(assumptions, question)
        self.mark("world-b-question")

        self.at("compare", 0)
        worlds = (WORLD_A, WORLD_B)
        table = VGroup(
            label(rule_caption, .58, 1.73, 44, align="left", bold=True),
            *(label(f"World {name}", x, 1.08, 37, MUTED, width=TABLE_COLUMN_WIDTH)
              for name, x in zip(("A", "B"), TABLE_COLUMNS, strict=True)),
            line(.58, .82, 6.16, .82),
        )
        retained_rows = (
            comparison_row("Standard gain", tuple(f"{fmt(w.historical_benefit)} pp" for w in worlds), .54),
            comparison_row("New gain", tuple(f"{fmt(w.retained_benefit)} pp" for w in worlds), .08),
            comparison_row("Retained", tuple(retention_percent(w) for w in worlds), -.35),
        )
        allowances = comparison_row(
            "Allowed loss", tuple(f"{fmt(w.permitted_loss(MINIMUM_RETENTION), 1)} pp" for w in worlds),
            -.82, color=AMBER,
        )
        outcome = comparison_row(
            "Rule verdict", tuple("Meets" if w.meets_point_rule(MINIMUM_RETENTION) else "Fails"
                                  for w in worlds), -1.25,
        )
        self.hide(question, seconds=.22)
        self.show(table, retained_rows[0], seconds=.32)
        self.at("compare", 1)
        self.show(*retained_rows[1:])
        self.at("compare", 2)
        self.show(allowances)
        self.mark("different-historical-allowances")
        self.at("compare", 3)
        self.show(outcome)
        self.mark("opposite-rule-verdicts")
        self.at("compare", 4)
        self.mark("same-switching-trade-off")


class Regulation(NarratedScene):
    def chapter(self):
        self.add(header("Why historical efficacy can matter", CONTEXT))
        bars = WorldBars(WORLD_B)
        braces = bars.braces(WORLD_B)
        comparison = VGroup(
            panel(3.37, .65, 5.60, 1.54),
            label("Can this treatment help?", 3.37, .96, 49, bold=True, width=5.10),
            label("New treatment vs no treatment", 3.37, .40, 39, MUTED, width=5.15),
        )
        self.add(bars.all(), world_title("B"), *braces, comparison)
        self.mark("world-b-third-option")
        self.at("availability", 1)
        gain = label(f"{fmt(WORLD_B.retained_benefit)} death prevented per 100",
                     3.37, -.73, 45, bold=True, width=5.54)
        self.hide(braces[0], braces[2], seconds=.22)
        self.show(gain, seconds=.30)
        self.mark("new-versus-untreated")

        self.at("evidence", 0)
        inference = label("Efficacy without a placebo arm", .62, 1.62, 47, align="left", bold=True)
        self.swap(VGroup(comparison, gain), inference, seconds=.42)
        self.at("evidence", 1)
        applicability = label("Prior benefit applies to today's trial", .62, .89, 42,
                              align="left", bold=True, width=5.50)
        self.show(applicability)
        self.at("evidence", 2)
        comparable = label("Comparable patients, care, and outcomes", .62, .46, 35,
                           MUTED, align="left", width=5.50)
        self.show(comparable)
        self.at("evidence", 3)
        sensitivity = VGroup(
            label("Assay sensitivity", .62, -.13, 42, align="left", bold=True),
            label("Trial can detect an efficacy difference", .62, -.56, 35,
                  MUTED, align="left", width=5.50),
        )
        self.show(sensitivity)
        self.mark("applicability-and-assay-sensitivity")

        self.at("floor", 0)
        floor = label("Justify the retained benefit", .62, -1.30, 45, align="left", bold=True)
        self.show(floor)
        self.at("floor", 1)
        safety = label("Assess safety separately", .62, -1.93, 41, MUTED, align="left")
        self.show(safety)
        self.mark("retention-and-safety")
