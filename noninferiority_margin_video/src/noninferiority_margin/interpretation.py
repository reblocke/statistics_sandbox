"""Begin with a worthwhile exchange and return to both treatment choices at the end."""

from manim import RoundedRectangle, VGroup

from .fixtures import (
    NEW_VISITS, OBSERVED, PAIN_PANEL_MARGIN, PAIN_RESULT, PRESPECIFIED_EXAMPLE_MARGIN, STANDARD_VISITS,
)
from .observed import margin_line, trial_display
from .style import (
    AMBER, BG, INK, MUTED, TEAL, NarratedScene, fmt, header, label, line, panel, point, prompt,
)


def visit_tiles(count, x, y, step, width, height):
    tiles = VGroup()
    for i in range(count):
        center = x + i * step
        sheet = RoundedRectangle(width=width, height=height, corner_radius=.045,
                                 stroke_width=0, fill_color=TEAL, fill_opacity=1)
        sheet.move_to(point(center, y))
        binding = line(center-width*.32, y+height*.19, center+width*.32, y+height*.19,
                       BG, 2.0)
        tiles.add(VGroup(sheet, binding))
    return tiles


def row_label(course, visits, y, width):
    return label(f"{course}   {visits} visits", -5.88, y, 42, align="left", width=width, bold=True)


class DecisionMargin(NarratedScene):
    def chapter(self):
        opening = VGroup()
        for course, count, y in (("Standard care", STANDARD_VISITS, 1.28), ("New course", NEW_VISITS, .56)):
            opening.add(row_label(course, count, y, 5.48), visit_tiles(count, .15, y, .81, .56, .38))
        outcome = prompt("What if your knee were more likely to hurt at four weeks?", y=-1.06)
        self.add(header("Would you make four fewer trips?",
                        "Fictional trial 1  ·  Uncomplicated knee pain  ·  Four weeks"), opening, outcome)
        self.mark("visit-schedules")

        self.at("panel", 0)
        panel_title = label("A patient panel sets a limit before the trial", 0, -.47, 43, MUTED)
        self.swap(outcome, panel_title)
        self.at("panel", 1)
        preference = VGroup(
            label(f"For {STANDARD_VISITS - NEW_VISITS} fewer trips, they would accept", 0, -1.10, 40),
            label(f"fewer than {fmt(PAIN_PANEL_MARGIN)} more per 100 still in pain", 0, -1.76, 48, bold=True),
        )
        self.show(preference)
        self.mark("panel-preference")

        self.at("result", 0)
        axis, zero, ci = trial_display(PAIN_RESULT, "Extra people still in pain per 100 at four weeks, new minus standard")
        standard = row_label("Standard", STANDARD_VISITS, 1.73, 3.15)
        new = row_label("New", NEW_VISITS, 1.22, 3.15)
        top = visit_tiles(STANDARD_VISITS, -2.34, 1.73, .46, .30, .23)
        bottom = visit_tiles(NEW_VISITS, -2.34, 1.22, .46, .30, .23)
        self.hide(opening, panel_title, preference, seconds=.22)
        self.show(standard, new, *top, bottom, axis, zero, ci, seconds=.34)
        self.mark("pain-estimate")
        self.at("result", 1)
        cutoff = VGroup(margin_line(axis, PAIN_PANEL_MARGIN),
                        label(f"Panel’s pain margin   +{fmt(PAIN_PANEL_MARGIN)} pp", axis.x(PAIN_PANEL_MARGIN)-.02,
                              1.28, 36, AMBER, width=5.38, bold=True))
        verdict = prompt("The shorter course meets the panel’s pain margin")
        self.show(cutoff)
        self.at("result", 1, offset=2.0)
        self.show(verdict)
        self.mark("pain-tradeoff")

        self.at("equal", 0)
        same = row_label("Standard", NEW_VISITS, 1.73, 3.15)
        self.hide(standard, *top[NEW_VISITS:], verdict, seconds=.32)
        self.show(same, prompt("The test still passes with no trips saved"), seconds=.32)
        self.mark("equal-visits")


def outcome_card(x, title, outcome, result, margin_caption):
    lo, hi = result.interval.lower, result.interval.upper
    return VGroup(
        panel(x, .30, 5.98, 2.53),
        label(title, x, 1.11, 39, MUTED, bold=True, width=5.55),
        label(f"{fmt(result.estimate)} more {outcome} per 100", x, .52, 46, bold=True, width=5.55),
        label(f"95% CI   {fmt(lo,1)} to {fmt(hi,1)} more per 100", x, -.02, 35, INK, width=5.55),
        label(margin_caption, x, -.65, 32, AMBER, width=5.58),
    )


class Reporting(NarratedScene):
    def chapter(self):
        pain = outcome_card(-3.17, "Knee pain at four weeks", "in pain", PAIN_RESULT,
                            f"Panel’s pain margin   +{fmt(PAIN_PANEL_MARGIN)} pp")
        death = outcome_card(3.17, "Death by one year", "deaths", OBSERVED,
                             f"Trial protocol margin   +{fmt(PRESPECIFIED_EXAMPLE_MARGIN)} pp")
        self.add(header("What would make switching worthwhile?", "Two fictional trials  ·  Replacing standard care"),
                 label(f"The new treatment saves {STANDARD_VISITS - NEW_VISITS} visits per person in each trial",
                       0, 1.85, 38), *pain)
        self.at("choices", 1)
        self.show(*death)
        self.mark("two-decisions")
        self.at("report", 0)
        both = prompt("Both trials met their noninferiority margins", y=-1.77)
        self.show(both)
        self.mark("reported-effects")
        self.at("report", 1)
        choice = prompt("Does either result justify replacing standard care?", y=-1.77)
        self.swap(both, choice)
        self.at("closing", 0)
        pain_choice = label("Fits the panel’s preference", -3.17, -.65, 33, INK, width=5.53)
        survival = label("Survival favors standard care", 3.17, -.65, 33, INK, width=5.53)
        self.hide(pain[-1], death[-1], seconds=.20)
        self.show(pain_choice, survival, seconds=.28)
        self.at("closing", 1)
        final = prompt("Four fewer visits seldom justify a loss of survival", y=-1.77)
        self.swap(choice, final)
        self.mark("replacement-conclusion")
