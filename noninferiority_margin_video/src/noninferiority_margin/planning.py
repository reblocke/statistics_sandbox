"""Compare power and precision under a single change in enrollment."""

from manim import Transform, VGroup

from .calculations import ALPHA, PP, TARGET_POWER
from .fixtures import PLANNING, PLANNING_EQUAL_EFFECT, PLANNING_N, PLANNING_SIZES
from .style import AMBER, GUIDE, INK, MUTED, NarratedScene, bracket, fmt, header, label, lerp_position, line

DESIGN = (
    f"Separate trial plan  ·  {PP*PLANNING.standard_risk:g}% mortality in each arm"
    "  ·  Distances in percentage points"
)
SPAN = (-5.85, 5.85)
DOMAIN = (0, 6)
MARGIN_Y = .83
WIDTH_Y = -.31
AXIS_Y = -1.19


def distance_x(value):
    return lerp_position(value, DOMAIN, SPAN)


def design_axis():
    axis = VGroup(line(SPAN[0], AXIS_Y, SPAN[1], AXIS_Y, GUIDE, 3))
    for tick in range(DOMAIN[0], DOMAIN[1] + 1):
        x = distance_x(tick)
        axis.add(line(x, AXIS_Y-.07, x, AXIS_Y+.07, GUIDE, 2.3),
                 label(str(tick), x, AXIS_Y-.26, 35, MUTED))
    return axis


def enrollment(n):
    return label(f"{n:,} per arm", 4.58, 1.53, 47, bold=True, width=3.33)


def distance_marks(n):
    margin = PLANNING.margin_for_power(n, PLANNING_EQUAL_EFFECT)
    half_width = PLANNING.half_width(n)
    origin = distance_x(0)
    margin_x, precision_x = distance_x(margin), distance_x(half_width)
    margin_glyph = VGroup(
        line(origin, MARGIN_Y, margin_x, MARGIN_Y, AMBER, 4.8),
        line(margin_x, MARGIN_Y-.15, margin_x, MARGIN_Y+.15, AMBER, 3.5, dashed=True),
    )
    width_glyph = bracket(origin, precision_x, WIDTH_Y, INK, height=.12, width=4.8)
    margin_label = label(f"{fmt(margin, 2)} pp", margin_x+.18, MARGIN_Y, 44,
                         AMBER, align="left", bold=True)
    width_label = label(f"{fmt(half_width, 2)} pp", precision_x+.18, WIDTH_Y, 44,
                        INK, align="left", bold=True)
    return margin_glyph, width_glyph, margin_label, width_label


def old_endpoint(value, y):
    x = distance_x(value)
    return VGroup(
        line(x, y-.12, x, y+.12, GUIDE, 2.2, dashed=True),
        label(f"was {fmt(value, 2)}", x+.15, y, 35, MUTED, align="left"),
    )


class Feasibility(NarratedScene):
    def chapter(self):
        self.add(header("What can enrollment justify?", DESIGN))
        axis = design_axis()
        descriptions = VGroup(
            label(f"Margin for {TARGET_POWER:.0%} power", SPAN[0], 1.50, 42,
                  align="left", bold=True, width=7.85),
            label("Anticipated 95% CI half-width", SPAN[0], .29, 42, align="left", bold=True),
        )
        small, large = PLANNING_N, PLANNING_SIZES[-1]
        group_n = enrollment(small)
        margin, width, margin_value, width_value = distance_marks(small)
        self.add(axis, descriptions, group_n, margin, width, margin_value, width_value)
        self.mark("design-thousand-half-width")

        self.at("power", 1)
        assumed = label(
            f"Equal true efficacy  ·  one-sided α = {ALPHA:.3f}  ·  Normal approximation",
            0, -1.95, 35, MUTED, width=11.90,
        )
        self.show(assumed)
        self.mark("reverse-margin-thousand")

        self.at("change", 0)
        next_margin, next_width, next_margin_value, next_width_value = distance_marks(large)
        next_n = enrollment(large)
        self.hide(margin_value, width_value, group_n, seconds=.20)
        self.play(Transform(margin, next_margin), Transform(width, next_width), run_time=1.04)
        self.mark("enrollment-change")
        self.show(next_n, seconds=.26)

        old_width = old_endpoint(PLANNING.half_width(small), WIDTH_Y)
        self.at("change", 1)
        self.show(next_width_value, old_width)
        old_margin = old_endpoint(PLANNING.margin_for_power(small, PLANNING_EQUAL_EFFECT), MARGIN_Y)
        self.at("change", 2)
        self.show(next_margin_value, old_margin)
        self.mark(f"n-{large}-width-and-reverse-margin")
        self.at("change", 3)
        preferences = label("Whose preferences changed?", 0, -1.95, 43, bold=True)
        self.swap(assumed, preferences)

        self.at("objective", 0)
        budget = label("Recruitment limits attainable precision", 0, -1.95, 39, bold=True)
        self.swap(preferences, budget)
        self.at("objective", 1)
        rationale = label("The acceptable loss needs a clinical reason", 0, -1.95, 39, bold=True)
        self.swap(budget, rationale)
        self.mark("enrollment-does-not-justify-loss")

        self.at("objective", 2)
        precision_goal = VGroup(
            label("Estimate the 1-year mortality difference", 0, 1.48, 51, bold=True),
            label("Choose a useful interval width", 0, .78, 46),
        )
        self.swap(VGroup(axis, descriptions, next_n, margin, width, next_margin_value,
                         next_width_value, old_width, old_margin, rationale), precision_goal)
        self.at("objective", 3)
        achievable = VGroup(
            label(f"{large:,} per arm  ·  anticipated half-width {fmt(PLANNING.half_width(large), 2)} pp",
                  0, -.17, 43, width=11.83),
            label("Both risks assumed at 10%  ·  normal approximation", 0, -.78, 37, MUTED),
        )
        self.show(achievable)
        self.mark("report-feasible-precision")
        self.at("objective", 5)
        self.show(label("Actual interval width can differ", 0, -1.70, 42, bold=True))
        self.mark("realized-width-can-differ")
