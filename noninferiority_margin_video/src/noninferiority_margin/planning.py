"""Separate the loss a study can rule out from the precision it can achieve."""

from manim import Dot, Transform, VGroup

from .calculations import ALPHA, PP, TARGET_POWER
from .fixtures import PLANNING, PLANNING_EQUAL_EFFECT, PLANNING_N, PLANNING_SIZES
from .style import AMBER, GUIDE, INK, LEFT, MUTED, NarratedScene, bracket, fmt, header, label, lerp_position, line, point

DESIGN = (
    f"Separate trial plan  ·  {PP*PLANNING.standard_risk:g}% mortality in each arm"
    "  ·  Distances in percentage points"
)
SPAN = (-5.85, 5.85)
DOMAIN = (0, 6)
PRECISION_DOMAIN = (-3, 3)
MARGIN_Y = .83
WIDTH_Y = -.31
AXIS_Y = -1.19


def distance_x(value, domain=DOMAIN):
    return lerp_position(value, domain, SPAN)


def design_axis(domain=DOMAIN):
    axis = VGroup(line(SPAN[0], AXIS_Y, SPAN[1], AXIS_Y, GUIDE, 3))
    for tick in range(domain[0], domain[1] + 1):
        x = distance_x(tick, domain)
        axis.add(line(x, AXIS_Y-.07, x, AXIS_Y+.07, GUIDE, 2.3),
                 label(fmt(tick, signed=domain == PRECISION_DOMAIN), x, AXIS_Y-.26, 35, MUTED))
    return axis


def enrollment(n):
    return label(f"{n:,} per arm", 4.58, 1.53, 47, bold=True, width=3.33)


def margin_marks(n):
    margin = PLANNING.margin_for_power(n, PLANNING_EQUAL_EFFECT)
    endpoint = distance_x(margin)
    glyph = VGroup(
        line(distance_x(0), MARGIN_Y, endpoint, MARGIN_Y, AMBER, 4.8),
        line(endpoint, MARGIN_Y-.15, endpoint, MARGIN_Y+.15, AMBER, 3.5, dashed=True),
    )
    value = label(f"{fmt(margin, 2)} pp", endpoint+.18, MARGIN_Y, 44, AMBER,
                  align="left", bold=True)
    return glyph, value


def precision_marks(n, y):
    half_width = PLANNING.half_width(n)
    left = distance_x(-half_width, PRECISION_DOMAIN)
    right = distance_x(half_width, PRECISION_DOMAIN)
    return VGroup(
        label(f"{n:,} per arm  ·  ±{fmt(half_width, 2)} pp", 0, y+.53, 43,
              bold=True, width=10.40),
        bracket(left, right, y, INK, height=.12, width=4.8),
        Dot(point(0, y), radius=.068, color=INK),
    )


class Feasibility(NarratedScene):
    def chapter(self):
        context, title, divider = header("Why should a smaller study justify more harm?", DESIGN)
        self.add(context, title, divider)
        axis = design_axis()
        description = label(f"Margin for {TARGET_POWER:.0%} power", SPAN[0], 1.50, 46,
                            align="left", bold=True, width=7.85)
        assumed = label(
            f"Equal true efficacy  ·  one-sided α = {ALPHA:.3f}  ·  Normal approximation",
            0, -1.94, 35, MUTED, width=11.90,
        )
        small, large = PLANNING_N, PLANNING_SIZES[-1]
        count = enrollment(small)
        margin, value = margin_marks(small)
        self.add(axis, description, count, margin, value, assumed)
        self.at("budget", 1)
        self.mark("reverse-margin-thousand")

        self.at("budget", 2)
        next_margin, next_value = margin_marks(large)
        next_count = enrollment(large)
        self.hide(value, count, seconds=.20)
        self.mark("enrollment-change-start")
        self.play(Transform(margin, next_margin), run_time=1.0)
        self.mark("enrollment-change-end")
        old_value = PLANNING.margin_for_power(small, PLANNING_EQUAL_EFFECT)
        old_x = distance_x(old_value)
        previous = VGroup(
            line(old_x, MARGIN_Y-.12, old_x, MARGIN_Y+.12, GUIDE, 2.2, dashed=True),
            label(f"{fmt(old_value, 2)} pp at {small:,}/arm", old_x+.15, MARGIN_Y, 35,
                  MUTED, align="left"),
        )
        self.show(next_count, next_value, previous, seconds=.30)
        self.mark("reverse-margin-four-thousand")

        self.at("harm", 0)
        conclusion = label("Recruitment gives no reason to accept extra deaths", 0, -1.94, 42, bold=True)
        self.swap(assumed, conclusion)
        self.mark("enrollment-does-not-justify-loss")

        self.at("precision", 0)
        precision_context = label(
            f"Anticipated 95% CI half-width  ·  {PP*PLANNING.standard_risk:g}% mortality in each arm",
            LEFT, 3.45, 35, MUTED, align="left",
        )
        note = label("Distance from an illustrative estimate (pp)  ·  Normal approximation",
                     0, -1.94, 35, MUTED, width=11.90)
        achievable = VGroup(
            precision_context,
            design_axis(PRECISION_DOMAIN),
            precision_marks(small, MARGIN_Y),
            note,
        )
        self.swap(VGroup(context, axis, description, next_count, margin, next_value,
                         previous, conclusion), achievable)
        self.mark("precision-thousand")

        self.at("precision", 3)
        self.show(precision_marks(large, WIDTH_Y))
        self.mark("precision-four-thousand")
        self.mark("report-feasible-precision")

        self.at("worth", 0)
        worth = label("Would that precision settle a question worth studying?",
                      0, -1.94, 40, bold=True, width=11.85)
        self.swap(note, worth)
        self.mark("information-value")
