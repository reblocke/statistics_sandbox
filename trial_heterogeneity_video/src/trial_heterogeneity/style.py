"""Shared plot geometry and measured beat clock, adapted from the companion film."""

import json
import os
from pathlib import Path

from manim import (
    Arrow, Create, DashedLine, Dot, FadeIn, FadeOut, Line, ReplacementTransform,
    RoundedRectangle, Scene, Square, Text, VGroup, config,
)
import manimpango
import numpy as np

from trial_heterogeneity.model import AXES


ROOT = Path(__file__).resolve().parents[2]
BG = "#101820"
SURFACE = "#172531"
BORDER = "#425561"
INK = "#F0F5F7"
MUTED = "#B9C9D0"
RAW = "#DFE8ED"
NULL = "#879BA5"
COMMON = "#62DED2"
AMBER = "#FFCF78"
LEFT, RIGHT = -6.36, 6.36
SAFE_BOTTOM = -2.38
FONT = "Liberation Sans"
EFFECT_CAPTION = "28-day mortality risk difference (percentage points)"
CONTRAST_CAPTION = "Difference between trial effects (percentage points)"
EFFECT_TICKS = (-20, -15, -10, -5, 0, 5, 10)
CONTRAST_TICKS = (-10, -5, 0, 5, 10, 15, 20)

for font_file in sorted((ROOT / "fonts").glob("*.ttf")):
    if not manimpango.register_font(str(font_file)):
        raise RuntimeError(f"Could not register {font_file}")


def point(x, y):
    return np.array([x, y, 0.0])


def label(value, x, y, size=36, color=INK, *, align="center", bold=False, max_width=None, backdrop=False):
    obj = Text(value, font=FONT, font_size=size, color=color,
               weight="BOLD" if bold else "NORMAL", line_spacing=0.92)
    if max_width and obj.width > max_width:
        obj.scale_to_fit_width(max_width)
    offset = {"left": obj.width / 2, "center": 0, "right": -obj.width / 2}[align]
    obj.move_to(point(x + offset, y))
    if backdrop:
        obj.add_background_rectangle(color=BG, opacity=1, buff=.045)
    return obj


def fmt(value, places=0, *, signed=False):
    if round(value, places) == 0:
        value, signed = 0.0, False
    return f"{value:{'+' if signed else ''}.{places}f}".replace("-", "−")


def interval_text(estimate):
    low, high = estimate.interval
    return f"[{fmt(low, 2)}, {fmt(high, 2, signed=True)}]"


def rule(x1, y1, x2, y2, color=BORDER, width=2.2, *, dash=None):
    ends = (point(x1, y1), point(x2, y2))
    if dash:
        return DashedLine(*ends, color=color, stroke_width=width, dash_length=dash)
    return Line(*ends, color=color, stroke_width=width)


def arrow(x1, y1, x2, y2, color=AMBER, width=3.7):
    return Arrow(point(x1, y1), point(x2, y2), buff=0, stroke_width=width,
                 color=color, tip_length=0.135, max_tip_length_to_length_ratio=0.27)


def panel(x, y, width, height, *, edge=BORDER, fill=SURFACE):
    return RoundedRectangle(width=width, height=height, corner_radius=0.13,
                            color=edge, stroke_width=1.7, fill_color=fill,
                            fill_opacity=1).move_to(point(x, y))


def dot(x, y, color=RAW, radius=0.077):
    return Dot(point(x, y), radius=radius, color=color)


def diamond(x, y, color=COMMON, size=0.10):
    return Square(side_length=size * 1.5, color=color, fill_opacity=1,
                  stroke_width=0).rotate(np.pi / 4).move_to(point(x, y))


def header(title, context):
    return VGroup(
        label(context, LEFT, 3.57, 33, MUTED, align="left"),
        label(title, LEFT, 3.02, 55, INK, bold=True, align="left", max_width=RIGHT-LEFT),
        rule(LEFT, 2.49, RIGHT, 2.49),
    )


def prompt(value, y=-2.04, *, height=.59):
    return VGroup(
        panel(0, y, 12.68, height, edge=AMBER, fill=BG),
        label(value, 0, y, 39, INK, bold=True, max_width=12.06),
    )


def bracket(x1, x2, y, color=AMBER, height=0.10):
    return VGroup(rule(x1, y, x2, y, color, 3.4),
                  rule(x1, y-height, x1, y+height, color, 3.4),
                  rule(x2, y-height, x2, y+height, color, 3.4))


class DifferenceAxis(VGroup):
    """A fixed linear x scale for a risk difference, a direct contrast, or Q."""

    def __init__(self, limits, ticks, y, *, left=-4.75, right=5.97, caption=None,
                 tick_size=32, signed=True):
        self.low, self.high = limits
        self.y, self.left, self.right = y, left, right
        super().__init__(rule(left, y, right, y, NULL))
        for value in ticks:
            x = self.x(value)
            self.add(rule(x, y-.068, x, y+.068, NULL),
                     label(fmt(value, signed=signed), x, y-.23, tick_size, MUTED))
        if caption:
            self.add(label(caption, (left+right)/2, y-.645, 34, INK))

    def x(self, value):
        return self.left + (value-self.low) / (self.high-self.low) * (self.right-self.left)

    def guide(self, value, top, *, color=NULL, dash=.045):
        return rule(self.x(value), self.y, self.x(value), top, color, 2.7, dash=dash)


def mortality_axis(y=-.86, **kwargs):
    return DifferenceAxis(AXES["mortality"], EFFECT_TICKS, y, **kwargs)


def ci_path(axis, estimate, y, color=RAW):
    return bracket(*(axis.x(value) for value in estimate.interval), y, color, height=.078)


class ForestRow(VGroup):
    def __init__(self, axis, estimate, y, *, color=RAW, radius=.082):
        self.center_x = axis.x(estimate.value)
        self.interval = ci_path(axis, estimate, y, color)
        self.estimate_dot = dot(self.center_x, y, color, radius)
        super().__init__(self.interval, self.estimate_dot)


class TrialCard(VGroup):
    def __init__(self, name, estimate, x, y, *, width=5.78, height=1.82):
        super().__init__(
            panel(x, y, width, height),
            label(f"Trial {name}", x-width/2+.32, y+.51, 41, bold=True, align="left"),
            label(f"p = {estimate.p:.3f}", x+width/2-.31, y+.51, 37, MUTED, align="right"),
            rule(x-width/2+.30, y+.16, x+width/2-.30, y+.16),
            label("Statistically significant" if estimate.rejects else "Nonsignificant",
                  x-width/2+.32, y-.28, 43, INK, align="left", max_width=width-.64),
        )


class ForestPlot:
    """Matched axis, ordered study identities, and swappable interval rows."""

    def __init__(self, axis, trials, ys, label_x, *, names=None, readouts=False, radius=.078):
        self.axis, self.trials, self.ys = axis, trials, ys
        names = names or tuple(str(i + 1) for i in range(len(trials)))
        self.ids = VGroup(*(label(name, label_x, y, 37, MUTED, align="left", bold=True)
                           for name, y in zip(names, ys)))
        self.rows = VGroup(*(ForestRow(axis, est, y, radius=radius) for est, y in zip(trials, ys)))
        self.numbers = VGroup(*(label(f"{fmt(est.value, 1, signed=True)}   {interval_text(est)}",
                                      row.center_x, y+.39, 38, INK, backdrop=True)
                                 for est, row, y in zip(trials, self.rows, ys))) if readouts else VGroup()
        self.group = VGroup(axis, self.ids, self.rows, self.numbers)

    def residuals(self, reference, y_offset=.16):
        return VGroup(*(arrow(self.axis.x(reference), y+y_offset,
                              self.axis.x(est.value), y+y_offset, AMBER, 3.0)
                        for est, y in zip(self.trials, self.ys) if abs(est.value-reference) > 1e-9))


class NarratedScene(Scene):
    """Use measured cue times for scene changes and write inspection anchors."""

    number = ""

    def construct(self):
        self.camera.background_color = BG
        build = Path(os.environ.get("TH_BUILD_DIR", ROOT / "build")).resolve()
        self.timeline = json.loads((build / "timing" / f"{self.number}.json").read_text())
        self.beats = {beat["id"]: beat for beat in self.timeline["beats"]}
        self.reveals = []
        self.chapter()
        self.advance(self.timeline["duration"], "chapter end")
        marks = build / "marks"
        marks.mkdir(exist_ok=True, parents=True)
        (marks / f"{self.number}-{config.pixel_height}p.json").write_text(
            json.dumps(self.reveals, indent=2) + "\n"
        )

    def advance(self, target, source):
        remaining = round((target-self.renderer.time) * config.frame_rate)
        if remaining < -1:
            raise RuntimeError(f"TH-{self.number} overran {source} by {-remaining/config.frame_rate:.2f}s")
        if remaining > 0:
            self.wait((remaining + .0001) / config.frame_rate)

    def at(self, beat, cue=None, *, offset=0):
        entry = self.beats[str(beat)]
        start = entry["start"] if cue is None else entry["cues"][cue]["start"]
        self.advance(start + offset, f"beat {beat}, cue {cue}")

    def mark(self, name):
        for obj in self.mobjects:
            if (obj.get_left()[0] < -6.47 or obj.get_right()[0] > 6.47
                or obj.get_bottom()[1] < SAFE_BOTTOM or obj.get_top()[1] > 3.82):
                raise RuntimeError(f"TH-{self.number} {name} exceeds the layout bounds: "
                                   f"x=[{obj.get_left()[0]:.2f},{obj.get_right()[0]:.2f}] "
                                   f"y=[{obj.get_bottom()[1]:.2f},{obj.get_top()[1]:.2f}]")
        self.reveals.append({"name": name, "time": round(self.renderer.time, 4)})

    def show(self, *objects, duration=.48):
        self.play(*(FadeIn(obj) for obj in objects), run_time=duration)

    def hide(self, *objects, duration=.38):
        self.play(*(FadeOut(obj) for obj in objects), run_time=duration)

    def swap(self, before, after, *, duration=.46):
        self.hide(before, duration=duration/2)
        self.show(after, duration=duration/2)

    def morph(self, before, after, *, duration=.68):
        self.play(ReplacementTransform(before, after), run_time=duration)

    def draw(self, *objects, duration=.65):
        self.play(*(Create(obj) for obj in objects), run_time=duration)

    def title(self, context):
        self.heading = header(self.timeline["title"], context)
        self.add(self.heading)

    def body(self):
        return [obj for obj in self.mobjects if obj is not self.heading]
