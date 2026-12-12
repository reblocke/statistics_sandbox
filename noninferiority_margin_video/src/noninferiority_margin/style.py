"""Geometry, typography and a speech-driven clock for the narrated chapters."""

import json
import os
from pathlib import Path

import numpy as np
from manim import (
    AnimationGroup, Arrow, DashedLine, Dot, FadeIn, FadeOut, Line, Rectangle, RoundedRectangle,
    Scene, Text, VGroup, config,
)

from .fixtures import OBSERVED

ROOT = Path(__file__).resolve().parents[2]
BG = "#101820"
SURFACE = "#172531"
EDGE = "#425561"
INK = "#F0F5F7"
MUTED = "#BAC9D0"
GUIDE = "#879BA5"
STANDARD = "#A7B7C0"
NEW = "#84B8FF"
UNTREATED = "#617988"
AMBER = "#FFCF78"
TEAL = "#62DED2"
FONT = os.getenv("NI_FONT", "Arial")
LEFT = -6.30
RIGHT = 6.30
SAFE_BOTTOM = -2.40
OBSERVED_DOMAIN = (-4, 9)
PLANNING_DOMAIN = (-12, 12)


def point(x, y):
    return np.array([x, y, 0.0])


def lerp_position(value, domain, span):
    start, stop = domain
    left, right = span
    return left + (right - left) * (value - start) / (stop - start)


def fmt(value, places=0, *, signed=False):
    if abs(value) < 0.5 * 10**(-places):
        value = 0
    prefix = "+" if signed and value > 0 else ""
    return (prefix + f"{value:.{places}f}").replace("-", "−")


def label(value, x, y, size=37, color=INK, *, align="center", bold=False, width=None):
    obj = Text(value, font=FONT, font_size=size, color=color, weight="BOLD" if bold else "NORMAL")
    if align == "left":
        room = 6.38 - x
    elif align == "right":
        room = 6.38 + x
    else:
        room = 2 * (6.38 - abs(x))
    allowed = room if width is None else min(width, room)
    if obj.width > allowed:
        obj.scale_to_fit_width(allowed)
    obj.move_to(point(x, y))
    if align == "left":
        obj.shift(point(obj.width / 2, 0))
    if align == "right":
        obj.shift(point(-obj.width / 2, 0))
    return obj


def line(x0, y0, x1, y1, color=EDGE, width=3, *, dashed=False):
    if dashed:
        return DashedLine(
            point(x0, y0), point(x1, y1), color=color, stroke_width=width,
            dash_length=.13, dashed_ratio=.53,
        )
    return Line(point(x0, y0), point(x1, y1), color=color, stroke_width=width)


def arrow(x0, y0, x1, y1, color=INK):
    return Arrow(point(x0, y0), point(x1, y1), color=color, buff=0, stroke_width=4,
                 tip_length=.14, max_tip_length_to_length_ratio=.21)


def panel(x, y, width, height, *, color=EDGE):
    return RoundedRectangle(
        corner_radius=.10, width=width, height=height, stroke_color=color,
        stroke_width=2, fill_color=SURFACE, fill_opacity=1,
    ).move_to(point(x, y))


def header(title, context):
    return VGroup(
        label(context, LEFT, 3.45, 35, MUTED, align="left"),
        label(title, LEFT, 2.75, 59, bold=True, align="left", width=RIGHT - LEFT),
        line(LEFT, 2.15, RIGHT, 2.15),
    )


def prompt(value, *, y=-2.05):
    return label(value, 0, y, 51, bold=True, width=12.05)


def bracket(x0, x1, y, color=INK, *, height=.11, width=4):
    return VGroup(
        line(x0, y, x1, y, color, width),
        line(x0, y-height, x0, y+height, color, width),
        line(x1, y-height, x1, y+height, color, width),
    )


class DifferenceAxis(VGroup):
    def __init__(self, *, domain=OBSERVED_DOMAIN, span=(-5.9, 5.9), y=-.70,
                 ticks=(-4, -2, 0, 2, 4, 6, 8, 9), caption=None):
        self.domain = domain
        self.span = span
        self.y = y
        super().__init__(line(span[0], y, span[1], y, GUIDE, 3))
        for tick in ticks:
            x = self.x(tick)
            self.add(line(x, y-.075, x, y+.075, GUIDE, 2.3),
                     label(fmt(tick, signed=True), x, y-.29, 35, MUTED))
        if caption:
            self.add(label(caption, sum(span)/2, y-.76, 35, MUTED))

    def x(self, value):
        return lerp_position(value, self.domain, self.span)

    def zero_guide(self, top=1.18):
        return line(self.x(0), self.y, self.x(0), top, GUIDE, 2, dashed=True)


def mortality_axis(**kwargs):
    return DifferenceAxis(caption="1-year mortality difference, new minus standard (pp)", **kwargs)


class IntervalGlyph(VGroup):
    def __init__(self, axis, estimate, interval, *, y=.19, annotated=True, color=INK):
        self.locations = axis.x(interval.lower), axis.x(estimate), axis.x(interval.upper)
        low, mid, high = self.locations
        super().__init__(bracket(low, high, y, color, height=.115, width=5),
                         Dot(point(mid, y), radius=.092, color=color))
        self.set_z_index(3)
        if annotated:
            self.add(
                label(fmt(interval.lower, 1, signed=True), low, y-.33, 38),
                label(fmt(interval.upper, 1, signed=True), high, y-.33, 38),
                label(f"{fmt(estimate, 1, signed=True)} pp  ·  95% CI", mid, y+.40, 39, bold=True),
            )
            self.set_z_index(3)


def observed_glyph(axis):
    return IntervalGlyph(axis, OBSERVED.estimate, OBSERVED.interval)


def limit_line(axis, value, *, color=AMBER, top=1.00, width=4):
    # Keep the observed endpoint and estimate labels in space between the guides.
    x = axis.x(value)
    spans = ((axis.y, -.45), (.09, .32), (.88, top))
    return VGroup(*(line(x, start, x, stop, color, width, dashed=True)
                    for start, stop in spans if start < stop))


def region(axis, boundary, *, right=True, label_value=True):
    """Composite null band for a threshold, behind the interval."""
    x = axis.x(boundary)
    edge = axis.span[1] if right else axis.span[0]
    band = Rectangle(width=abs(edge-x), height=1.71, stroke_width=0,
                     fill_color=AMBER, fill_opacity=.11)
    band.move_to(point((edge+x)/2, axis.y + .855)).set_z_index(-1)
    marks = VGroup(band, limit_line(axis, boundary))
    if label_value:
        places = int(boundary != round(boundary))
        marks.add(label(fmt(boundary, places, signed=True), x, 1.15, 38, AMBER, bold=True))
    return marks


def plain_result(title, detail, x, y, width=5.65):
    return VGroup(
        panel(x, y, width, 1.02),
        label(title, x, y+.24, 35, MUTED, width=width-.3),
        label(detail, x, y-.23, 41, bold=True, width=width-.3),
    )


class NarratedScene(Scene):
    number = None

    def construct(self):
        self.camera.background_color = BG
        build = Path(os.environ.get("NI_BUILD_DIR", ROOT / "build")).resolve()
        timeline = json.loads((build / "timing" / f"{self.number}.json").read_text())
        self.beats = {beat["id"]: beat for beat in timeline["beats"]}
        self.reveals = []
        self.chapter()
        self.advance(timeline["duration"], "end of chapter")
        marks = build / "marks"
        marks.mkdir(exist_ok=True, parents=True)
        (marks / f"{self.number}-{config.pixel_height}p.json").write_text(
            json.dumps(self.reveals, indent=2) + "\n",
        )

    def advance(self, target, source):
        frames = round((target - self.renderer.time) * config.frame_rate)
        if frames < -1:
            raise RuntimeError(f"NI-{self.number} overran {source} by {-frames/config.frame_rate:.2f}s")
        if frames > 0:
            self.wait((frames + .0001) / config.frame_rate)

    def at(self, name, cue=None, *, offset=0):
        beat = self.beats[name]
        start = beat["start"] if cue is None else beat["cues"][cue]["start"]
        self.advance(start + offset, name)

    def mark(self, name):
        """Save a timecode after the reveal and check the caption-safe frame."""
        for obj in self.mobjects:
            extent = (obj.get_left()[0], obj.get_right()[0], obj.get_bottom()[1], obj.get_top()[1])
            if extent[0] < -6.44 or extent[1] > 6.44 or extent[2] < SAFE_BOTTOM or extent[3] > 3.76:
                raise RuntimeError(f"NI-{self.number} {name} outside safe frame: {extent}, {obj}")
        self.reveals.append({"name": name, "time": round(self.renderer.time, 3)})

    def show(self, *objects, seconds=.45):
        self.play(*(FadeIn(obj) for obj in objects), run_time=seconds)

    def hide(self, *objects, seconds=.38):
        self.play(*(FadeOut(obj) for obj in objects), run_time=seconds)

    def swap(self, old, new, *, seconds=.46):
        self.play(AnimationGroup(FadeOut(old), FadeIn(new), lag_ratio=1), run_time=seconds)
