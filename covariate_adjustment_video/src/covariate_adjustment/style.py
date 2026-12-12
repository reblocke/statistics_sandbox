"""Shared geometry and measured narration clock for the Manim chapters."""

from html import escape
import json
import os
from pathlib import Path

from manim import (
    Arrow, BOLD, Circle, Create, DashedLine, Dot, FadeIn, FadeOut, Line,
    MarkupText, PI, RIGHT, RoundedRectangle, Scene, Square, Text, VGroup,
    config, smooth,
)
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
BG = "#101820"
SURFACE = "#172531"
BORDER = "#334755"
INK = "#F0F5F7"
MUTED = "#BAC9D0"
TREATMENT = "#84B8FF"
CONTROL = "#A7B7C0"
FORECAST = "#FFCF78"
RAW = "#DFE8ED"
ADJUSTED = "#62DED2"
TRUTH = "#C6ACFF"
LEFT_EDGE = -6.32
RIGHT_EDGE = 6.32
SAFE_BOTTOM = -2.32


def p(x, y):
    return np.array([x, y, 0.0])


def text(value, size=33, color=INK, *, bold=False, font="Arial"):
    args = dict(font=font, font_size=size, color=color, weight=BOLD if bold else "NORMAL", line_spacing=0.9)
    if any(symbol in value for symbol in ("ₐ", "ₘ", "ᵦ")):
        formatted = escape(value)
        for symbol, subscript in (("ₐ", "A"), ("ₘ", "m"), ("ᵦ", "b")):
            formatted = formatted.replace(symbol, f"<sub>{subscript}</sub>")
        return MarkupText(formatted, **args)
    return Text(value, **args)


def label(value, x, y, size=33, color=INK, *, align="center", bold=False, font="Arial"):
    obj = text(value, size, color, bold=bold, font=font)
    dx = {"left": obj.width / 2, "center": 0, "right": -obj.width / 2}[align]
    return obj.move_to(p(x + dx, y))


def line(x1, y1, x2, y2, color=BORDER, width=2, *, dashed=False):
    args = p(x1, y1), p(x2, y2)
    if dashed:
        return DashedLine(*args, color=color, stroke_width=width, dash_length=0.10)
    return Line(*args, color=color, stroke_width=width)


def arrow(x1, y1, x2, y2, color=INK, width=4):
    return Arrow(
        p(x1, y1), p(x2, y2), buff=0, color=color, stroke_width=width,
        tip_length=0.16, max_tip_length_to_length_ratio=0.30,
    )


def box(x, y, width, height, *, border=BORDER, fill=SURFACE, opacity=1, radius=0.14):
    return RoundedRectangle(
        width=width, height=height, corner_radius=radius, stroke_width=1.6,
        stroke_color=border, fill_color=fill, fill_opacity=opacity,
    ).move_to(p(x, y))


def mathrow(y, *terms, size=54, x=0, align="center"):
    """Typeset math tokens separately so corresponding terms retain their colors."""
    group = VGroup(*(
        text(term, size, color, font="STIX Two Text")
        for term, color in (t if isinstance(t, tuple) else (t, INK) for t in terms)
    )).arrange(RIGHT, buff=0.13)
    anchor = {"left": group.width / 2, "center": 0, "right": -group.width / 2}[align]
    return group.move_to(p(x + anchor, y))


def header(title, context):
    headline = text(title, 52, bold=True)
    if headline.width > RIGHT_EDGE - LEFT_EDGE:
        headline.scale_to_fit_width(RIGHT_EDGE - LEFT_EDGE)
    headline.move_to(p(LEFT_EDGE + headline.width / 2, 2.97))
    return VGroup(
        label(context, LEFT_EDGE, 3.56, 30, MUTED, align="left"),
        headline,
        line(LEFT_EDGE, 2.48, RIGHT_EDGE, 2.48),
    )


def question(words, *, y=-1.76):
    prompt = label(words, 0, y, 36, INK, bold=True)
    if prompt.width > 11.95:
        prompt.scale_to_fit_width(11.95)
    return VGroup(
        box(0, y, 12.56, 0.67, border=FORECAST, fill=BG, opacity=1),
        prompt,
    )


def fmt(value, places=1, signed=False):
    value = float(value)
    if value == 0:
        value = 0.0
        signed = False
    return f"{value:{'+' if signed else ''}.{places}f}".replace("-", "−")


def marker(kind, x, y, size=0.085):
    if kind == "forecast":
        obj = Circle(radius=size, stroke_width=3.5, color=FORECAST).set_fill(BG, opacity=1)
    elif kind == "adjusted":
        obj = Square(
            color=ADJUSTED, fill_opacity=1, stroke_width=1,
        ).rotate(PI / 4).scale_to_fit_height(size * 2.65)
    else:
        obj = Dot(radius=size, color=RAW)
    return obj.move_to(p(x, y))


class DifferenceAxis(VGroup):
    """Fixed linear x mapping shared by every lane in a comparison."""

    def __init__(self, low, high, ticks, y, *, left=-4.6, right=4.6, caption=None):
        super().__init__()
        self.low, self.high, self.y, self.left, self.right = low, high, y, left, right
        self.add(line(left, y, right, y, MUTED))
        for value in ticks:
            x = self.x(value)
            places = 0 if value == int(value) else 1
            self.add(line(x, y - 0.075, x, y + 0.075, MUTED))
            self.add(label(fmt(value, places), x, y - 0.29, 29, MUTED))
        if caption:
            self.add(label(caption, (left + right) / 2, y - 0.65, 31, MUTED))

    def x(self, value):
        return self.left + float((value - self.low) / (self.high - self.low)) * (
            self.right - self.left
        )


class PatientCard(VGroup):
    def __init__(self, patient, x, y, *, width=2.42):
        super().__init__(
            box(x, y, width, 0.65),
            label(patient.id, x - width / 2 + 0.36, y, 33, INK, bold=True),
            label(fmt(patient.baseline), x + width / 2 - 0.25, y, 35, FORECAST, align="right"),
        )


class ArmPanel(VGroup):
    def __init__(self, title, x, y=1.32, *, treated):
        super().__init__()
        self.x, self.y = x, y
        color = TREATMENT if treated else CONTROL
        symbol = "■" if treated else "○"
        self.add(
            box(x, y, 6.02, 1.60, border=color, fill=BG, opacity=0),
            label(f"{symbol}  {title}", x - 2.77, y + 0.53, 30, color, align="left", bold=True),
        )

    def slots(self):
        return (p(self.x - 1.38, self.y - 0.19), p(self.x + 1.38, self.y - 0.19))


def arm_panels():
    return (
        ArmPanel("Treatment", -3.26, treated=True),
        ArmPanel("Control", 3.26, treated=False),
    )


def assignment_slots(panels, allocation):
    return {
        patient: slot
        for arm, panel in zip((allocation.treated, allocation.control), panels)
        for patient, slot in zip(arm, panel.slots())
    }


class NarratedScene(Scene):
    """Seek to a measured speech cue before animating a visual state."""

    number = None

    def construct(self):
        self.camera.background_color = BG
        build = Path(os.environ.get("CA_BUILD_DIR", ROOT / "build")).resolve()
        self.timeline = json.loads((build / "timing" / f"{self.number}.json").read_text())
        self.beats = {beat["id"]: beat for beat in self.timeline["beats"]}
        self.reveals = []
        self.chapter()
        self.advance(self.timeline["duration"], "chapter end")
        if self.reveals:
            marks = build / "marks"
            marks.mkdir(exist_ok=True, parents=True)
            suffix = f"{config.pixel_height}p"
            (marks / f"{self.number}-{suffix}.json").write_text(
                json.dumps(self.reveals, indent=2) + "\n",
            )

    def advance(self, target, source):
        remaining = round((target - self.renderer.time) * config.frame_rate)
        if remaining < -1:
            raise RuntimeError(
                f"CA-{self.number} overran {source} by {-remaining / config.frame_rate:.2f}s"
            )
        if remaining > 0:
            self.wait((remaining + 0.0001) / config.frame_rate)

    def at(self, beat, cue=None, *, offset=0):
        entry = self.beats[beat]
        start = entry["start"] if cue is None else entry["cues"][cue]["start"]
        self.advance(start + offset, beat)

    def mark(self, name):
        """Write the timestamp of a reviewable state and enforce safe geometry."""
        for obj in self.mobjects:
            if obj.get_left()[0] < -6.79 or obj.get_right()[0] > 6.79:
                raise RuntimeError(
                    f"CA-{self.number} {name}: horizontal bounds "
                    f"({obj.get_left()[0]:.2f}, {obj.get_right()[0]:.2f}) for {obj}"
                )
            if obj.get_bottom()[1] < SAFE_BOTTOM - 0.025 or obj.get_top()[1] > 3.84:
                raise RuntimeError(
                    f"CA-{self.number} {name}: vertical bounds "
                    f"({obj.get_bottom()[1]:.2f}, {obj.get_top()[1]:.2f}) for {obj}"
                )
        self.reveals.append({"name": name, "time": round(self.renderer.time, 3)})

    def swap(self, before, after, *, duration=0.44):
        self.play(FadeOut(before), FadeIn(after), run_time=duration, rate_func=smooth)

    def show(self, *objects, duration=0.46):
        self.play(*(FadeIn(obj) for obj in objects), run_time=duration)

    def grow(self, *paths, duration=0.70):
        self.play(*(Create(path) for path in paths), run_time=duration)
