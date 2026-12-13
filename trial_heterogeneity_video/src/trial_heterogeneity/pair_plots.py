"""Shared scales and observations for the two pairs of hypothetical sepsis trials."""

from manim import VGroup

from trial_heterogeneity.model import AXES, TRIALS
from trial_heterogeneity.style import (
    AMBER, CONTRAST_TICKS, INK, LEFT, MUTED, RIGHT, DifferenceAxis, ForestRow,
    fmt, label, mortality_axis,
)


ROWS = (1.98, .99)
PLOT_LEFT, PLOT_RIGHT = -4.65, 3.03
READOUT_LEFT = 3.48
CONTRAST_Y = -1.16


def study_scale():
    axis = mortality_axis(y=.24, left=PLOT_LEFT, right=PLOT_RIGHT, tick_size=30)
    frame = VGroup(
        axis, axis.guide(0, 2.39).set_z_index(-1),
        label("28-day mortality, treatment − control (percentage points)",
              LEFT, 2.88, 34, INK, align="left", max_width=RIGHT-LEFT),
        label("0 = no effect", axis.x(0)+.13, 2.40, 30, MUTED, align="left"),
        label("95% CI", READOUT_LEFT, 2.43, 32, MUTED, align="left"),
    )
    return axis, frame


class PairResults:
    """The same measured positions and readouts in the opening, comparison and return."""

    def __init__(self, axis, names):
        title = {"AB": "Two hypothetical sepsis trials", "CD": "A second pair of sepsis trials"}[names]
        self.title = label(title, LEFT, 3.49, 45, INK, bold=True, align="left")
        self.ids, self.estimates, self.verdicts = VGroup(), VGroup(), VGroup()
        for name, y in zip(names, ROWS, strict=True):
            trial = TRIALS[name]
            low, high = trial.interval
            row = ForestRow(axis, trial, y, radius=.09)
            value = label(fmt(trial.value, int(trial.value % 1 != 0), signed=True),
                          row.center_x, y+.30, 35, INK, bold=True)
            interval = label(f"{fmt(low, 1, signed=True)} to {fmt(high, 1, signed=True)}",
                             READOUT_LEFT, y, 36, INK, align="left", max_width=RIGHT-READOUT_LEFT)
            verdict = "Significant" if trial.rejects else "Nonsignificant"
            self.ids.add(label(f"Trial {name}", LEFT, y, 39, MUTED, bold=True, align="left"))
            self.estimates.add(VGroup(row, value, interval))
            self.verdicts.add(label(verdict, READOUT_LEFT, y-.48, 31, MUTED,
                                    align="left", max_width=RIGHT-READOUT_LEFT))
        self.group = VGroup(self.title, self.ids, self.estimates, self.verdicts)


def comparison_scale():
    axis = DifferenceAxis(AXES["contrast"], CONTRAST_TICKS, -1.54, left=PLOT_LEFT,
                          right=PLOT_RIGHT, tick_size=30)
    frame = VGroup(
        axis, axis.guide(0, -.76).set_z_index(-1),
        label("Difference between trials", LEFT, -.47, 39, INK,
              align="left", max_width=6.7),
        label("95% CI uses both standard errors", RIGHT, -.47, 31, MUTED,
              align="right", max_width=5.65),
        label("0 = equal effects", axis.x(0), -2.15, 29, MUTED),
    )
    return axis, frame


def comparison_row(axis, first, second):
    difference = TRIALS[second].minus(TRIALS[first])
    low, high = difference.interval
    return VGroup(
        label(f"{second} − {first}", LEFT, CONTRAST_Y, 39, INK, bold=True, align="left"),
        ForestRow(axis, difference, CONTRAST_Y, color=AMBER, radius=.092),
        label(f"{fmt(difference.value, signed=True)} pp", READOUT_LEFT, CONTRAST_Y+.14,
              41, AMBER, bold=True, align="left"),
        label(f"[{fmt(low, 1, signed=True)}, {fmt(high, 1, signed=True)}]",
              READOUT_LEFT, CONTRAST_Y-.38, 35, INK, align="left", max_width=RIGHT-READOUT_LEFT),
    )
