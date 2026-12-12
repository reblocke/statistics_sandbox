"""A controlled shift in underlying effects and a clinical appraisal framework."""

from manim import Create, FadeIn, VGroup

from trial_heterogeneity.model import constructed_worlds
from trial_heterogeneity.style import (
    AMBER, COMMON, EFFECT_CAPTION, INK, LEFT, MUTED, RAW, RIGHT,
    NarratedScene, ci_path, diamond, dot, label, mortality_axis, point, rule,
)


WORLD_ROWS = (1.40, .93, .46, -.01, -.48)


def shape_key():
    return VGroup(
        VGroup(diamond(-6.07, 2.12, COMMON, .119),
               label("Underlying effect", -5.82, 2.12, 36, COMMON, align="left",
                     bold=True, max_width=3.75)),
        VGroup(dot(-1.48, 2.12, RAW, .072),
               label("Trial estimate", -1.24, 2.12, 36, INK, align="left", max_width=3.12)),
        VGroup(rule(2.52, 2.12, 2.87, 2.12, AMBER, 4.0),
               label("Estimation error", 3.06, 2.12, 36, INK, align="left", max_width=3.27)),
    )


class TH05(NarratedScene):
    number = "05"

    def chapter(self):
        self.title("A separate hypothetical example")
        common, varied = constructed_worlds()
        axis = mortality_axis(y=-.88, left=-4.72, right=5.98, caption=EFFECT_CAPTION)
        trial_names = VGroup(*(label(f"Trial {i}", LEFT+.13, y, 36, MUTED, align="left")
                              for i, y in enumerate(WORLD_ROWS, 1)))
        key = shape_key()
        truths = VGroup()
        estimates = VGroup()
        errors = VGroup()
        rows = []
        for (truth, estimate), y in zip(common, WORLD_ROWS):
            start = axis.x(truth)
            observed = axis.x(estimate.value)
            diamond_mark = diamond(start, y, COMMON, .119)
            estimate_mark = dot(observed, y, RAW, .070)
            truths.add(diamond_mark)
            estimates.add(estimate_mark)
            if truth != estimate.value:
                error = rule(start, y, observed, y, AMBER, 4.0)
                errors.add(error)
                rows.append(VGroup(error, diamond_mark, estimate_mark))
            else:
                rows.append(VGroup(diamond_mark, estimate_mark))

        self.add(axis, trial_names)
        self.show(key[0], truths, duration=.42)
        self.mark("common-underlying-effects")
        self.at(1, 1)
        self.play(Create(errors), FadeIn(estimates), FadeIn(key[1]), FadeIn(key[2]),
                  run_time=.61)
        self.mark("underlying-effect-and-estimation-error")
        self.at(1, 2)
        shifts = [axis.x(new[0])-axis.x(old[0]) for old, new in zip(common, varied)]
        # Moving a whole row preserves its signed error exactly throughout the animation.
        self.remove(errors, truths, estimates)
        self.add(*rows)
        self.play(*(row.animate.shift(point(dx, 0)) for row, dx in zip(rows, shifts)),
                  run_time=1.17)
        self.at(1, 3)
        shift_label = label("Different underlying effects  ·  Same estimation errors",
                            0, -2.03, 42, INK, bold=True, max_width=12.2)
        self.show(shift_label)
        self.mark("shift-effects-without-changing-errors")

        self.at(2)
        for row in rows:
            self.remove(row)
            self.add(*row)
        visible = label("Trial estimates and 95% confidence intervals",
                        0, 2.12, 41, INK, bold=True, max_width=11.9)
        intervals = VGroup(*(ci_path(axis, estimate, y)
                             for (_, estimate), y in zip(varied, WORLD_ROWS)))
        self.hide(*truths, *errors, *key, shift_label, duration=.29)
        self.show(intervals.set_z_index(-1), visible, duration=.37)
        self.mark("observed-estimates-and-intervals")

        self.at(2, 2)
        self.hide(*self.body(), duration=.27)
        premise = label("Comparable treatment questions", LEFT+.17, 1.99, 40, MUTED, align="left")
        self.show(premise, duration=.36)
        self.at(2, 3)
        uncertainty = label("Credible estimates and standard errors",
                            LEFT+.17, 1.45, 40, MUTED, align="left")
        separator = rule(LEFT+.12, 1.06, RIGHT-.12, 1.06)
        self.show(uncertainty, separator, duration=.39)
        for cue, text, y in (
            (4, "What spread did we observe?", .63),
            (5, "What spread would sampling alone produce?", -.20),
            (6, "How unusual is the observed spread?", -1.03),
        ):
            self.at(2, cue)
            self.show(label(text, LEFT+.17, y, 49, INK, align="left",
                            bold=True, max_width=12.0), duration=.41)
        self.mark("three-clinical-appraisal-questions")

        self.at(3, 1)
        caveat = label("Excess spread leaves the cause open", LEFT+.17, -1.95, 42,
                       AMBER, align="left", bold=True)
        self.show(caveat)
        self.mark("the-cause-remains-open")

        self.at(4)
        final = label("Establish the phenomenon\nbefore explaining it", 0, .32, 84, INK,
                      bold=True, max_width=12.22)
        self.hide(*self.mobjects, duration=.26)
        self.show(final, duration=.47)
        self.mark("closing-title")
