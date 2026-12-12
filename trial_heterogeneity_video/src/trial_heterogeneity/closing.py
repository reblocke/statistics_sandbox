"""The two sources of dispersion and the final appraisal questions."""

from manim import Create, FadeIn, FadeOut, Transform, TransformFromCopy, VGroup

from trial_heterogeneity.model import AXES, TRIALS, constructed_worlds
from trial_heterogeneity.pairs import cards, cards_to_rows, matching_guide, pair_plot
from trial_heterogeneity.style import (
    AMBER, COMMON, EFFECT_CAPTION, INK, LEFT, MUTED, RAW, RIGHT,
    DifferenceAxis, NarratedScene, ci_path, diamond, dot, fmt, label, rule,
)


WORLD_ROWS = (1.15, .69, .23, -.23, -.69)


class WorldPanel:
    """Matched study rows with distinct latent effects and observed estimates."""

    def __init__(self, side, world, name):
        axis_left, axis_right = {
            "center": (-2.58, 2.58),
            "left": (-5.70, -.54),
            "right": (.82, 5.98),
        }[side]
        axis = DifferenceAxis(AXES["mortality"], (-20, -10, 0, 10), -.96,
                              left=axis_left, right=axis_right, tick_size=31)
        self.axis = axis
        self.title = label(name, (axis_left+axis_right)/2, 1.63, 42, INK, bold=True)
        self.ids = VGroup(*(label(str(i), axis_left-.42, y, 35, MUTED)
                            for i, y in enumerate(WORLD_ROWS, 1)))
        self.truths, self.errors, self.dots, self.cis = (VGroup() for _ in range(4))
        for (truth, est), y in zip(world, WORLD_ROWS):
            start, observed = axis.x(truth), axis.x(est.value)
            self.truths.add(diamond(start, y, COMMON, .119))
            if truth != est.value:
                self.errors.add(rule(start, y, observed, y, AMBER, 4.0))
            self.dots.add(dot(observed, y, RAW, .069))
            self.cis.add(ci_path(axis, est, y))
        self.base = VGroup(self.axis, self.title, self.ids)
        self.known = VGroup(self.errors, self.truths, self.dots)


def shape_key(*, known):
    if known:
        return VGroup(
            diamond(-6.05, 2.12, COMMON, .119),
            label("Underlying effect", -5.84, 2.12, 36, COMMON, align="left", bold=True),
            dot(-1.31, 2.12, RAW, .069),
            label("Trial estimate", -1.11, 2.12, 36, INK, align="left"),
            rule(2.34, 2.12, 2.71, 2.12, AMBER, 4.0),
            label("Estimation error", 2.91, 2.12, 36, INK, align="left", max_width=3.35),
        )
    return label("Trial estimates and 95% confidence intervals", 0, 2.12, 41, INK, bold=True)


class TH09(NarratedScene):
    number = "09"

    def chapter(self):
        self.title("Two synthetic worlds with the same estimation errors")
        common, varied = constructed_worlds()
        one = WorldPanel("center", common, "A common underlying effect")
        key = shape_key(known=True)
        scale = label(EFFECT_CAPTION, 0, -1.60, 32, INK)
        self.add(one.axis, one.title, one.ids, scale, key[0], key[1])
        self.at(1, 0)
        self.show(one.truths)
        self.mark("latent-common-effects")
        self.at(1, 2)
        self.play(Create(one.errors), FadeIn(one.dots), *(FadeIn(obj) for obj in key[2:]),
                  run_time=.64)
        self.mark("same-truth-different-estimates")

        self.at(2)
        left = WorldPanel("left", common, "Common effects")
        copied = WorldPanel("right", common, "Second world")
        more = WorldPanel("right", varied, "Different effects")
        self.remove(one.truths, one.errors, one.dots)
        self.add(one.known)
        self.hide(one.title, duration=.22)
        self.play(Transform(one.axis, left.axis), Transform(one.ids, left.ids),
                  Transform(one.known, left.known), FadeIn(left.title), run_time=.75)
        self.remove(one.axis, one.ids, one.known, left.title)
        self.add(left.base, left.known)
        self.play(TransformFromCopy(left.axis, copied.axis), TransformFromCopy(left.ids, copied.ids),
                  TransformFromCopy(left.known, copied.known), FadeIn(copied.title), run_time=.75)
        self.at(2, 1)
        self.play(Transform(copied.known, more.known), run_time=2.25)
        self.swap(copied.title, more.title)
        self.mark("paired-shifts-preserve-estimation-error")
        self.at(2, 2)
        same = label("The estimation errors stay the same", 0, -2.11, 37, AMBER, bold=True)
        self.show(same)
        self.mark("same-error-lengths-across-worlds")

        self.at(3)
        observed = shape_key(known=False)
        equation = label("Estimate  =  underlying effect  +  estimation error",
                         0, -2.11, 37, INK, bold=True, max_width=12.33)
        self.play(*(FadeOut(obj) for obj in (left.truths, left.errors, copied.truths,
                                              copied.errors, *key, same)),
                  FadeIn(left.cis.set_z_index(-1)), FadeIn(more.cis.set_z_index(-1)),
                  FadeIn(observed), FadeIn(equation), run_time=.61)
        self.mark("what-the-trial-reports-show")

        self.at(4)
        title = label("Possible reasons for excess spread", 0, 1.92, 49, INK, bold=True)
        causes = VGroup(
            label("Different treatment questions", LEFT+.49, 1.03, 45, INK, align="left"),
            label("Biased estimates", LEFT+.49, .18, 45, INK, align="left"),
            label("Mischaracterized uncertainty", LEFT+.49, -.66, 45, INK, align="left"),
        )
        self.play(*(FadeOut(obj) for obj in self.body()), FadeIn(title), run_time=.46)
        self.at(4, 1)
        self.show(causes[0], causes[1])
        self.at(4, 2)
        self.show(causes[2])
        self.at(4, 3)
        caveat = label("The observed spread leaves the cause open", 0, -1.87, 47, AMBER,
                       bold=True, max_width=12.2)
        self.show(caveat)
        self.mark("excess-dispersion-has-several-possible-sources")


class TH10(NarratedScene):
    number = "10"

    def chapter(self):
        self.title("A framework for reading trial results")
        a, b = cards("AB")
        possible = label("Severity  ·  Treatment timing  ·  Phenotype",
                         0, -.86, 46, MUTED, max_width=12.22)
        self.add(a, b, possible)
        self.mark("opening-conjectures-return")
        self.at(1, 1)
        plot = pair_plot("AB")
        cards_to_rows(self, (a, b), plot, (possible,))
        guide = matching_guide(plot)
        gap = TRIALS["B"].minus(TRIALS["A"])
        equal_estimates = label(f"Observed difference  {fmt(gap.value)} pp",
                                0, -2.035, 42, AMBER, bold=True)
        self.add(guide.set_z_index(-1))
        self.show(equal_estimates)
        self.mark("opening-estimates-revisited")

        self.at(2)
        premise = VGroup(
            label("Comparable questions  ·  Credible estimates and uncertainty",
                  0, 2.03, 39, MUTED, max_width=12.24),
            rule(LEFT+.03, 1.70, RIGHT-.03, 1.70),
        )
        self.play(FadeOut(plot.group), FadeOut(guide), FadeOut(equal_estimates),
                  FadeIn(premise), run_time=.51)
        questions = tuple(
            VGroup(label(str(index), LEFT+.13, y, 47, COMMON, bold=True, align="left"),
                   label(words, LEFT+.81, y, 47, INK, align="left", bold=True, max_width=11.78))
            for index, (y, words) in enumerate((
                (1.15, "What variation did we observe?"),
                (.29, "What variation should we expect?"),
                (-.57, "How unusual is the spread given that uncertainty?"),
            ), 1)
        )
        for i, item in enumerate(questions):
            self.at(2, i+2)
            self.show(item)
        self.mark("three-appraisal-questions")

        self.at(3, 0)
        biology = label("Independent biological evidence can motivate a hypothesis",
                        LEFT+.13, -1.43, 38, MUTED, align="left", max_width=12.32)
        self.show(biology)
        self.at(3, 1)
        valid_here = label("Fit here leaves effects in other populations uncertain",
                           LEFT+.13, -1.95, 38, MUTED, align="left", max_width=12.32)
        self.show(valid_here)
        self.mark("interpretive-limits")

        self.at(4)
        final = label("Establish the phenomenon\nbefore explaining it", 0, .32, 84, INK,
                      bold=True, max_width=12.22)
        self.hide(*self.mobjects, duration=.29)
        self.show(final, duration=.54)
        self.mark("closing-title")
