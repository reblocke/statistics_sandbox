"""Threshold and direct-comparison counterexamples."""

from manim import Create, FadeIn, FadeOut, Rectangle, Transform, ValueTracker, VGroup

from trial_heterogeneity.model import AXES, FIXTURE, TRIALS, Estimate, Z
from trial_heterogeneity.style import (
    AMBER, BG, CONTRAST_CAPTION, CONTRAST_TICKS, EFFECT_CAPTION, INK, LEFT,
    MUTED, NULL, RIGHT, DifferenceAxis, ForestPlot, ForestRow, NarratedScene,
    TrialCard, arrow, bracket, ci_path, dot, fmt, interval_text, label,
    mortality_axis, panel, point, prompt, rule,
)


PAIR_Y = (1.22, .13)
PAIR_X = (-3.12, 3.12)


def cards(names):
    return tuple(TrialCard(name, TRIALS[name], x, .72) for x, name in zip(PAIR_X, names))


def pair_plot(names):
    axis = mortality_axis(caption=EFFECT_CAPTION)
    plot = ForestPlot(axis, tuple(TRIALS[name] for name in names), PAIR_Y,
                      LEFT+.04, names=tuple(f"Trial {name}" for name in names), readouts=True)
    plot.group.add(axis.guide(0, 1.82).set_z_index(-1),
                   label("No effect", axis.x(0), 2.12, 36, MUTED),
                   label("Estimate and 95% CI", LEFT+.04, 2.12, 36, MUTED, align="left"))
    return plot


def matching_guide(plot):
    x = plot.axis.x(plot.trials[0].value)
    return rule(x, PAIR_Y[1]-.16, x, PAIR_Y[0]+.16, AMBER, 3.2, dash=.1).set_z_index(-1)


def cards_to_rows(scene, card_items, plot, extra=()):
    """Follow the study names into the vertical lanes as the verdicts disappear."""
    names = [card[1] for card in card_items]
    shells = [VGroup(card[0], *card[2:]) for card in card_items]
    marks = VGroup(*(obj for obj in plot.group if obj is not plot.ids))
    scene.remove(*card_items)
    scene.add(*shells, *names)
    scene.hide(*shells, *extra, duration=.25)
    scene.play(*(Transform(name, target) for name, target in zip(names, plot.ids)),
               FadeIn(marks), run_time=.62)
    scene.remove(*names, marks)
    scene.add(plot.group)


def contrast_axis(y=-.85):
    return DifferenceAxis(AXES["contrast"], CONTRAST_TICKS, y, caption=CONTRAST_CAPTION)


def contrast_chart(value, expression, *, show_interval=False):
    axis = contrast_axis()
    y = .27
    result = ForestRow(axis, value, y, color=AMBER)
    contrast = label(f"{expression} = {fmt(value.value, signed=True)} pp", axis.x(value.value),
                     y+.42, 52, AMBER, bold=True)
    # At zero, the guide shares the result's x position and ends below its label.
    at_zero = value.value == 0
    guide_top = contrast.get_bottom()[1]-.09 if at_zero else .84
    guide = axis.guide(0, guide_top).set_z_index(-1)
    zero_x = RIGHT-.12 if at_zero else axis.x(0)-.23
    zero = label("Zero = equal effects", zero_x, .93, 37, MUTED, align="right")
    bounds = label(f"95% CI  {interval_text(value)} pp", axis.x(value.value), y-.39, 38, INK, backdrop=True)
    group = VGroup(axis, guide, zero, contrast, result.estimate_dot)
    if show_interval:
        group.add(result.interval, bounds)
    return group, result.interval, bounds


class TH01(NarratedScene):
    number = "01"

    def chapter(self):
        self.title("Conflicting trials or conflicting interpretations?")
        assumptions = label("Synthetic sepsis trials  ·  Same intervention  ·  28-day mortality",
                            0, 2.08, 37, MUTED, max_width=12.35)
        a, b = cards("AB")
        self.add(assumptions, a, b)
        self.mark("opening-verdicts")
        self.at(1, 4)
        question = prompt("Did the second trial fail to replicate?")
        self.show(question)
        self.mark("replication-question")

        self.at(2)
        possible = label("Possible explanations", 0, -.58, 37, MUTED)
        suggestions = tuple(label(word, x, -1.23, 42, INK, bold=True)
                            for word, x in zip(("Severity", "Treatment timing", "Phenotype"),
                                               (-4.14, -.12, 3.98)))
        self.swap(question, possible)
        for i, item in enumerate(suggestions):
            if i:
                self.at(2, i)
            self.show(item)
        self.mark("possible-explanations")

        self.at(3)
        plot = pair_plot("AB")
        cards_to_rows(self, (a, b), plot, (assumptions, possible, *suggestions))
        self.mark("estimates-and-intervals")
        self.at(3, 2)
        guide = matching_guide(plot)
        meaning = label(f"Both estimates = {fmt(plot.trials[0].value)} percentage points", 0, -2.04, 42, AMBER, bold=True)
        self.add(guide.set_z_index(-1))
        self.show(meaning)
        self.mark("coincident-point-estimates")
        self.at(3, 4)
        wider = label("Trial B has the wider interval", 0, -2.04, 42, INK)
        self.swap(meaning, wider)
        self.at(4, 1)
        close = prompt("What difference in the estimates would we explain?")
        self.swap(wider, close)
        self.mark("aligned-estimates-close")


class TH02(NarratedScene):
    number = "02"

    def chapter(self):
        self.title("A controlled change in precision")
        original = TRIALS["A"]
        axis = mortality_axis(caption=EFFECT_CAPTION)
        x = axis.x(original.value)
        y = .59
        tracker = ValueTracker(original.se)
        self.add(axis, axis.guide(0, 1.76).set_z_index(-1),
                 label("No effect", axis.x(0)-.09, 2.10, 36, MUTED, align="right"))
        fixed = label(f"Fixed estimate  {fmt(original.value, 1)} pp", -1.37, 1.33, 46, INK, bold=True)
        separator = rule(LEFT+.35, -.09, RIGHT-.15, -.09)
        self.add(fixed, separator)
        span = ci_path(axis, original, y)

        def current():
            return Estimate(original.value, tracker.get_value())

        def update_interval(obj):
            obj.become(ci_path(axis, current(), y))

        def readouts():
            est = current()
            return (
                f"SE {est.se:.3f} pp",
                f"p = {est.p:.4f}",
                "Reject at 5%" if est.rejects else "Do not reject at 5%",
            )

        def refresh(obj):
            state = readouts()
            if obj.rendered_state != state:
                obj.become(VGroup(
                    label(state[0], -4.19, -.44, 37, MUTED),
                    label(state[1], -.44, -.44, 38, INK),
                    label(state[2], 3.89, -.44, 38, INK, bold=True, backdrop=True),
                ))
                obj.rendered_state = state

        numbers = VGroup()
        numbers.rendered_state = None
        refresh(numbers)

        def sweep(target, seconds, *extra):
            updaters = ((span, update_interval), (numbers, refresh), *extra)
            for obj, update in updaters:
                obj.add_updater(update)
            self.play(tracker.animate.set_value(target), run_time=seconds)
            for obj, update in updaters:
                update(obj)
                obj.remove_updater(update)

        fixed_dot = dot(x, y)
        self.add(span, fixed_dot, numbers)
        self.mark("fixed-estimate-initial")
        before, after = (FIXTURE["threshold"][name] for name in ("before", "after"))
        self.at(1, 2)
        sweep(2.43, 2.05)
        self.at(2)
        sweep(before, 1.45)
        zoom_axis = DifferenceAxis((-.06, .06), (0,), .78, left=3.49, right=5.79, tick_size=30)
        zoom = VGroup(
            panel(4.64, 1.16, 3.36, 1.62, fill=BG),
            label("CI endpoint", 4.64, 1.72, 36, INK, bold=True),
            label("Magnified scale (pp)", 4.64, 1.36, 31, MUTED, max_width=3.05),
            zoom_axis, zoom_axis.guide(0, 1.17),
            label("−0.06", zoom_axis.left, .55, 30, MUTED),
            label("+0.06", zoom_axis.right, .55, 30, MUTED),
        )

        def endpoint():
            edge = zoom_axis.x(current().interval[1])
            return VGroup(rule(zoom_axis.left, 1.06, edge, 1.06, AMBER, 3.9),
                          rule(edge, .975, edge, 1.145, AMBER, 3.9))

        detail = endpoint()
        self.show(zoom, detail, duration=.38)
        detail_update = (detail, lambda obj: obj.become(endpoint()))
        self.mark("just-below-alpha")
        self.at(2, 3)
        sweep(abs(original.value)/Z, .72, detail_update)
        self.wait(.29)
        sweep(after, .80, detail_update)
        self.mark("just-above-alpha")

        self.at(3)
        self.hide(span, numbers, fixed, separator, fixed_dot, zoom, detail)
        # Same scale and fixed x position in the before/after view.
        rows = []
        for index, se in enumerate((before, after)):
            yy = (1.24, .20)[index]
            est = Estimate(original.value, se)
            rows.extend([
                ForestRow(axis, est, yy),
                label(f"SE {se:.2f} pp", LEFT+.02, yy, 36, MUTED, align="left"),
                label(f"Upper end  {fmt(est.interval[1], 4, signed=True)} pp",
                      x-.17, yy+.34, 37, INK, backdrop=True),
                label(f"p = {est.p:.4f}", RIGHT-.10, yy+.26, 38, INK, align="right"),
                label("Reject" if est.rejects else "Do not reject", RIGHT-.10, yy-.15,
                      37, AMBER, align="right", bold=True),
            ])
        paired = VGroup(*rows)
        self.show(paired)
        self.mark("nearly-identical-intervals-opposite-decisions")
        self.at(4)
        protocol = VGroup(
            panel(0, .59, 10.0, 2.17),
            label("Repeat the trial", 0, 1.18, 54, bold=True),
            label("Same protocol and analysis", 0, .58, 42, MUTED),
            label("New patients and a new randomization", 0, .08, 38, MUTED, max_width=9.36),
        )
        self.hide(*self.body(), duration=.27)
        self.show(protocol, duration=.27)
        self.mark("repeated-protocol-bridge")


class TH05(NarratedScene):
    number = "05"

    def chapter(self):
        self.title("Direct contrasts  ·  Independent normal estimates")
        plot = pair_plot("AB")
        self.add(plot.group)
        self.at(1, 1)
        arrows = VGroup(*(arrow(row.center_x, y-.19, plot.axis.x(0), y-.19, NULL)
                          for row, y in zip(plot.rows, PAIR_Y)))
        nulls = VGroup(*(label(f"Trial {name} effect = 0", RIGHT-.03, y-.19,
                               36, MUTED, align="right") for name, y in zip("AB", PAIR_Y)))
        self.play(Create(arrows), FadeIn(nulls), run_time=.62)
        self.mark("two-comparisons-with-zero")
        self.at(1, 4)
        question = prompt("How should we compare the effects?")
        self.show(question)
        self.mark("direct-comparison-question")

        self.at(2)
        result = TRIALS["B"].minus(TRIALS["A"])
        guide = matching_guide(plot)
        compare = label(f"B − A = {fmt(result.value)} pp", 0, -2.04, 45, AMBER, bold=True)
        self.hide(arrows, nulls, question, duration=.23)
        self.show(guide, compare, duration=.25)
        self.mark("compare-A-with-B")
        self.at(2, 2)
        chart, interval, bounds = contrast_chart(result, "B − A")
        self.hide(plot.group, guide, compare, duration=.25)
        self.show(chart, duration=.33)
        self.mark("equal-effect-zero")

        left, right = TRIALS["A"], TRIALS["B"]
        self.at(3)
        vars_title = label("Variance of the difference", 0, 2.03, 40, MUTED)
        variances = label(f"{fmt(left.se)}² + {fmt(right.se)}² = {fmt(result.variance)} pp²",
                          0, 1.53, 49, INK, bold=True)
        self.show(vars_title)
        self.at(3, 1)
        inputs = label(f"Trial A SE {fmt(left.se)} pp   ·   Trial B SE {fmt(right.se)} pp",
                       0, 2.03, 40, MUTED)
        self.swap(vars_title, inputs)
        self.at(3, 2)
        self.show(variances)
        self.mark("independent-variances-add")
        self.at(3, 3)
        se = label(f"SE of B − A  =  √{fmt(result.variance)}  =  {fmt(result.se, 2)} pp",
                   0, 1.61, 45, INK, bold=True)
        self.hide(inputs, variances, duration=.22)
        self.show(se, duration=.22)
        self.at(3, 4)
        self.play(Create(interval), FadeIn(bounds), run_time=.66)
        self.mark("B-minus-A-interval")
        self.at(4)
        note = label("Effects could differ in either direction", 0, -2.04,
                     41, INK, bold=True)
        self.show(note)
        self.mark("B-minus-A-interpretation")


class TH06(NarratedScene):
    number = "06"

    def chapter(self):
        self.title("Direct contrasts  ·  Independent normal estimates")
        c, d = cards("CD")
        lead = label("Two more synthetic trials", 0, 2.08, 39, MUTED)
        self.add(c, d, lead)
        self.at(1, 1)
        question = prompt("Would you count these as two trials that agree?")
        self.show(question)
        self.mark("matching-verdicts-question")

        self.at(2)
        plot = pair_plot("CD")
        cards_to_rows(self, (c, d), plot, (lead, question))
        self.mark("opposite-observed-directions")
        self.at(2, 2)
        overlap_low = TRIALS["D"].interval[0]
        overlap_high = TRIALS["C"].interval[1]
        low, high = (plot.axis.x(v) for v in (overlap_low, overlap_high))
        overlap = Rectangle(width=high-low, height=1.36, fill_color=NULL, fill_opacity=.32,
                            stroke_width=0).move_to(point((low+high)/2, .66))
        overlap_label = label("CI overlap", high+.24, 1.01, 37, MUTED, align="left")
        self.add(overlap.set_z_index(-1))
        self.show(overlap_label)
        self.mark("overlap-visible-on-shared-axis")
        self.at(2, 3)
        delta = TRIALS["D"].minus(TRIALS["C"])
        x1, x2 = (row.center_x for row in plot.rows)
        span = bracket(x1, x2, -.37)
        drop = VGroup(rule(x1, PAIR_Y[0]-.10, x1, -.37, AMBER, 2, dash=.07),
                      rule(x2, PAIR_Y[1]-.10, x2, -.37, AMBER, 2, dash=.07))
        gap = label(f"{fmt(delta.value)} pp apart", (x1+x2)/2, -.65, 39, AMBER, bold=True)
        self.play(FadeOut(overlap), FadeOut(overlap_label), Create(drop), Create(span),
                  FadeIn(gap), run_time=.60)
        self.mark("nine-point-span")

        self.at(3)
        chart, interval, bounds = contrast_chart(delta, "D − C")
        se = label(f"SE of the difference  {fmt(delta.se, 2)} pp", 0, 1.78, 45, INK)
        self.hide(plot.group, drop, span, gap, duration=.25)
        self.show(chart, duration=.33)
        self.at(3, 1)
        self.show(se)
        self.at(3, 2)
        self.play(Create(interval), FadeIn(bounds), run_time=.67)
        self.mark("D-minus-C-interval")
        self.at(3, 4)
        reading = label("Equal effects are difficult to reconcile with these estimates",
                        0, -2.04, 40, INK, bold=True, max_width=12.35)
        self.show(reading)

        self.at(4)
        recap = pair_recap()
        self.hide(chart, se, interval, bounds, reading, duration=.29)
        self.show(recap, duration=.30)
        self.mark("verdicts-versus-differences")


def pair_recap():
    items = [label("Trials", -5.61, 1.8, 38, MUTED, align="left"),
             label("Significance labels", -2.77, 1.8, 38, MUTED, align="left"),
             label("Gap between estimates", 2.45, 1.8, 37, MUTED, align="left", max_width=3.73)]
    for names, y in zip(("AB", "CD"), (.87, -.38)):
        a, b = (TRIALS[name] for name in names)
        items.extend([
            panel(0, y, 12.30, 1.02),
            label(" and ".join(names), -5.61, y, 49, INK, bold=True, align="left"),
            label("Same label" if a.rejects == b.rejects else "Different labels",
                  -2.77, y, 45, INK, align="left"),
            label(f"{fmt(b.minus(a).value)} pp apart", 2.45, y, 45, AMBER,
                  bold=True, align="left"),
        ])
    return VGroup(*items)
