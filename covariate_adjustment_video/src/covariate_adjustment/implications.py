"""The move from prognostic scores to trial precision and interpretation."""

from math import sqrt

from manim import FadeOut, Rectangle, Transform, TransformFromCopy, VGroup
from scipy.special import ndtri

from covariate_adjustment.statistics import efficiency_examples, mortality_example, mortality_intervals
from covariate_adjustment.style import (
    ADJUSTED, BORDER, CONTROL, FORECAST, INK, LEFT_EDGE, MUTED, RAW, RIGHT_EDGE,
    TREATMENT, TRUTH, DifferenceAxis, NarratedScene, arrow, box, fmt, header, label,
    line, marker, mathrow, p, question,
)


def node(value, x, y, width, *, color=INK, size=31, height=0.72):
    caption = label(value, x, y, size, color, bold=True)
    zoom = min((width - 0.26) / caption.width, (height - 0.14) / caption.height, 1)
    caption.scale(zoom)
    return VGroup(box(x, y, width, height, border=color if color != INK else BORDER), caption)


def filled_range(left, right, y, height, color, opacity=1):
    return Rectangle(
        width=right - left, height=height, fill_color=color, fill_opacity=opacity,
        stroke_width=0,
    ).move_to(p((left + right) / 2, y))


def interval_line(axis, limits, y, color, style, center=0):
    left, right = (axis.x(limit) for limit in limits)
    return VGroup(
        line(left, y, right, y, color, 5.4),
        line(left, y - 0.12, left, y + 0.12, color, 3.1),
        line(right, y - 0.12, right, y + 0.12, color, 3.1),
        marker(style, axis.x(center), y, 0.087),
    )


class MortalityRisk(NarratedScene):
    number = "09"

    def chapter(self):
        example = mortality_example()
        title = header("From hemoglobin to mortality risk", "Baseline information  /  Prognostic scores")
        hemoglobin = VGroup(
            node("Baseline hemoglobin", -3.48, 0.82, 4.86, color=FORECAST, height=0.90),
            arrow(-0.98, 0.82, 0.83, 0.82, MUTED),
            node("Follow-up hemoglobin\nunder usual care", 3.48, 0.82, 5.02, height=1.15),
        )
        self.add(title)
        self.at("hemoglobin")
        self.show(hemoglobin)
        self.mark("baseline-hemoglobin-forecast")

        self.at("hemoglobin", 1)
        carbon = VGroup(*(
            node(value, -4.43, y, 3.74, color=FORECAST)
            for y, value in zip((1.69, 0.72, -0.25), ("Baseline PaCO₂", "Ventilation", "Respiratory mechanics"))
        ))
        carbon_paths = VGroup(*(
            line(-2.55, y, -1.48, 0.72, FORECAST, 2.1) for y in (1.69, 0.72, -0.25)
        ))
        carbon_forecast = VGroup(
            arrow(-1.48, 0.72, 0.40, 0.72, MUTED),
            node("Follow-up PaCO₂\nunder usual care", 3.02, 0.72, 5.02, height=1.15),
        )
        self.play(FadeOut(hemoglobin), run_time=0.30)
        self.show(carbon)
        self.at("hemoglobin", 2)
        self.grow(*carbon_paths)
        self.show(carbon_forecast)
        self.mark("physiological-forecast")

        self.at("question")
        prompt = question("How could we forecast 28-day mortality?")
        self.show(prompt)
        self.mark("mortality-question")

        self.at("model")
        self.play(FadeOut(carbon), FadeOut(carbon_paths), FadeOut(carbon_forecast),
                  FadeOut(prompt), run_time=0.33)
        inputs = VGroup(*(
            node(value, -4.59, y, 3.40, color=FORECAST)
            for y, value in zip((1.69, 0.72, -0.25), ("Age", "Chronic disease", "Baseline organ failure"))
        ))
        routes = VGroup(*(
            line(-2.87, y, -2.29, 0.72, FORECAST, 2.0) for y in (1.69, 0.72, -0.25)
        ))
        model = node("Fixed\nprognostic model", -0.79, 0.72, 2.95, height=1.14)
        output = node("Predicted 28-day\nmortality risk", 3.94, 0.72, 4.60, height=1.14)
        baseline_only = label("Inputs and scoring rule fixed before randomization", 0, -1.35, 34, MUTED)
        self.show(inputs)
        self.at("model", 1)
        self.grow(*routes)
        self.show(model, baseline_only)
        self.at("model", 2)
        output_path = arrow(0.71, 0.72, 1.61, 0.72, MUTED)
        self.grow(output_path)
        self.show(output)
        self.mark("sepsis-baseline-score")

        self.at("predicted")
        self.play(FadeOut(inputs), FadeOut(routes), FadeOut(model), FadeOut(output_path),
                  FadeOut(output), FadeOut(baseline_only), run_time=0.35)
        table_x = (-6.03, -0.82, 2.02, 5.18)
        table = VGroup(
            label("Hypothetical 28-day mortality", table_x[0], 2.10, 31, MUTED, align="left"),
            label("■  Treatment", table_x[1], 1.55, 34, TREATMENT, bold=True),
            label("○  Control", table_x[2], 1.55, 34, CONTROL, bold=True),
            label("Difference", table_x[3], 1.55, 33, INK, bold=True),
            line(-6.04, 1.27, 6.15, 1.27),
            line(-6.04, 0.48, 6.15, 0.48),
            line(-6.04, -0.29, 6.15, -0.29),
        )

        def table_row(caption, values, difference, y, color):
            return VGroup(
                label(caption, table_x[0], y, 35, color, align="left"),
                label(f"{fmt(values[0] * 100, 0)}%", table_x[1], y, 43, color),
                label(f"{fmt(values[1] * 100, 0)}%", table_x[2], y, 43, color),
                label(f"{fmt(difference * 100, 0, signed=True)} pp", table_x[3], y, 40, color),
            )

        predicted = table_row("Baseline forecast", example.predicted, example.d, 0.88, FORECAST)
        observed = table_row("Observed mortality", example.observed, example.u, 0.09, RAW)
        self.show(table, predicted[:3])
        self.at("predicted", 1)
        self.show(predicted[3])
        self.mark("forecast-risk-and-contrast")

        self.at("observed")
        self.show(observed[:3])
        self.at("observed", 1)
        self.show(observed[3])
        self.mark("observed-risk-and-contrast")

        self.at("correct")
        axis = DifferenceAxis(
            -8, 8, (-8, -4, 0, 4, 8), -1.46, left=-5.34, right=5.34,
            caption="Treatment minus control (percentage points)",
        )
        forecast_x, raw_x = axis.x(example.d * 100), axis.x(example.u * 100)
        guide_y = -0.93
        contrast_marks = VGroup(
            line(forecast_x, axis.y, forecast_x, guide_y, FORECAST, 2.7, dashed=True),
            line(raw_x, axis.y, raw_x, guide_y, RAW, 2.7),
            marker("forecast", forecast_x, axis.y),
            marker("raw", raw_x, axis.y),
            label(f"Forecast {fmt(example.d * 100, 0, signed=True)}", forecast_x + 0.18, guide_y, 30,
                  FORECAST, align="left"),
            label(f"Observed {fmt(example.u * 100, 0)}", raw_x - 0.18, guide_y, 30,
                  RAW, align="right"),
        )
        self.show(axis, contrast_marks)
        self.at("correct", 1)
        correction = arrow(forecast_x, guide_y, raw_x, guide_y, ADJUSTED)
        result = label(f"{fmt(example.v * 100, 0)} pp", (forecast_x + raw_x) / 2,
                       -0.57, 37, ADJUSTED, bold=True)
        self.grow(correction)
        self.show(result)
        self.mark("signed-mortality-risk-correction")

        self.at("target")
        self.play(FadeOut(axis), FadeOut(contrast_marks), FadeOut(correction),
                  FadeOut(result), run_time=0.33)
        equation = mathrow(
            -0.93, (f"{fmt(example.u * 100, 0)} pp", RAW), "−",
            (f"({fmt(example.d * 100, 0, signed=True)} pp)", FORECAST), "=",
            (f"{fmt(example.v * 100, 0)} pp", ADJUSTED), size=55,
        )
        self.show(equation)
        self.at("target", 2)
        target = label("Same target: difference in 28-day mortality risk", 0, -1.74, 36, ADJUSTED, bold=True)
        self.show(target)
        self.mark("same-risk-difference-target")


class RecoverInformation(NarratedScene):
    number = "10"

    def chapter(self):
        zero, quarter, half = efficiency_examples()
        title = header("How much information can we recover?", "Idealized continuous outcome  /  Appropriate scaling")
        self.add(title)
        self.at("setup")
        baseline = VGroup(
            label("Within-arm outcome variance", -5.42, 1.82, 42, INK, align="left", bold=True),
            label("Equal arm sizes  /  Constant additive effect", -5.42, 1.32, 33, MUTED, align="left"),
        )
        left, right = -5.42, 5.42
        span = right - left
        bar_y = 0.60
        bar_height = 0.56
        whole = filled_range(left, right, bar_y, bar_height, RAW)
        ticks = VGroup(*(
            label(f"{fmt(value * 100, 0)}%", left + span * value, 0.03, 30, MUTED)
            for value in (0, 0.5, 1)
        ))
        state = label("100% remains", 0, -0.73, 40, RAW, bold=True)
        self.show(baseline)
        self.at("setup", 2)
        self.show(whole, ticks, state)
        self.mark("within-arm-outcome-variance")

        self.at("question")
        prompt = question("How much would precision improve if half were predictable?")
        self.show(prompt)
        self.mark("variance-explained-question")

        self.at("quarter")
        self.play(FadeOut(prompt), FadeOut(state), run_time=0.31)
        boundary = left + span * float(quarter.r_squared)
        predictable = filled_range(left, left + 0.003, bar_y, bar_height, FORECAST)
        self.add(predictable)
        self.play(Transform(predictable, filled_range(left, boundary, bar_y, bar_height, FORECAST)),
                  run_time=0.73)
        bar_labels = VGroup(
            label("25% predictable", (left + boundary) / 2, -0.70, 35, FORECAST, bold=True),
            label("75% remains", (boundary + right) / 2, -0.70, 35, RAW, bold=True),
        )
        self.show(bar_labels)
        self.mark("quarter-explained")

        self.at("half")
        self.play(FadeOut(bar_labels), run_time=0.30)
        boundary = left + span * float(half.r_squared)
        self.play(Transform(predictable, filled_range(left, boundary, bar_y, bar_height, FORECAST)),
                  run_time=0.73)
        bar_labels = VGroup(
            label("50% predictable", (left + boundary) / 2, -0.70, 35, FORECAST, bold=True),
            label("50% remains", (boundary + right) / 2, -0.70, 35, RAW, bold=True),
        )
        self.show(bar_labels)
        self.mark("half-explained")

        self.at("sampling")
        self.play(FadeOut(baseline), FadeOut(whole), FadeOut(predictable), FadeOut(ticks),
                  FadeOut(bar_labels), run_time=0.36)
        axis = DifferenceAxis(-2.5, 2.5, (-2, -1, 0, 1, 2), -0.66, left=-2.58, right=2.98)
        axis_caption = label("Estimated effect relative to truth (unadjusted standard errors)", 0,
                             -1.36, 31, MUTED)
        lane_y = (1.45, 0.68, -0.08)
        estimator = VGroup(
            label("Spread across assignments", LEFT_EDGE, 2.07, 37, INK, align="left", bold=True),
            label("Variance / SE ratios", RIGHT_EDGE, 2.00, 29, MUTED, align="right"),
            line(axis.x(0), -0.60, axis.x(0), 1.72, TRUTH, 2.45, dashed=True),
            axis,
            axis_caption,
        )
        guide_labels = VGroup(*(
            label(f"{fmt(item.r_squared * 100, 0)}% explained", LEFT_EDGE, y, 33,
                  RAW if index == 0 else ADJUSTED, align="left", bold=True)
            for index, (item, y) in enumerate(zip((zero, quarter, half), lane_y))
        ))
        # Equal-sized quantile clouds express the width of an illustrative
        # distribution only. Rescale once so the unadjusted cloud has SD one.
        quantiles = [ndtri(index / 20) for index in range(1, 20)]
        quantile_sd = sqrt(sum(z**2 for z in quantiles) / len(quantiles))
        z_values = [z / quantile_sd for z in quantiles]

        def cloud(ratio, y, kind):
            # Alternating vertical lanes preserve coincident x locations.
            return VGroup(*(
                marker(kind, axis.x(z * ratio), y + (0.074 if index % 2 else -0.074), 0.038)
                for index, z in enumerate(z_values)
            ))

        dots = VGroup(*(
            cloud(item.se_ratio, y, "raw" if i == 0 else "adjusted")
            for i, (item, y) in enumerate(zip((zero, quarter, half), lane_y))
        ))
        ratios = VGroup(*(
            label(f"{fmt(item.variance_ratio, 2)}  /  {fmt(item.se_ratio, 3)}", 5.03, y, 34,
                  RAW if index == 0 else ADJUSTED)
            for index, (item, y) in enumerate(zip((zero, quarter, half), lane_y))
        ))
        self.show(estimator)
        self.at("sampling", 1)
        self.show(guide_labels[0], dots[0], ratios[0])
        for cue, index in ((2, 1), (3, 2)):
            self.at("sampling", cue)
            self.show(guide_labels[index])
            self.play(TransformFromCopy(dots[0], dots[index]), run_time=0.72)
            self.show(ratios[index])
        self.mark("estimator-sampling-spread-and-ratios")

        self.at("intervals")
        self.play(FadeOut(estimator), FadeOut(guide_labels), FadeOut(dots), FadeOut(ratios),
                  run_time=0.38)
        ci_axis = DifferenceAxis(-2.5, 2.5, (-2, -1, 0, 1, 2), -1.27, left=-3.54, right=4.91)
        ci_board = VGroup(
            label("Comparable 95% confidence intervals", LEFT_EDGE, 1.92, 41, INK, align="left", bold=True),
            label("Unadjusted", LEFT_EDGE, 0.84, 33, RAW, align="left", bold=True),
            label("Adjusted", LEFT_EDGE, -0.23, 33, ADJUSTED, align="left", bold=True),
            label("Effect relative to the common estimate (unadjusted standard errors)",
                  0, -1.94, 30, MUTED),
            line(ci_axis.x(0), -1.21, ci_axis.x(0), 1.43, TRUTH, 2.45, dashed=True),
            ci_axis,
        )
        raw = interval_line(ci_axis, (-1.96, 1.96), 0.84, RAW, "raw")
        adjusted = interval_line(ci_axis, (-1.96 * half.se_ratio, 1.96 * half.se_ratio),
                                 -0.23, ADJUSTED, "adjusted")
        self.show(ci_board)
        self.grow(*raw[:3])
        self.show(raw[3])
        self.at("intervals", 1)
        self.play(TransformFromCopy(raw, adjusted), run_time=0.80)
        self.at("intervals", 2)
        fraction = round(100 * (1 - half.se_ratio))
        reduction = label(f"About {fraction}% narrower", RIGHT_EDGE, -0.78, 32, ADJUSTED, align="right", bold=True)
        self.show(reduction)
        self.mark("same-center-shorter-interval")

        self.at("enrollment")
        self.play(FadeOut(ci_board), FadeOut(raw), FadeOut(adjusted), FadeOut(reduction), run_time=0.34)
        unadjusted_n = int(half.adjusted_n * half.size_ratio)
        count_axis = DifferenceAxis(
            0, unadjusted_n, (0, 500, 1000, 1500, 2000), -1.28,
            left=-3.43, right=5.94, caption="Participants",
        )
        counts = VGroup(
            label("Equal precision in this idealized example", LEFT_EDGE, 1.94, 42, INK, align="left", bold=True),
            label("Adjusted", LEFT_EDGE, 0.93, 34, ADJUSTED, align="left", bold=True),
            label("Unadjusted", LEFT_EDGE, -0.29, 34, RAW, align="left", bold=True),
            count_axis,
        )
        self.show(counts)
        for cue, n, y, color in (
            (0, half.adjusted_n, 0.93, ADJUSTED), (1, unadjusted_n, -0.29, RAW)
        ):
            if cue:
                self.at("enrollment", cue)
            stroke = line(count_axis.left, y, count_axis.x(n), y, color, 28)
            total = label(f"{n:,}", count_axis.x(n), y + 0.36, 34, color, align="right", bold=True)
            self.grow(stroke)
            self.show(total)
        self.mark("same-precision-equivalent-information")


class Rigor(NarratedScene):
    number = "11"

    def chapter(self):
        title = header("Rigor and safeguards", "Causal comparison  /  Valid estimation")
        self.add(title)
        self.at("paths")
        obs, obs_arrows = self.pathway(
            1.30, "Observational study",
            ("Nonrandom\ntreatment", "Assumptions about\nconfounding", "Causal comparison"),
            CONTROL,
        )
        rand, rand_arrows = self.pathway(
            -0.21, "Ideal randomized trial",
            ("Random\nassignment", "Causal comparison", "Prognostic\nadjustment"),
            TREATMENT,
        )
        self.show(*obs[:2])
        self.at("paths", 1)
        self.grow(*obs_arrows)
        self.show(*obs[2:])
        self.at("paths", 2)
        self.show(*rand[:2])
        self.grow(rand_arrows[0])
        self.show(rand[2])
        self.mark("two-identification-pathways")

        self.at("question")
        prompt = question("What work does the prediction model do here?")
        self.show(prompt)
        self.mark("rigor-question")

        self.at("fixed")
        self.play(FadeOut(obs), FadeOut(obs_arrows), FadeOut(rand[:3]), FadeOut(rand_arrows[0]),
                  FadeOut(prompt), run_time=0.35)
        emphasis, emphasis_arrows = self.pathway(
            1.20, "Ideal randomized trial",
            ("Random\nassignment", "Causal comparison", "Optional prognostic\nadjustment"),
            TREATMENT,
        )
        self.show(emphasis, emphasis_arrows)
        proof = mathrow(-0.29, ("Vᵦ", ADJUSTED), "=", ("U", RAW), "−", ("b Dₘ", FORECAST), size=63)
        proof_rule = label("Fixed score and multiplier across assignments", 0,
                           -1.12, 36, FORECAST)
        self.show(proof, proof_rule)
        self.mark("fixed-score-and-multiplier")

        self.at("fitted")
        self.play(FadeOut(proof), FadeOut(proof_rule), run_time=0.31)
        scope = VGroup(
            label("Score and multiplier fixed", -3.36, -0.19, 34, FORECAST, bold=True),
            label("Exact unbiasedness here", -3.36, -0.79, 33, INK),
            line(0, -1.22, 0, 0.12, BORDER, 2.1),
            label("Trial-fitted regression", 3.22, -0.19, 34, INK, bold=True),
            label("Requires its own justification", 3.22, -0.79, 33, INK),
        )
        self.show(scope)
        self.mark("exact-proof-versus-fitted-estimator")

        self.at("baseline")
        self.play(FadeOut(emphasis), FadeOut(emphasis_arrows), FadeOut(scope), run_time=0.35)
        timeline = VGroup(
            label("Trial timeline", LEFT_EDGE, 2.10, 36, INK, align="left", bold=True),
            line(-5.82, 1.27, 5.82, 1.27, MUTED, 2.2),
            line(-5.82, 1.27, -0.73, 1.27, FORECAST, 5.0),
            node("Baseline measurements", -3.43, 1.27, 4.45, color=FORECAST, height=0.61),
            node("Randomize", 0, 1.27, 2.15, color=TREATMENT, height=0.61),
            node("Post-assignment course", 3.54, 1.27, 3.89, color=MUTED, height=0.61),
        )
        self.show(timeline)
        row_groups = VGroup()
        for index, (beat, name, detail) in enumerate((
            ("baseline", "Use baseline inputs", "Determined before randomization"),
            ("prespec", "Prespecify the method", "Before comparing trial outcomes"),
            ("estimand", "Preserve the target", "Same effect of assignment"),
            ("uncertainty", "Estimate uncertainty", "Match the design and estimator"),
        )):
            if index:
                self.at(beat)
            y = 0.42 - 0.60 * index
            row = VGroup(
                line(-6.04, y + 0.28, 6.04, y + 0.28, BORDER),
                label(name, -5.94, y, 34, INK, align="left", bold=True),
                label(detail, -0.49, y, 33, MUTED, align="left"),
            )
            row_groups.add(row)
            self.show(row)
            self.mark(beat + "-safeguard")

        self.at("caution")
        self.play(FadeOut(timeline), FadeOut(row_groups), run_time=0.36)
        upper = label("What can limit the gain?", LEFT_EDGE, 1.91, 43, INK, align="left", bold=True)
        weak = label("Weak predictors and overfitting", LEFT_EDGE, 1.25, 37, FORECAST, align="left")
        small = label("Small samples and missing outcomes", LEFT_EDGE, 0.66, 37, MUTED, align="left")
        self.show(upper, weak)
        self.at("caution", 1)
        self.show(small)
        self.at("caution", 2)
        ending, paths = self.pathway(
            -0.95, "The comparison still comes from assignment",
            ("Random\nassignment", "Causal comparison", "Optional prognostic\nadjustment"),
            TREATMENT,
        )
        self.show(ending, paths)
        self.mark("design-remains-foundation")

    @staticmethod
    def pathway(y, tag, steps, color):
        xs = (-4.56, 0, 4.56)
        width = 3.55
        nodes = VGroup(
            label(tag, LEFT_EDGE, y + 0.71, 31, color, align="left", bold=True),
            *(
                node(name, x, y, width, color=color if index == 0 else INK, height=0.94)
                for index, (x, name) in enumerate(zip(xs, steps))
            ),
        )
        arrows = VGroup(*(
            arrow(left + width / 2 + 0.06, y, right - width / 2 - 0.06, y, MUTED, 3)
            for left, right in zip(xs, xs[1:])
        ))
        return nodes, arrows


class ValueOfPrecision(NarratedScene):
    number = "12"

    def chapter(self):
        case = mortality_intervals()
        title = header("What do we owe trial participants?", "Separate hypothetical trial  /  95% confidence intervals")
        self.add(title)
        axis = DifferenceAxis(
            -8, 8, (-8, -6, -4, -2, 0, 2, 4, 6, 8), -1.22, left=-4.25, right=6.17,
        )
        zero_x = axis.x(case.estimate)
        lo_x, hi_x = (axis.x(value) for value in case.thresholds)
        zone = filled_range(lo_x, hi_x, 0.04, 2.44, "#24313F", 0.77)
        zero = line(zero_x, -1.16, zero_x, 1.48, MUTED, 2.5, dashed=True)
        thresholds = VGroup(
            line(lo_x, -1.16, lo_x, 1.39, TRUTH, 2.5, dashed=True),
            line(hi_x, -1.16, hi_x, 1.39, TRUTH, 2.5, dashed=True),
            label(f"Important benefit\n≤ {fmt(case.thresholds[0], 0)} pp", lo_x - 0.57,
                  1.79, 31, TRUTH, bold=True),
            label(f"Important harm\n≥ {fmt(case.thresholds[1], 0, signed=True)} pp", hi_x + 0.45,
                  1.79, 31, TRUTH, bold=True),
        )
        caption = label("Mortality risk difference (treatment minus control, percentage points)",
                        0, -1.94, 31, MUTED)
        self.at("thresholds")
        self.show(axis, caption, zero)
        self.at("thresholds", 1)
        self.show(zone)
        self.bring_to_back(zone)
        self.show(thresholds)
        self.mark("hypothetical-important-effect-thresholds")

        self.at("question")
        prompt = question("What can two estimates centered at zero tell us?", y=0.1)
        self.show(prompt)
        self.mark("precision-question")

        rows = VGroup()
        for beat, name, limits, y, color, kind in (
            ("unadjusted", "Unadjusted", case.unadjusted, 0.77, RAW, "raw"),
            ("adjusted", "Adjusted", case.adjusted, -0.26, ADJUSTED, "adjusted"),
        ):
            self.at(beat)
            if beat == "unadjusted":
                self.play(FadeOut(prompt), run_time=0.28)
            tag = label(name, LEFT_EDGE, y, 34, color, align="left", bold=True)
            span = interval_line(axis, limits, y, color, kind, case.estimate)
            ends = VGroup(*(
                label(fmt(bound, places=0 if beat == "unadjusted" else 1, signed=True),
                      axis.x(bound), y + 0.32, 34, color, bold=True)
                for bound in limits
            ))
            self.show(tag)
            if beat == "unadjusted":
                self.grow(*span[:3])
                self.show(span[3])
                wide = span
            else:
                self.at(beat, 1)
                self.play(TransformFromCopy(wide, span), run_time=0.84)
            self.show(ends)
            rows.add(VGroup(tag, span, ends))
            self.mark(beat + "-null-centered-interval")

        self.at("meaning")
        outer = VGroup(
            line(axis.x(case.unadjusted[0]), 0.77, lo_x, 0.77, TRUTH, 7),
            line(hi_x, 0.77, axis.x(case.unadjusted[1]), 0.77, TRUTH, 7),
        )
        self.grow(*outer)
        self.at("meaning", 1)
        comparison = label("Both include zero", zero_x, 1.82, 31, INK, bold=True)
        self.show(comparison)
        self.mark("narrow-interval-excludes-important-effects")

        self.at("participants")
        self.mark("interpretation-before-closing")
        self.at("end")
        self.play(FadeOut(axis), FadeOut(caption), FadeOut(zero), FadeOut(zone),
                  FadeOut(thresholds), FadeOut(rows), FadeOut(outer), FadeOut(comparison), FadeOut(title[0]),
                  run_time=0.62)
        for cue, (words, color) in enumerate((
            ("Randomization protects the comparison.", INK),
            ("Prognostic adjustment can reduce uncertainty.", ADJUSTED),
            ("Both help us learn what the treatment does.", INK),
        )):
            if cue:
                self.at("end", cue)
            self.show(label(words, -5.78, 1.53 - cue * 0.95, 39, color, align="left", bold=True))
            self.mark(f"closing-statement-{cue + 1}")
