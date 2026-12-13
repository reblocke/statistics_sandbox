"""Independent arithmetic oracles for the rendered synthetic quantities."""

from collections import Counter
from dataclasses import replace
from fractions import Fraction as F
from math import comb, sqrt
import unittest

from covariate_adjustment.statistics import (
    arbitrary_scores,
    average_effect,
    covariance,
    efficiency_examples,
    enumerate_assignments,
    evaluate,
    mean,
    mortality_example,
    hemoglobin_intervals,
    oracle_coefficient,
    pair_allocations,
    repeated_example,
    stability_vignette,
    trial,
    variance,
    variance_after_adjustment,
)


class TrialCases(unittest.TestCase):
    def setUp(self):
        self.patients = trial()
        self.rows = enumerate_assignments(self.patients)

    def test_every_assignment_and_signed_contrast_matches_master(self):
        # Exact decimal arithmetic from the ticket, independent of both fixtures.
        expected = {
            "AB": ("-1", "-0.1", "0.9"),
            "AC": ("-0.5", "0.8", "1.3"),
            "AD": ("0", "1", "1"),
            "BC": ("0", "1", "1"),
            "BD": ("0.5", "1.2", "0.7"),
            "CD": ("1", "2.1", "1.1"),
        }
        self.assertEqual(tuple("".join(row.treated) for row in self.rows), tuple(expected))
        self.assertEqual(F(1, len(self.rows)), F(1, 6))
        for row in self.rows:
            with self.subTest(treated=row.treated):
                self.assertEqual((row.d, row.u, row.v), tuple(map(F, expected["".join(row.treated)])))
                self.assertEqual(len(row.treated), 2)
                self.assertEqual(len(row.control), 2)
                self.assertEqual(set(row.treated + row.control), set("ABCD"))

    def test_forecast_and_observed_means_and_correction(self):
        row = evaluate(self.patients, "AB")
        self.assertEqual(
            row.observed, dict(zip("ABCD", map(F, ("8.1", "8.3", "8.2", "8.4"))))
        )
        self.assertEqual(row.score_means, (F("7.25"), F("8.25")))
        self.assertEqual(row.outcome_means, (F("8.20"), F("8.30")))
        self.assertEqual(row.residual_means, (F("0.95"), F("0.05")))
        self.assertEqual(row.v, row.u - row.d)
        for row in self.rows:
            for patient in self.patients:
                expected = patient.y1 if patient.id in row.treated else patient.y0
                self.assertEqual(row.observed[patient.id], expected)

    def test_balanced_complements_and_arbitrary_numbers(self):
        arbitrary_rows = enumerate_assignments(self.patients, scores=arbitrary_scores())
        for rows, expected in (
            (self.rows, ((-1, 1), (F("-0.5"), F("0.5")), (0, 0))),
            (arbitrary_rows, ((-3, 3), (6, -6), (-1, 1))),
        ):
            pairs = pair_allocations(rows)
            self.assertEqual(tuple(("".join(a.treated), "".join(b.treated)) for a, b in pairs),
                             (("AB", "CD"), ("AC", "BD"), ("AD", "BC")))
            self.assertEqual(tuple((a.d, b.d) for a, b in pairs), expected)
            for original, complement in pairs:
                self.assertEqual(original.treated, complement.control)
                self.assertEqual(original.control, complement.treated)
                self.assertEqual(original.d + complement.d, 0)
            self.assertEqual(mean(row.d for row in rows), 0)

    def test_variance_population_sd_and_individual_errors(self):
        truth = average_effect(self.patients)
        self.assertEqual(truth, 1)
        self.assertEqual(mean(row.u for row in self.rows), truth)
        self.assertEqual(mean(row.v for row in self.rows), truth)
        var_u = variance(row.u for row in self.rows)
        var_v = variance(row.v for row in self.rows)
        # Sum of squared deviations is 2.5 raw and 0.2 adjusted, divided by 6.
        self.assertEqual(var_u, F(5, 12))
        self.assertEqual(var_v, F(1, 30))
        self.assertAlmostEqual(float(var_u) ** 0.5, 0.6454972244, places=9)
        self.assertAlmostEqual(float(var_v) ** 0.5, 0.1825741858, places=9)
        self.assertEqual(1 - var_v / var_u, F("0.92"))
        worse, equal = {}, []
        for row in self.rows:
            raw_error, adjusted_error = abs(row.u - truth), abs(row.v - truth)
            if adjusted_error > raw_error:
                worse["".join(row.treated)] = (raw_error, adjusted_error)
            if adjusted_error == raw_error:
                equal.append("".join(row.treated))
        self.assertEqual(worse, {"AC": (F("0.2"), F("0.3")), "BD": (F("0.2"), F("0.3"))})
        self.assertEqual(equal, ["AD", "BC"])

    def test_tripling_the_correction_across_the_same_six_assignments(self):
        # Compute each expected value from the raw and forecast contrasts in the
        # ticket. The six equally likely squared errors sum to 10.6 (g/dL)².
        expected = [F(value) for value in ("2.9", "2.3", "1", "1", "-0.3", "-0.9")]
        rows = enumerate_assignments(self.patients, b=3)
        self.assertEqual([row.treated for row in rows], [row.treated for row in self.rows])
        self.assertEqual([row.v for row in rows], expected)
        self.assertEqual(mean(row.v for row in rows), 1)
        self.assertEqual(variance(row.v for row in rows), F(53, 30))
        self.assertAlmostEqual(float(F(53, 30)) ** 0.5, 1.3291601358, places=8)

    def test_heterogeneous_effects_and_unequal_fixed_arms(self):
        effects = (-1, 0, 2, 4)
        patients = tuple(
            replace(patient, y1=patient.y0 + effect)
            for patient, effect in zip(self.patients, effects, strict=True)
        )
        expected_truth = F(5, 4)
        scores = dict(zip("ABCD", (12, -1, 9, 13)))
        self.assertEqual(average_effect(patients), expected_truth)
        for n_treated in (1, 2, 3):
            for b in (0, F(-7, 3), 15):
                with self.subTest(n_treated=n_treated, b=b):
                    rows = enumerate_assignments(patients, n_treated, scores, b)
                    self.assertEqual(len(rows), comb(4, n_treated))
                    self.assertEqual(mean(row.d for row in rows), 0)
                    self.assertEqual(mean(row.u for row in rows), expected_truth)
                    self.assertEqual(mean(row.v for row in rows), expected_truth)
                    self.assertTrue(all(row.v == row.u - b * row.d for row in rows))
                    if n_treated != 2:
                        with self.assertRaisesRegex(ValueError, "balanced"):
                            pair_allocations(rows)

    def test_zero_negative_large_and_permuted_corrections(self):
        var_u = variance(row.u for row in self.rows)
        reversed_scores = dict(zip("ABCD", (F("8.5"), F("8.0"), F("7.5"), F("7.0"))))
        zero = enumerate_assignments(self.patients, b=0)
        self.assertTrue(all(row.u == row.v for row in zero))
        for options in ({"b": -1}, {"b": 4}, {"scores": reversed_scores}):
            rows = enumerate_assignments(self.patients, **options)
            self.assertEqual(mean(row.v for row in rows), 1)
            self.assertGreater(variance(row.v for row in rows), var_u)

    def test_reject_invalid_patient_partitions(self):
        for bad_arm in ("AA", "A?", "", "ABCD"):
            with self.subTest(treated=bad_arm):
                with self.assertRaises(ValueError):
                    evaluate(self.patients, bad_arm)
        with self.assertRaisesRegex(ValueError, "scores"):
            evaluate(self.patients, "AB", {"A": 7})
        with self.assertRaisesRegex(ValueError, "nonconstant"):
            oracle_coefficient((0, 1), (1, 1))


class SupportingCases(unittest.TestCase):
    def test_stability_vignette_residuals_and_reduced_span(self):
        rows = stability_vignette()
        self.assertEqual([row.followup for row in rows], list(map(F, ("7.05", "7.55", "7.95", "8.45"))))
        self.assertEqual([row.residual for row in rows], list(map(F, ("0.05", "0.05", "-0.05", "-0.05"))))
        self.assertEqual(max(row.followup for row in rows) - min(row.followup for row in rows), F("1.40"))
        self.assertEqual(max(row.residual for row in rows) - min(row.residual for row in rows), F("0.10"))

    def test_exact_covariance_and_variance_identity(self):
        example = repeated_example()
        pred, chart = example.predictive, example.independent
        self.assertEqual(len(pred.rows), 252)  # 10 choose 5
        self.assertEqual(len(set(row.treated for row in pred.rows)), 252)
        self.assertEqual(pred.errors, chart.errors)
        self.assertEqual(mean(pred.errors), 0)

        # Independently use Cov(D_x,D_y) = (1/5+1/5) S_xy, with
        # S_xy computed in the full ten-person cohort on the n-1 denominator.
        baseline_cents = [700, 724, 832, 912, 1045] * 2
        untreated_cents = [669, 745, 878, 873, 1073] * 2

        def balanced_covariance(xs, ys):
            summed = sum(x * y for x, y in zip(xs, ys, strict=True))
            centered = F(summed) - F(sum(xs) * sum(ys), 10)
            return centered / 9 * F(2, 5) / 10_000

        self.assertEqual(variance(pred.errors), balanced_covariance(untreated_cents, untreated_cents))
        self.assertEqual(variance(pred.imbalances), balanced_covariance(baseline_cents, baseline_cents))
        self.assertEqual(covariance(pred.imbalances, pred.errors),
                         balanced_covariance(baseline_cents, untreated_cents))

        # The two chart groups have the same distribution of potential outcomes.
        chart_numbers = set(chart.scores.values())
        self.assertEqual(len(chart_numbers), 2)
        outcomes_by_chart = [
            Counter((p.y0, p.y1) for p in example.patients if chart.scores[p.id] == number)
            for number in chart_numbers
        ]
        self.assertEqual(outcomes_by_chart[0], outcomes_by_chart[1])
        self.assertEqual(covariance(chart.imbalances, chart.errors), 0)

        b_star = oracle_coefficient(pred.errors, pred.imbalances)
        for series in (pred, chart):
            self.assertEqual(mean(series.imbalances), 0)
            self.assertAlmostEqual(float(variance(x for x, _ in series.points)), 1, places=12)
            for b in (0, b_star, 3 * b_star):
                with self.subTest(series=len(set(series.imbalances)), b=b):
                    corrected = tuple(y - b * x for x, y in zip(series.imbalances, series.errors, strict=True))
                    direct_variance = variance(corrected)
                    self.assertEqual(mean(corrected), 0)
                    self.assertEqual(direct_variance,
                                     variance_after_adjustment(series.errors, series.imbalances, b))
                    self.assertAlmostEqual(float(direct_variance), series.variance_at(float(b) * series.imbalance_sd))
        self.assertLess(pred.variance_at(pred.oracle_b), pred.variance_at(0))
        self.assertGreater(pred.variance_at(3 * pred.oracle_b), pred.variance_at(0))
        self.assertGreater(chart.variance_at(pred.oracle_b), chart.variance_at(0))

    def test_mortality_percentage_points_and_negative_residual(self):
        example = mortality_example()
        self.assertEqual(example.illustrative_forecasts, (
            ("Single-organ failure", F(1, 10)), ("Frailty and multiorgan failure", F(7, 10)),
        ))
        self.assertEqual(tuple(100 * p for p in example.predicted), (35, 30))
        self.assertEqual(tuple(100 * p for p in example.observed), (29, 30))
        for proportion in example.predicted + example.observed:
            self.assertTrue(0 <= proportion <= 1)
        self.assertEqual((100 * example.d, 100 * example.u, 100 * example.v), (5, -1, -6))
        self.assertLess(example.observed[0] - example.predicted[0], 0)

    def test_relative_variance_standard_error_and_sample_size(self):
        cases = efficiency_examples()
        self.assertEqual([row.r_squared for row in cases], [0, F(1, 4), F(1, 2), F(3, 4)])
        expected = ((1, 1.0), (F(3, 4), 0.8660254038),
                    (F(1, 2), 0.7071067812), (F(1, 4), 0.5))
        for row, (var_ratio, se_ratio) in zip(cases, expected, strict=True):
            self.assertEqual(row.variance_ratio, var_ratio)
            self.assertAlmostEqual(row.se_ratio, se_ratio, places=9)
            self.assertEqual(row.adjusted_n, 1000)
        half, three_quarters = cases[2:]
        for row, matched in ((half, 2000), (three_quarters, 4000)):
            self.assertEqual(row.adjusted_n * row.size_ratio, matched)
            self.assertAlmostEqual(row.unadjusted_se_at(matched), row.se_ratio)

        # Each arm supplies a mean with variance sigma squared / (N/2).
        # The variance of their difference is the sum of those two variances.
        sigma2 = F(9, 4)
        ref_se = sqrt(2 * sigma2 / 500)
        for n in (1000, 1250, 1500, 1750, 2000, 4000):
            expected = sqrt(2 * sigma2 / (n // 2)) / ref_se
            self.assertAlmostEqual(half.unadjusted_se_at(n), expected)

    def test_hemoglobin_intervals_and_prespecified_rise(self):
        case = hemoglobin_intervals()
        self.assertEqual(case.strategies, ("liberal", "restrictive"))
        self.assertEqual((case.outcome, case.followup_hours, case.units), ("mean hemoglobin", 24, "g/dL"))
        self.assertEqual((case.sides, case.confidence_level), (2, F("0.95")))
        self.assertEqual((case.estimate, case.prespecified_rise), (0, 1))
        self.assertEqual(case.unadjusted, (F("-1.20"), F("+1.20")))
        self.assertEqual(case.adjusted, (F("-0.85"), F("+0.85")))
        for low, high in (case.unadjusted, case.adjusted):
            self.assertEqual((low + high) / 2, case.estimate)
            for smaller_effect in (F("-0.50"), 0, F("+0.50")):
                self.assertTrue(low <= smaller_effect <= high)
        self.assertTrue(case.unadjusted[0] <= case.prespecified_rise <= case.unadjusted[1])
        self.assertLess(case.adjusted[1], case.prespecified_rise)


if __name__ == "__main__":
    unittest.main()
