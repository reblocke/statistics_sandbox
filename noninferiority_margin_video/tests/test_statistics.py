"""Reference values from base R and the two exact hypothetical worlds."""

from dataclasses import replace
import math
import unittest

from noninferiority_margin.fixtures import (
    MINIMUM_RETENTION, NEW_VISITS, OBSERVED, PAIN_PANEL_MARGIN, PAIN_RESULT,
    PLANNING, PLANNING_SIZES, PRESPECIFIED_EXAMPLE_MARGIN, SMALLER_TOXICITY_GAIN,
    STANDARD_VISITS, TOXICITIES_PER_DEATH, WORLD_A, WORLD_B,
)
from noninferiority_margin.calculations import (
    ALPHA, Design, Interval, ObservedResult, break_even_loss, net_benefit,
)


class ObservedTests(unittest.TestCase):
    def test_distinct_trials_with_matched_estimates(self):
        self.assertIsNot(PAIN_RESULT, OBSERVED)
        for outcome, result in (("4-week knee pain", PAIN_RESULT), ("1-year mortality", OBSERVED)):
            with self.subTest(outcome=outcome):
                self.assertEqual(result.estimate, 2)
                self.assertEqual(result.interval, Interval(.5, 3.5))
                self.assertAlmostEqual(result.se, .765320185386981, places=14)
                self.assertAlmostEqual(result.p_against_zero(), .008967640459553, places=14)

    def test_shared_visit_advantage_and_equal_visits_counterfactual(self):
        self.assertEqual((STANDARD_VISITS, NEW_VISITS), (6, 2))
        for result, margin in ((PAIN_RESULT, PAIN_PANEL_MARGIN), (OBSERVED, PRESPECIFIED_EXAMPLE_MARGIN)):
            self.assertEqual(margin, 5)
            for standard_visits, expected_saved in ((STANDARD_VISITS, 4), (NEW_VISITS, 0)):
                with self.subTest(standard_visits=standard_visits, result=result):
                    self.assertEqual(standard_visits - NEW_VISITS, expected_saved)
                    self.assertTrue(result.meets_ni(margin))
                    self.assertLess(result.ni_p(margin), ALPHA)

    def test_tail_and_ni_agreement(self):
        for delta, p, met in (
            (3, .09566705117023047, False), (3.5, .025, False),
            (5, .00004428771916070208, True), (8, 2.25531809436315e-15, True),
        ):
            with self.subTest(delta=delta):
                self.assertTrue(math.isclose(OBSERVED.ni_p(delta), p, rel_tol=1e-12))
                self.assertEqual(OBSERVED.meets_ni(delta), met)
                if delta != 3.5:
                    self.assertEqual(met, OBSERVED.ni_p(delta) < ALPHA)

    def test_equal_and_rounded_boundaries(self):
        for delta, met in ((3.5 - 1e-9, False), (3.5, False), (3.5 + 1e-9, True)):
            self.assertEqual(f"{delta:.1f}", "3.5")
            for result in (PAIN_RESULT, OBSERVED):
                self.assertEqual(result.meets_ni(delta), met)
        boundary_result = ObservedResult(.1, .9)
        self.assertFalse(boundary_result.meets_ni(boundary_result.interval.upper - 2e-16))

    def test_truth_sets_and_reversal(self):
        ci = OBSERVED.interval
        self.assertTrue(ci.above(0))
        self.assertTrue(ci.below(5))
        self.assertFalse(ci.below(3))
        self.assertFalse(ci.above(1))
        self.assertFalse(ci.above(.5))
        reverse = replace(OBSERVED, estimate=-OBSERVED.estimate)
        self.assertEqual(reverse.interval, Interval(-ci.upper, -ci.lower))
        self.assertEqual(reverse.p_against_zero(), OBSERVED.p_against_zero())
        self.assertTrue(reverse.interval.below(0))

    def test_invalid_intervals_and_estimates(self):
        for se in (0, -1, math.inf, math.nan):
            with self.assertRaises(ValueError):
                ObservedResult(2, se)
        with self.assertRaises(ValueError):
            ObservedResult(math.nan, 1)
        with self.assertRaises(ValueError):
            Interval(4, 3)
        with self.assertRaises(ValueError):
            OBSERVED.ni_p(math.inf)


class ExactWorldTests(unittest.TestCase):
    def test_isolate_untreated_outcome(self):
        self.assertEqual(replace(WORLD_A, untreated=WORLD_B.untreated), WORLD_B)
        for result, history, retained, fraction, permitted, passes in (
            (WORLD_A, 10, 8, 4/5, 5, True),
            (WORLD_B, 3, 1, 1/3, 1.5, False),
        ):
            self.assertAlmostEqual(result.switching_loss, 2)
            self.assertAlmostEqual(result.toxicities_avoided, 15)
            self.assertAlmostEqual(result.historical_benefit, history)
            self.assertAlmostEqual(result.retained_benefit, retained)
            self.assertAlmostEqual(result.fraction_retained(), fraction)
            self.assertAlmostEqual(result.permitted_loss(MINIMUM_RETENTION), permitted)
            self.assertEqual(result.meets_point_rule(MINIMUM_RETENTION), passes)
        self.assertAlmostEqual(replace(WORLD_B, standard=.12, new=.10).switching_loss, -2)

    def test_invalid_historical_benefit_and_probability(self):
        for untreated in (.10, .09):
            world = replace(WORLD_A, untreated=untreated)
            with self.assertRaises(ValueError):
                world.fraction_retained()
            with self.assertRaises(ValueError):
                world.permitted_loss(.50)
        for probability in (-.08, 1.1, math.nan):
            with self.assertRaises(ValueError):
                replace(WORLD_A, new=probability)
            with self.assertRaises(ValueError):
                WORLD_A.permitted_loss(probability)

    def test_known_utility_gain_and_interval_order(self):
        gain = break_even_loss(WORLD_A.toxicities_avoided, TOXICITIES_PER_DEATH)
        self.assertAlmostEqual(gain, 3)
        self.assertEqual(break_even_loss(SMALLER_TOXICITY_GAIN, TOXICITIES_PER_DEATH), 1)
        value, interval = net_benefit(OBSERVED, gain)
        self.assertAlmostEqual(value, 1)
        self.assertAlmostEqual(interval.lower, -.5)
        self.assertAlmostEqual(interval.upper, 2.5)
        self.assertLess(interval.lower, 0)
        self.assertGreater(interval.upper, 0)
        with self.assertRaises(ValueError):
            break_even_loss(15, 0)
        with self.assertRaises(ValueError):
            net_benefit(OBSERVED, math.nan)


class DesignTests(unittest.TestCase):
    def test_projection_and_independence(self):
        self.assertAlmostEqual(PLANNING.variance, .18)
        self.assertAlmostEqual(PLANNING.se(1000), 1.341640786499874)
        self.assertNotEqual(OBSERVED.se, PLANNING.se(1000))
        oracles = (
            (5.259135243459, 8.697898944134),
            (3.718770193827, 6.150343325473),
            (2.629567621730, 4.348949472067),
            (1.859385096914, 3.075171662736),
            (1.314783810865, 2.174474736034),
        )
        widths = []
        for n, (width, margin) in zip(PLANNING_SIZES, oracles, strict=True):
            widths.append(PLANNING.half_width(n))
            self.assertAlmostEqual(widths[-1], width, places=11)
            computed = PLANNING.margin_for_power(n, 0)
            self.assertAlmostEqual(computed, margin, places=11)
            self.assertAlmostEqual(PLANNING.power(n, computed, 0), .9, places=13)
            self.assertAlmostEqual(PLANNING.power(n, PLANNING.margin_for_power(n, 2), 2), .9)
        self.assertTrue(all(a > b for a, b in zip(widths, widths[1:])))
        self.assertEqual(PLANNING.half_width(1000) / 2, PLANNING.half_width(4000))
        self.assertEqual(PLANNING.margin_for_power(1000, 0) / 2, PLANNING.margin_for_power(4000, 0))

    def test_inverse_sizes_and_cutoff(self):
        for delta, d, n in ((5, 0, 757), (2.5, 0, 3027), (5, 2, 2102),
                            (3, 0, 2102), (3, 2, 18914)):
            self.assertEqual(PLANNING.n_for_power(delta, d), n)
            self.assertLess(PLANNING.power(n - 1, delta, d), .90)
            self.assertGreaterEqual(PLANNING.power(n, delta, d), .90)
        self.assertEqual(PLANNING.n_for_precision(2.5), 1107)
        self.assertLessEqual(PLANNING.half_width(1107), 2.5)
        self.assertGreater(PLANNING.half_width(1106), 2.5)
        self.assertAlmostEqual(
            PLANNING.estimate_cutoff(1000, PLANNING.margin_for_power(1000, 0)),
            1.719381850337402,
        )

    def test_integer_precision_boundaries(self):
        for n in (1, *PLANNING_SIZES):
            width = PLANNING.half_width(n)
            for target, expected in ((math.nextafter(width, -math.inf), n + 1), (width, n),
                                     (math.nextafter(width, math.inf), n)):
                with self.subTest(n=n, target=target):
                    actual = PLANNING.n_for_precision(target)
                    self.assertIs(type(actual), int)
                    self.assertEqual(actual, expected)
                    self.assertLessEqual(PLANNING.half_width(actual), target)
                    if actual > 1:
                        self.assertGreater(PLANNING.half_width(actual - 1), target)
        self.assertEqual(PLANNING.n_for_precision(1e200), 1)

    def test_integer_power_boundaries(self):
        for n in (1, *PLANNING_SIZES):
            for loss, power in ((0, .9), (2, .9), (-.75, .8)):
                margin = PLANNING.margin_for_power(n, loss, power)
                for target, expected in ((math.nextafter(margin, -math.inf), n + 1), (margin, n),
                                         (math.nextafter(margin, math.inf), n)):
                    with self.subTest(n=n, loss=loss, power=power, margin=target):
                        actual = PLANNING.n_for_power(target, loss, power)
                        self.assertIs(type(actual), int)
                        self.assertEqual(actual, expected)
                        self.assertLessEqual(PLANNING.margin_for_power(actual, loss, power), target)
                        if actual > 1:
                            self.assertGreater(PLANNING.margin_for_power(actual - 1, loss, power), target)
        self.assertEqual(PLANNING.n_for_power(1e200, 0), 1)

    def test_power_sensitivity_and_edge(self):
        self.assertAlmostEqual(PLANNING.power(1000, 5, 0), .9613704740240, places=12)
        self.assertAlmostEqual(PLANNING.power(1000, 5, 2), .6087659030489, places=12)
        self.assertAlmostEqual(PLANNING.power(1000, 5, 5), .025)
        self.assertLess(PLANNING.power(1000, 5, 6), .025)
        for d in (5, 6):
            with self.assertRaises(ValueError):
                PLANNING.n_for_power(5, d)

    def test_normalized_density(self):
        dx = .01
        for n in (250, 1000, 4000):
            area = sum(PLANNING.density((i + .5) * dx, n, 0) * dx for i in range(-1200, 1200))
            self.assertAlmostEqual(area, 1, places=4)

    def test_invalid_design_inputs(self):
        for n in (0, -2, 1000.5, math.inf, True):
            with self.assertRaises(ValueError):
                PLANNING.se(n)
        for value in (0, -1, math.nan, math.inf):
            with self.assertRaises(ValueError):
                PLANNING.n_for_precision(value)
        for probability in (-.1, 1.01, math.nan):
            with self.assertRaises(ValueError):
                Design(probability, .1)
            with self.assertRaises(ValueError):
                PLANNING.margin_for_power(1000, 0, probability)


if __name__ == "__main__":
    unittest.main()
