"""Independently calculated oracles for the chapter fixtures and the plotted scales."""

import math
import unittest

from trial_heterogeneity.model import (
    ALPHA, AXES, COLLECTIONS, FIXTURE, SAMPLING, SAMPLING_SE, TRIALS, Z, Estimate,
    chi_square_density, chi_square_tail, common_effect_replications, constructed_worlds, density_histogram,
    estimator_draws, fit_common_effect, pair_probabilities, rejection_probabilities,
    standardized_distance, vote_counts,
)


class WaldExamples(unittest.TestCase):
    def test_individual_effects_and_rounding(self):
        expectations = {
            "A": (-5., 2., (-8.92, -1.08), .012419, True),
            "B": (-5., 3., (-10.88, .88), .095581, False),
            "C": (-4.5, 2.5, (-9.40, .40), .071861, False),
            "D": (4.5, 2.5, (-.40, 9.40), .071861, False),
        }
        for name, (x, se, interval, p, reject) in expectations.items():
            with self.subTest(trial=name):
                est = TRIALS[name]
                self.assertEqual((est.value, est.se), (x, se))
                self.assertEqual(tuple(round(v, 2) for v in est.interval), interval)
                self.assertAlmostEqual(est.p, p, places=6)
                self.assertEqual(est.rejects, reject)
                low, high = est.interval
                self.assertEqual(not low <= 0 <= high, reject)
                self.assertEqual(est.p, Estimate(-x, se).p)
                self.assertTrue(0 <= est.p <= 1)

    def test_independent_differences_and_orientation(self):
        for comparison in ("BA", "DC"):
            a, b = (TRIALS[t] for t in comparison)
            est = a.minus(b)
            rev = b.minus(a)
            self.assertEqual(rev.value, -est.value)
            self.assertEqual(rev.se, est.se)
            self.assertEqual(rev.p, est.p)
            self.assertEqual(est.interval, (-rev.interval[1], -rev.interval[0]))
        ab = TRIALS["B"].minus(TRIALS["A"])
        cd = TRIALS["D"].minus(TRIALS["C"])
        self.assertEqual(ab.value, 0)
        self.assertEqual(ab.p, 1)
        self.assertAlmostEqual(ab.variance, 13)
        self.assertEqual(tuple(round(v, 2) for v in ab.interval), (-7.07, 7.07))
        self.assertEqual(cd.value, 9)
        self.assertAlmostEqual(cd.variance, 12.5)
        self.assertAlmostEqual(cd.p, .01090949836)
        self.assertEqual(tuple(round(v, 2) for v in cd.interval), (2.07, 15.93))
        self.assertGreater(TRIALS["C"].interval[1], TRIALS["D"].interval[0])
        self.assertGreater(cd.interval[0], 0)

    def test_threshold_is_unrounded_and_strict(self):
        values = FIXTURE["threshold"]
        self.assertEqual((values["before"], values["after"]), (2.54, 2.56))
        left, right = (Estimate(-5, values[pos]) for pos in ("before", "after"))
        self.assertAlmostEqual(left.p, .049010083568)
        self.assertAlmostEqual(right.p, .050804785292)
        self.assertAlmostEqual(left.interval[1], -.021691479268)
        self.assertAlmostEqual(right.interval[1], .017507800423)
        self.assertTrue(left.rejects)
        self.assertFalse(right.rejects)
        at = 5/Z
        self.assertAlmostEqual(at, 2.5510672846)
        self.assertAlmostEqual(Estimate(-5, at).p, ALPHA)
        self.assertTrue(Estimate(-5, math.nextafter(at, 0)).rejects)
        self.assertFalse(Estimate(-5, at).rejects)
        self.assertFalse(Estimate(5, math.nextafter(at, math.inf)).rejects)
        for value in (-2000., 2000.):
            self.assertEqual(Estimate(value, 1).p, 0)
        for se in (0, -1, math.nan, math.inf):
            with self.assertRaises(ValueError):
                Estimate(-5, se)

    def test_axis_ranges_keep_all_intervals_in_view(self):
        def inside(key, estimates):
            minimum, maximum = AXES[key]
            for trial in estimates:
                lo, hi = trial.interval
                self.assertLess(minimum, lo)
                self.assertLess(hi, maximum)
        inside("mortality", [*TRIALS.values(), *COLLECTIONS["A"], *COLLECTIONS["B"],
                             Estimate(-5, FIXTURE["threshold"]["after"])])
        inside("contrast", [TRIALS["B"].minus(TRIALS["A"]), TRIALS["D"].minus(TRIALS["C"])])
        for world in constructed_worlds():
            inside("mortality", [est for _, est in world])


class RepeatedTrials(unittest.TestCase):
    def test_normal_model_and_independent_pair(self):
        self.assertAlmostEqual(SAMPLING_SE, 1.7847038768)
        left, right = rejection_probabilities(SAMPLING["truth"], SAMPLING_SE)
        self.assertGreater(right, 0)
        self.assertAlmostEqual(left, .8)
        self.assertAlmostEqual(left + right, .800000960562)
        self.assertEqual(rejection_probabilities(5, SAMPLING_SE), (right, left))
        rr, rn, nr, nn = pair_probabilities(SAMPLING["power"])
        self.assertEqual(tuple(round(x, 2) for x in (rr, rn, nr, nn)), (.64, .16, .16, .04))
        self.assertAlmostEqual(rr+rn+nr+nn, 1)
        self.assertAlmostEqual(rn+nr, .32)
        self.assertAlmostEqual(rn/(rr+rn), .20)
        self.assertNotAlmostEqual(rn+nr, rn/(rr+rn))

    def test_seed_unselected_sequence_and_density(self):
        self.assertEqual((SAMPLING["seed"], SAMPLING["count"], SAMPLING["shown"]), (20261211, 500, 16))
        data = estimator_draws()
        self.assertEqual(len(data), 500)
        self.assertEqual(data, estimator_draws())
        self.assertEqual(tuple(round(val, 6) for val in data[:5]),
                         (-5.830296, -4.913272, -5.467413, -3.252897, -7.808892))
        self.assertEqual(round(data[15], 6), -2.968569)
        edges, densities = density_histogram(data, *AXES["mortality"], SAMPLING["bin_width"])
        self.assertEqual((edges[0], edges[-1]), AXES["mortality"])
        self.assertEqual(len(densities), len(edges)-1)
        self.assertAlmostEqual(sum(y*(hi-lo) for lo, hi, y in zip(edges[:-1], edges[1:], densities)), 1)
        self.assertEqual(sum(round(height*500) for height in densities), 500)
        self.assertTrue(all(AXES["mortality"][0] < v < AXES["mortality"][1] for v in data))
        with self.assertRaises(ValueError):
            density_histogram([10.1], *AXES["mortality"], 1)

    def test_fourth_trial_crosses_into_the_central_region(self):
        cutoff = Z * SAMPLING_SE
        self.assertAlmostEqual(cutoff, 3.49795532, places=7)
        draws = estimator_draws()
        self.assertTrue(all(value < -cutoff for value in draws[:3]))
        self.assertTrue(-cutoff < draws[3] < cutoff)
        for value in (*draws[:16], cutoff + .01, -cutoff - .01):
            self.assertEqual(Estimate(value, SAMPLING_SE).rejects, abs(value) > cutoff)
        first = Estimate(draws[0], SAMPLING_SE)
        self.assertEqual(tuple(round(x, 2) for x in first.interval), (-9.33, -2.33))
        self.assertAlmostEqual((first.interval[1]-first.interval[0]) / (2*Z), SAMPLING_SE)


class CommonEffectExamples(unittest.TestCase):
    def test_repeated_collections_refit_every_common_mean(self):
        draws = common_effect_replications()
        self.assertEqual(FIXTURE["collection_simulation"]["seed"], 20261212)
        self.assertEqual(len(draws), 2000)
        self.assertEqual(draws, common_effect_replications())
        qs = []
        means = []
        for trials in draws:
            self.assertEqual(len(trials), 5)
            self.assertTrue(all(trial.se == 2.5 for trial in trials))
            fit = fit_common_effect(trials)
            mean = math.fsum(trial.value for trial in trials) / len(trials)
            self.assertAlmostEqual(fit.estimate.value, mean)
            self.assertAlmostEqual(fit.q, sum((trial.value-mean)**2 for trial in trials) / 2.5**2)
            self.assertEqual(fit.df, 4)
            means.append(mean)
            qs.append(fit.q)
        self.assertEqual([round(v, 6) for v in means[:2]], [-3.629973, -7.249575])
        self.assertEqual([round(v, 6) for v in qs[:2]], [4.393414, 3.049319])
        edges, heights = density_histogram(qs, *AXES["q"], FIXTURE["collection_simulation"]["bin_width"])
        self.assertAlmostEqual(sum(h*(b-a) for h, a, b in zip(heights, edges, edges[1:])), 1)
        self.assertAlmostEqual(sum(qs)/len(qs), 3.9589591498)

    def test_forest_motion_holds_votes_fit_and_precision_constant(self):
        a, b = COLLECTIONS["A"], COLLECTIONS["B"]
        for fraction in (0, .25, .50, .60, .75, 1):
            trials = [Estimate(left.value + fraction * (right.value-left.value), left.se)
                      for left, right in zip(a, b)]
            fit = fit_common_effect(trials)
            self.assertEqual(vote_counts(trials), (3, 2, 0))
            self.assertAlmostEqual(fit.estimate.value, -5)
            self.assertAlmostEqual(fit.estimate.se, 2.5/math.sqrt(5))
            if fraction == .60:
                self.assertEqual(trials[0].value, -11)
                half_width = (trials[0].interval[1] - trials[0].interval[0]) / 2
                self.assertAlmostEqual(half_width/Z, 2.5)
                self.assertAlmostEqual(abs(trials[0].value - fit.estimate.value) / (half_width/Z), 2.4)

    def test_same_votes_mean_and_precision(self):
        cases = {
            "A": ((-8, -6, -5, -4, -2), (1.44, .16, 0, .16, 1.44), 3.2, .5249309468),
            "B": ((-13, -9, -5, -1, 3), (10.24, 2.56, 0, 2.56, 10.24), 25.6, .0000380986615),
        }
        for name, (positions, terms, q, tail) in cases.items():
            with self.subTest(collection=name):
                trials = COLLECTIONS[name]
                self.assertEqual(tuple(t.value for t in trials), positions)
                self.assertEqual(tuple(t.se for t in trials), (2.5,) * 5)
                self.assertEqual(vote_counts(trials), (3, 2, 0))
                fit = fit_common_effect(trials)
                self.assertAlmostEqual(fit.estimate.value, -5)
                self.assertAlmostEqual(fit.estimate.se, 1.11803398875)
                self.assertEqual(fit.df, 4)
                self.assertEqual(tuple(round(v, 2) for v in fit.terms), terms)
                self.assertAlmostEqual(fit.q, q)
                self.assertAlmostEqual(fit.tail, tail, places=10)
                self.assertAlmostEqual(fit.tail, math.exp(-q/2)*(1+q/2))
                self.assertTrue(AXES["q"][0] < fit.q < AXES["q"][1])

    def test_unequal_standard_errors(self):
        demo = FIXTURE["unequal_se"]
        terms = [standardized_distance(demo["departure"], 0, se) ** 2
                 for se in demo["standard_errors"]]
        self.assertEqual(terms, [16, 1])
        # This is a separately constructed fitted example. Inverse variances total 1.5.
        fit = fit_common_effect([Estimate(0, 1), Estimate(4, 2), Estimate(8, 2)])
        self.assertEqual(fit.estimate.value, 2)
        self.assertAlmostEqual(fit.estimate.se ** 2, 2/3)
        self.assertEqual(fit.terms, (4, 1, 9))
        self.assertEqual(fit.q, 14)
        self.assertAlmostEqual(fit.tail, math.exp(-7))
        self.assertAlmostEqual(chi_square_tail(3.841458820694124, 1), .05)
        self.assertAlmostEqual(chi_square_tail(7.814727903251179, 3), .05)

    def test_reference_density_and_expectation(self):
        step = .005
        midpoint = [step*(i+.5) for i in range(12_000)]
        density = [chi_square_density(x, 4) for x in midpoint]
        self.assertAlmostEqual(sum(density)*step, 1, places=6)
        self.assertAlmostEqual(sum(x*y for x, y in zip(midpoint, density))*step, 4, places=8)

    def test_latent_diamonds_move_by_the_same_amount_as_observations(self):
        a, b = constructed_worlds()
        errors = [-3, -1, 0, 1, 3]
        self.assertEqual([truth for truth, _ in a], [-5] * 5)
        self.assertEqual([truth for truth, _ in b], [-9, -7, -5, -3, -1])
        self.assertEqual([t.value for _, t in a], [-8, -6, -5, -4, -2])
        self.assertEqual([t.value for _, t in b], [-12, -8, -5, -2, 2])
        for world in (a, b):
            self.assertEqual([val.value-theta for theta, val in world], errors)
            self.assertEqual([val.se for _, val in world], [2.5] * 5)


if __name__ == "__main__":
    unittest.main()
