"""Clearance between guide lines and their labels in the rendered plots."""

import unittest

from trial_heterogeneity.forest_chapters import panel_compare, tail_readout, vote_summary
from trial_heterogeneity.model import TRIALS
from trial_heterogeneity.pairs import ROWS, comparison_row, comparison_scale, decision, p_value
from trial_heterogeneity.style import RAW, header


class LayoutTests(unittest.TestCase):
    def test_opening_title_clears_its_context_and_divider(self):
        context, title, divider = header("Do these trials disagree?",
                                         "Hypothetical sepsis trials  ·  Groups as randomized")
        self.assertGreater(context.get_bottom()[1] - title.get_top()[1], .05)
        self.assertGreater(title.get_bottom()[1] - divider.get_top()[1], .05)

    def test_q_tail_percentages_clear_their_labels(self):
        for name, decimals in (("A", 1), ("B", 5)):
            with self.subTest(collection=name):
                lines = tail_readout(name, 0, RAW, decimals)
                for upper, lower in zip(lines, lines[1:]):
                    self.assertGreater(upper.get_bottom()[1] - lower.get_top()[1], .12)

    def test_decisions_and_p_values_have_separate_baselines(self):
        for names in ("AB", "CD"):
            for name, y in zip(names, ROWS):
                with self.subTest(trial=name):
                    title = decision(TRIALS[name], y)
                    value = p_value(TRIALS[name], y)
                    self.assertGreater(title.get_bottom()[1] - value.get_top()[1], .12)
            upper_value = p_value(TRIALS[names[0]], ROWS[0])
            lower_decision = decision(TRIALS[names[1]], ROWS[1])
            self.assertGreater(upper_value.get_bottom()[1] - lower_decision.get_top()[1], .18)

    def test_direct_contrasts_keep_guides_and_numbers_in_separate_areas(self):
        axis, guide, headings = comparison_scale()
        self.assertGreater(headings[0].get_bottom()[1] - guide.get_top()[1], .05)
        for names, y in zip(("AB", "CD"), ROWS):
            with self.subTest(pair=names):
                _, _, value, interval = comparison_row(axis, *names, y, RAW)
                self.assertGreater(min(value.get_left()[0], interval.get_left()[0]) - axis.right, .2)
                self.assertGreater(value.get_bottom()[1] - interval.get_top()[1], .04)

    def test_compact_guides_and_titles_clear_the_fit_readouts(self):
        _, _, guides, keys = panel_compare()
        guide_pairs = (guides[:2], guides[2:])
        for index, (pair, fit, title) in enumerate(zip(guide_pairs, vote_summary()[1:], keys[:2])):
            with self.subTest(panel=index):
                self.assertGreater(fit.get_bottom()[1] - pair.get_top()[1], .05)
                self.assertGreater(title.get_bottom()[1] - fit.get_top()[1], .05)
