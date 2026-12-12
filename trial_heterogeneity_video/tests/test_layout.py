"""Clearance between guide lines and their labels in the rendered plots."""

import unittest

from trial_heterogeneity.forest_chapters import panel_compare, vote_summary
from trial_heterogeneity.model import TRIALS
from trial_heterogeneity.pairs import contrast_chart


class LayoutTests(unittest.TestCase):
    def test_equal_effect_guide_clears_the_contrast_label(self):
        estimate = TRIALS["B"].minus(TRIALS["A"])
        chart, _, _ = contrast_chart(estimate, "B − A")
        _, guide, _, result_label, _ = chart
        self.assertGreater(result_label.get_bottom()[1] - guide.get_top()[1], .05)

    def test_compact_guides_and_titles_clear_the_fit_readouts(self):
        _, _, guides, keys = panel_compare()
        guide_pairs = (guides[:2], guides[2:])
        for index, (pair, fit, title) in enumerate(zip(guide_pairs, vote_summary()[1:], keys[:2])):
            with self.subTest(panel=index):
                self.assertGreater(fit.get_bottom()[1] - pair.get_top()[1], .05)
                self.assertGreater(title.get_bottom()[1] - fit.get_top()[1], .05)
