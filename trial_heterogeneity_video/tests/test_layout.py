"""Clearance and scale checks for the journal-club cut's recurring diagrams."""

import unittest
from contextlib import redirect_stdout
from io import StringIO
from tempfile import TemporaryDirectory
from unittest.mock import patch

from manim import FadeIn, FadeOut, Scene, tempconfig
from scripts import check_layout

from trial_heterogeneity.forest_chapters import (
    RULER_FRACTION, interpolated_collection, panel_compare, tail_readout, vote_summary,
)
from trial_heterogeneity.journal_club import JournalClaim, verdict_pair
from trial_heterogeneity.model import SAMPLING_SE, Z
from trial_heterogeneity.pairs import (
    CONTRAST_Y, ROWS, comparison_row, comparison_scale, decision, study_rows, study_scale,
)
from trial_heterogeneity.sampling_chapters import rejection_regions
from trial_heterogeneity.style import RAW, label, mortality_axis


class LayoutTests(unittest.TestCase):
    def test_layout_review_detects_transient_text_overprint_between_marks(self):
        class Dissolve(Scene):
            def construct(self):
                self.reveals = []
                old = label("Old readout", 0, 0)
                new = label("New readout", 0, 0)
                self.add(old)
                self.play(FadeOut(old), FadeIn(new), run_time=.25)

        with TemporaryDirectory() as scratch, tempconfig({
            "dry_run": True, "save_last_frame": True, "media_dir": scratch,
            "verbosity": "ERROR", "progress_bar": "none",
        }), patch.object(check_layout.scenes, "TH99", Dissolve, create=True), redirect_stdout(StringIO()):
            self.assertEqual(check_layout.inspect_chapter("99"), 1)

    def test_shared_verdict_cards_and_highlight_clear_the_claim(self):
        diagram = JournalClaim()
        for card, opening_card in zip(verdict_pair(), diagram.verdicts):
            self.assertAlmostEqual(card.get_x(), opening_card.get_x())
            _, trial, verdict = card
            self.assertGreater(trial.get_bottom()[1] - verdict.get_top()[1], .05)
        self.assertGreater(diagram.assumption.get_bottom()[1] - diagram.claim.get_top()[1], .05)
        self.assertGreater(diagram.assumption.get_left()[0] - diagram.inference[-1].get_x(), .12)

    def test_q_tail_percentages_clear_their_labels(self):
        for name, decimals in (("A", 1), ("B", 5)):
            with self.subTest(collection=name):
                lines = tail_readout(name, 0, RAW, decimals)
                for upper, lower in zip(lines, lines[1:]):
                    self.assertGreater(upper.get_bottom()[1] - lower.get_top()[1], .12)

    def test_trial_values_clear_dots_and_verdicts(self):
        axis, frame = study_scale()
        for names in ("AB", "CD"):
            plot, values = study_rows(axis, names)
            for y, trial, row, value in zip(ROWS, plot.trials, plot.rows, values):
                with self.subTest(position=trial.value):
                    self.assertGreater(value.get_bottom()[1] - row.estimate_dot.get_top()[1], .02)
                    self.assertGreater(decision(trial, y).get_left()[0] - row.get_right()[0], .15)
                    self.assertGreater(frame[-2].get_bottom()[1] - value.get_top()[1], .03)

    def test_direct_contrasts_keep_guides_and_numbers_in_separate_areas(self):
        axis, guide, headings = comparison_scale()
        self.assertGreater(headings[0].get_bottom()[1] - guide.get_top()[1], .05)
        for names in ("AB", "CD"):
            with self.subTest(pair=names):
                _, _, value, interval = comparison_row(axis, *names, CONTRAST_Y, RAW)
                self.assertGreater(min(value.get_left()[0], interval.get_left()[0]) - axis.right, .2)
                self.assertGreater(value.get_bottom()[1] - interval.get_top()[1], .02)

    def test_rejection_guides_bound_the_central_label(self):
        axis = mortality_axis(y=-.38, left=-5.92, right=5.92)
        regions = rejection_regions(axis)
        cutoff = Z * SAMPLING_SE
        for guide, value in zip(regions[-2:], (-cutoff, cutoff)):
            self.assertAlmostEqual(guide.get_x(), axis.x(value))
        label = regions[3]
        self.assertGreater(label.get_left()[0] - regions[-2].get_x(), .05)
        self.assertGreater(regions[-1].get_x() - label.get_right()[0], .05)

    def test_compact_guides_and_titles_clear_the_fit_readouts(self):
        _, _, guides, keys = panel_compare()
        for index, (pair, fit, title) in enumerate(zip((guides[:2], guides[2:]), vote_summary()[1:], keys[:2])):
            with self.subTest(panel=index):
                self.assertGreater(fit.get_bottom()[1] - pair.get_top()[1], .05)
                self.assertGreater(title.get_bottom()[1] - fit.get_top()[1], .05)

    def test_ruler_stop_uses_the_highlighted_trials_interval(self):
        trial = interpolated_collection(RULER_FRACTION)[0]
        self.assertAlmostEqual(trial.value, -11)
        unit = (trial.interval[1]-trial.value)/Z
        self.assertAlmostEqual(unit, 2.5)
        self.assertAlmostEqual((-5-trial.value)/unit, 2.4)
        end = interpolated_collection(1)[0]
        self.assertEqual(end.value, -13)
        self.assertAlmostEqual((end.value+5)**2/end.variance, 10.24)
