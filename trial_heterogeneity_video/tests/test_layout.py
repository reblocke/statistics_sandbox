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
from trial_heterogeneity.journal_club import TH01
from trial_heterogeneity.model import SAMPLING_SE, TRIALS, Z
from trial_heterogeneity.pair_plots import (
    ROWS, PairResults, comparison_row, comparison_scale, study_scale,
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

    def test_first_frame_shows_both_estimates_before_any_colleague_or_verdict(self):
        opening = TH01()
        opening.reveals = []
        with patch.object(opening, "at", side_effect=StopIteration), self.assertRaises(StopIteration):
            opening.chapter()
        self.assertEqual(opening.renderer.time, 0)
        labels = list(check_layout.text_nodes(opening.mobjects))
        for y in ROWS:
            self.assertTrue(any(node.original_text == "−5" and y < node.get_y() < y+.5
                                for node in labels))
        texts = [node.original_text for node in labels]
        self.assertIn("−8.9 to −1.1", texts)
        self.assertIn("−10.9 to +0.9", texts)
        self.assertFalse(any("colleague" in text.lower() or "significant" in text.lower()
                             for text in texts))

    def test_opening_rows_show_both_observed_intervals_in_their_actual_positions(self):
        axis, _ = study_scale()
        pair = PairResults(axis, "AB")
        for name, (row, value, bounds) in zip("AB", pair.estimates):
            trial = TRIALS[name]
            self.assertAlmostEqual(row.center_x, axis.x(trial.value))
            self.assertAlmostEqual(row.interval.get_left()[0], axis.x(trial.interval[0]))
            self.assertAlmostEqual(row.interval.get_right()[0], axis.x(trial.interval[1]))
            self.assertEqual(value.original_text, "−5")
            self.assertIn(" to ", bounds.original_text)
        self.assertLess(pair.estimates[0][0].interval.get_right()[0], axis.x(0))
        self.assertGreater(pair.estimates[1][0].interval.get_right()[0], axis.x(0))

    def test_q_tail_percentages_clear_their_labels(self):
        for name, decimals in (("A", 1), ("B", 5)):
            with self.subTest(collection=name):
                lines = tail_readout(name, 0, RAW, decimals)
                for upper, lower in zip(lines, lines[1:]):
                    self.assertGreater(upper.get_bottom()[1] - lower.get_top()[1], .12)

    def test_trial_values_clear_dots_and_verdicts(self):
        axis, frame = study_scale()
        for names in ("AB", "CD"):
            pair = PairResults(axis, names)
            for y, (row, value, bounds), verdict in zip(ROWS, pair.estimates, pair.verdicts):
                with self.subTest(pair=names, y=y):
                    self.assertGreater(value.get_bottom()[1] - row.estimate_dot.get_top()[1], .02)
                    self.assertGreater(verdict.get_left()[0] - row.get_right()[0], .15)
                    self.assertGreater(bounds.get_bottom()[1] - verdict.get_top()[1], .02)
                    self.assertGreater(frame[-1].get_bottom()[1] - bounds.get_top()[1], .03)

    def test_direct_contrasts_keep_guides_and_numbers_in_separate_areas(self):
        axis, frame = comparison_scale()
        self.assertGreater(frame[2].get_bottom()[1] - frame[1].get_top()[1], .02)
        for names in ("AB", "CD"):
            with self.subTest(pair=names):
                _, _, value, interval = comparison_row(axis, *names)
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
