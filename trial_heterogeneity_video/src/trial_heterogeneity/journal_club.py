"""Give the two trial results before introducing the journal-club explanation."""

from manim import FadeIn, FadeOut, GrowFromPoint, VGroup

from trial_heterogeneity.model import TRIALS
from trial_heterogeneity.pair_plots import PairResults, study_scale
from trial_heterogeneity.style import AMBER, INK, MUTED, NarratedScene, fmt, label


class TH01(NarratedScene):
    number = "01"

    def chapter(self):
        axis, frame = study_scale()
        pair = PairResults(axis, "AB")
        benefit = fmt(-TRIALS["A"].value)
        observation = label(f"Both estimate {benefit} fewer deaths per 100 treated",
                            0, -1.11, 49, INK, bold=True, max_width=12.10)
        self.add(frame, pair.title, pair.ids, pair.estimates, observation)
        self.mark("both-observed-estimates-and-actual-intervals-on-frame-one")

        self.at(1, 2)
        a_row, b_row = (estimate[0] for estimate in pair.estimates)
        a_trace, b_trace = (row.interval.copy().set_color(AMBER) for row in (a_row, b_row))
        self.play(GrowFromPoint(a_trace, a_row.estimate_dot.get_center()),
                  FadeIn(pair.verdicts[0]), run_time=.70)
        self.mark("A-interval-ends-short-of-zero")

        self.at(1, 3)
        self.play(FadeOut(a_trace), GrowFromPoint(b_trace, b_row.estimate_dot.get_center()),
                  FadeIn(pair.verdicts[1]), run_time=.82)
        self.mark("B-wider-interval-crosses-zero-at-the-same-estimate")

        self.at(1, 4)
        question = VGroup(
            label("A colleague asks", 0, -.73, 37, MUTED),
            label("Could sicker patients in A have benefited more?", 0, -1.32, 49,
                  INK, bold=True, max_width=12.14),
        )
        self.hide(b_trace, observation, duration=.22)
        self.show(question, duration=.38)
        self.mark("biological-hypothesis-after-the-observed-results")
        self.at(1, 5)
        self.advance(self.beats["1"]["cues"][-1]["end"]+.35, "reflection on observed estimates")
        self.hide(question, duration=.25)
        self.mark("handoff-with-the-actual-trial-results")
