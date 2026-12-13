"""Check the film's editorial deadlines and the recovery of a damaged chapter render."""

from contextlib import redirect_stdout
from io import StringIO
from pathlib import Path
import shutil
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

from scripts import build, replay_review


class EditorialTimingTests(unittest.TestCase):
    def receipts(self, *, total_frames=180 * build.FPS):
        voice = [("balanced", [(0.12, 4)]), ("observed", [(8, 12)]), ("forecast", [(13, 15)]),
                 ("recenter", [(16, 18), (19, 22)]), ("spread", [(23, 26), (29, 32)])]
        beats = []
        for name, intervals in voice:
            cues = [{"speech_start": start, "speech_end": end, "start": start, "end": end,
                     "text": " ".join(["word"] * round((end - start) * 3.6))}
                    for start, end in intervals]
            beats.append({"id": name, "cues": cues})
        opening = {"chapter": "01", "frames": 60 * build.FPS, "beats": beats}
        later = [{"id": "remaining", "cues": [{"speech_start": 0, "speech_end": 1, "text": "Four more example words."}]}]
        middle = [{"chapter": f"{n:02d}", "frames": build.FPS, "beats": later} for n in range(2, 5)]
        last = {"chapter": "05", "frames": total_frames - opening["frames"] - len(middle) * build.FPS, "beats": later}
        return [opening, *middle, last]

    def marks(self, **overrides):
        values = {"equal-baseline-question": 0, "equal-baseline-means": 0, "observed-arm-means": 9,
                  "raw-plus-one": 12, "prespecified-forecast": 14, "treated-residuals": 17, "control-residuals": 20,
                  "both-arms-recentered": 20, "within-arm-spread-contracts": 25, "unchanged-plus-one": 32}
        return [{"name": name, "time": overrides.get(name, time)} for name, time in values.items()]

    def test_five_chapter_deadlines_include_the_last_allowed_frame_and_sample(self):
        receipts = self.receipts()
        report = build.check_editorial_timing(receipts, self.marks())
        self.assertEqual(report["runtime_seconds"], 180.0)
        sequence = report["opening_sequence"]
        for mark in self.marks():
            self.assertEqual(sequence[mark["name"]]["reveal_seconds"], mark["time"])
        self.assertEqual(sequence["unchanged-plus-one"], {
            "speech_start_seconds": 29, "speech_end_seconds": 32, "reveal_seconds": 32,
        })
        self.assertEqual(set(sequence), set(build.check_editorial_timing(receipts)["opening_sequence"]))
        self.assertTrue(all(row["reveal_seconds"] is None
                            for row in build.check_editorial_timing(receipts)["opening_sequence"].values()))

    def test_deadlines_reject_the_first_late_frame_or_sample(self):
        with self.assertRaisesRegex(ValueError, "3:00"):
            build.check_editorial_timing(self.receipts(total_frames=180 * build.FPS + 1))
        with self.assertRaisesRegex(ValueError, "below 170"):
            build.check_editorial_timing(self.receipts(total_frames=170 * build.FPS - 1))
        self.assertEqual(build.check_editorial_timing(self.receipts(total_frames=170 * build.FPS))["runtime_seconds"], 170)
        for name in ("equal-baseline-question", "equal-baseline-means", "raw-plus-one", "unchanged-plus-one"):
            marks = self.marks()
            row = next(row for row in marks if row["name"] == name)
            row["time"] += 1 / build.FPS
            with self.subTest(mark=name), self.assertRaises(ValueError):
                build.check_editorial_timing(self.receipts(), marks)
        receipts = self.receipts()
        cue = receipts[0]["beats"][-1]["cues"][-1]
        cue["speech_end"] = cue["end"] = 32 + 1 / build.SAMPLE_RATE
        with self.assertRaisesRegex(ValueError, "finish speaking"):
            build.check_editorial_timing(receipts)

    def test_missing_or_duplicate_marks_and_invalid_measured_cues_fail(self):
        marks = self.marks()
        for invalid in (None, [], {}, [None]):
            with self.subTest(marks=invalid), self.assertRaises(ValueError):
                build.check_editorial_timing(self.receipts(), invalid)
        for index, mark in enumerate(marks):
            for invalid in (marks[:index] + marks[index+1:], [*marks, mark],
                            self.marks(**{mark["name"]: float("nan")})):
                with self.subTest(mark=mark), self.assertRaises(ValueError):
                    build.check_editorial_timing(self.receipts(), invalid)
        for key in ("start", "end", "speech_start", "speech_end"):
            for invalid in (None, True, float("nan"), -0.1):
                receipts = self.receipts()
                receipts[0]["beats"][-1]["cues"][0][key] = invalid
                with self.subTest(key=key, value=invalid), self.assertRaises(ValueError):
                    build.check_editorial_timing(receipts)
        for action in ("remove beat", "repeat beat", "remove cue", "invalid cue"):
            receipts = self.receipts()
            beats = receipts[0]["beats"]
            if action == "remove beat":
                beats.pop(1)
            elif action == "repeat beat":
                beats.append(beats[0])
            elif action == "remove cue":
                beats[3]["cues"].pop()
            else:
                beats[3]["cues"][0] = None
            with self.subTest(action=action), self.assertRaises(ValueError):
                build.check_editorial_timing(receipts)

    def test_contrast_follows_fixed_forecasts_and_both_residual_arms(self):
        for name, wrong_time in (("treated-residuals", 8), ("control-residuals", 23),
                                 ("both-arms-recentered", 19.5), ("within-arm-spread-contracts", 33)):
            with self.subTest(mark=name), self.assertRaises(ValueError):
                build.check_editorial_timing(self.receipts(), self.marks(**{name: wrong_time}))
        receipts = self.receipts()
        receipts[0]["beats"][-1]["cues"][0]["speech_start"] = 21
        receipts[0]["beats"][-1]["cues"][0]["start"] = 21
        with self.assertRaisesRegex(ValueError, "out of order"):
            build.check_editorial_timing(receipts)

    def test_current_cut_requires_all_five_chapters(self):
        with self.assertRaisesRegex(ValueError, "requires 5 chapters"):
            build.check_editorial_timing(self.receipts()[:-1], self.marks())

    def test_current_cut_rejects_slow_or_fast_spoken_text_independently_of_caption_length(self):
        for words in (1, 30):
            receipts = self.receipts()
            cue = receipts[0]["beats"][0]["cues"][0]
            cue["caption"] = "Same display."
            cue["text"] = " ".join(["word"] * words)
            with self.subTest(words=words), self.assertRaisesRegex(ValueError, "205–225 active speech WPM"):
                build.check_editorial_timing(receipts, self.marks())

    def test_the_three_five_chapter_editions_have_distinct_manifest_gates(self):
        for edition in ("signposted", "intuition-first"):
            rows = build.archived_chapter_index(edition)
            receipts = [{**row, "frames": round(row["duration"] * build.FPS)} for row in rows]
            self.assertEqual(build.archived_edition(receipts), edition)
            receipts[2]["title"] += " Changed"
            self.assertIsNone(build.archived_edition(receipts))
            with self.assertRaisesRegex(ValueError, "3:00"):
                build.check_editorial_timing(receipts)
        self.assertIsNone(build.archived_edition(self.receipts()))

    def test_archived_editions_keep_their_own_limits_and_report_shape(self):
        for edition, count in (("six-chapter", 6), ("6acde80", 7)):
            receipts = [{"chapter": r["chapter"], "title": r["title"], "frames": 60 * build.FPS}
                        for r in build.archived_chapter_index(edition)]
            if count == 7:
                receipts[0]["beats"] = [{"id": "correction", "cues": [{"speech_end": 4}, {"speech_end": 30}]}]
                marks = [{"name": "adjusted-estimate", "time": 30}]
                expected = {"runtime_seconds": 420.0, "opening_speech_end_seconds": 30, "opening_reveal_seconds": 30}
            else:
                receipts[0]["beats"] = [{"id": "opening-raw", "cues": [{"speech_end": 4}, {"speech_end": 12}]},
                                        {"id": "opening-adjusted", "cues": [{"speech_end": 20}]}]
                marks = [{"name": "opening-unadjusted", "time": 0}, {"name": "opening-adjusted", "time": 5}]
                expected = {"runtime_seconds": 360.0, "opening_speech_end_seconds": 20, "opening_reveal_seconds": 5,
                            "opening_estimates": {"unadjusted": {"speech_end_seconds": 12, "reveal_seconds": 0},
                                                  "adjusted": {"speech_end_seconds": 20, "reveal_seconds": 5}}}
            with self.subTest(count=count):
                self.assertEqual(build.check_editorial_timing(receipts, marks), expected)
                late_marks = [*marks[:-1], {**marks[-1], "time": marks[-1]["time"] + 1 / build.FPS}]
                with self.assertRaisesRegex(ValueError, "reveal settles"):
                    build.check_editorial_timing(receipts, late_marks)
                receipts[-1]["title"] = "A different edition"
                with self.assertRaisesRegex(ValueError, "3:00"):
                    build.check_editorial_timing(receipts, marks)


class RevealReplayTests(unittest.TestCase):
    def test_changed_estimand_or_inclusive_endpoint_invalidates_the_interval_example(self):
        interval = build.read_json(build.ROOT / "data/illustrations.json")["hemoglobin_intervals"]
        for change in ({"followup_hours": 28}, {"strategies": ["restrictive", "liberal"]},
                       {"sides": 1}, {"adjusted": ["-0.85", "1.00"]},
                       {"unadjusted": ["-1.20", "0.99"]}, {"adjusted": ["0.01", "0.85"]}):
            with self.subTest(change=change), self.assertRaises(ValueError):
                replay_review.hemoglobin_interval_oracle({**interval, **change})

    def test_missing_unmapped_and_duplicate_rendered_marks_fail_coverage(self):
        selected = [("signpost", "first", 0)]
        marks = [{"name": "signpost", "time": 0}]
        extra = {"name": "unmapped", "time": 1}
        replay_review.check_reveal_coverage("01", selected, marks, complete=True)
        for mapping, rendered in ((selected, []), (selected, [*marks, extra]),
                                  (selected * 2, marks), (selected, marks * 2)):
            with self.subTest(mapping=mapping, rendered=rendered), self.assertRaises(ValueError):
                replay_review.check_reveal_coverage("01", mapping, rendered, complete=True)
        replay_review.check_reveal_coverage("01", selected, [*marks, extra], complete=False)

    def test_each_selected_five_chapter_reveal_has_its_authored_cue(self):
        self.assertEqual(tuple(replay_review.REVEALS), build.CHAPTERS)
        for chapter, selected in replay_review.REVEALS.items():
            beats = {b["id"]: b["cues"] for b in build.narration(chapter)["beats"]}
            self.assertTrue(selected)
            self.assertEqual(len(selected), len({name for name, _, _ in selected}))
            for name, beat, index in selected:
                with self.subTest(chapter=chapter, reveal=name):
                    self.assertTrue(beats[beat][index])

    def test_arithmetic_replays_four_archives_and_the_active_signed_components(self):
        with TemporaryDirectory() as path:
            review = Path(path) / "review"
            out = Path(path) / "deliverables"
            with patch.object(replay_review, "REVIEW", review), patch.object(build, "OUT", out):
                for edition in build.ARCHIVED_CUTS:
                    build.write_json(out / "chapters.json", build.archived_chapter_index(edition))
                    replay_review.arithmetic()
                    expected = build.ROOT / "evidence" / edition / "statistical-oracle.json"
                    self.assertEqual(build.read_json(review / "statistical-oracle.json"), build.read_json(expected))
                # Two five-chapter films have different closing endpoints. A retained manifest takes precedence.
                retained = out / build.INPUTS / "chapters.json"
                build.write_json(retained, [{"id": row["chapter"], "title": row["title"], "scene": "CA" + row["chapter"]}
                                            for row in build.archived_chapter_index("intuition-first")])
                build.write_json(out / "chapters.json", [{"chapter": row["id"], "title": row["title"]}
                                                        for row in build.manifest()])
                replay_review.arithmetic()
                self.assertEqual(build.read_json(review / "statistical-oracle.json"),
                                 build.read_json(build.ROOT / "evidence/intuition-first/statistical-oracle.json"))
                retained.unlink()
                (out / "chapters.json").unlink()
                replay_review.arithmetic()
            report = build.read_json(review / "statistical-oracle.json")
        opening = report["balanced_opening"]
        self.assertEqual((opening["treated"], opening["usual_care"]), ("AD", "BC"))
        self.assertEqual(opening["arm_mean_forecasts"], [7.75, 7.75])
        self.assertEqual(opening["arm_mean_observed"], [8.75, 7.75])
        self.assertEqual(opening["arm_mean_residuals"], [1.0, 0.0])
        self.assertEqual(opening["treated_and_usual_care_residuals"], [[1.1, .9], [-.2, .2]])
        self.assertEqual(opening["raw_and_adjusted_contrasts"], [1, 1])
        self.assertEqual(opening["restricted_equal_forecast_design"], ["AD", "BC"])
        self.assertEqual(report["ab_draw_residuals"], {
            "g_per_dL": {"A": "11/10", "B": "4/5", "C": "1/5", "D": "-1/10"},
            "treated_mean": "19/20", "control_mean": "1/20", "difference": "9/10",
        })
        weights = report["weights"]
        groups = ("AB", "AC", "AD", "BC", "BD", "CD")
        expected = {
            "0": ("5/12", ["-1/10", "4/5", "1", "1", "6/5", "21/10"], ["-1", "-1/2", "0", "0", "1/2", "1"]),
            "1/2": ("29/240", ["2/5", "21/20", "1", "1", "19/20", "8/5"], ["-1/2", "-1/4", "0", "0", "1/4", "1/2"]),
            "1": ("1/30", ["9/10", "13/10", "1", "1", "7/10", "11/10"], ["0"] * 6),
            "3": ("53/30", ["29/10", "23/10", "1", "1", "-3/10", "-9/10"], ["2", "1", "0", "0", "-1", "-2"]),
        }
        self.assertEqual(set(weights), set(expected))
        for weight, (variance, estimates, signed) in expected.items():
            with self.subTest(weight=weight):
                result = weights[weight]
                self.assertEqual((result["mean"], result["variance"]), ("1", variance))
                self.assertEqual(tuple(result["rows"]), groups)
                self.assertEqual([result["rows"][g]["estimate"] for g in groups], estimates)
                self.assertEqual([result["rows"][g]["forecast_component"] for g in groups], signed)
                self.assertEqual([result["rows"][g]["remaining_error"] for g in groups],
                                 ["-1/10", "3/10", "0", "0", "-3/10", "1/10"])
        self.assertEqual(report["clinical_examples"]["equal_precision_example"], {
            "within_arm_variance_explained": "1/2", "remaining_variance_fraction": "1/2",
            "adjusted_n": 1000, "unadjusted_n": 2000,
        })
        self.assertEqual(report["clinical_examples"]["risk_difference_pp"], {"forecast": 5, "observed": -1, "adjusted": -6})
        sizes = report["clinical_examples"]["sample_size_comparison"]
        self.assertEqual((sizes["adjusted_start_n"], sizes["unadjusted_start_n"]), (1000, 1000))
        for key, remaining, se, matched_n in (("1/2", "1/2", 2**-0.5, 2000), ("3/4", "1/4", 0.5, 4000)):
            actual = sizes["settings"][key]
            self.assertEqual((actual["remaining_variance_fraction"], actual["unadjusted_n_for_same_precision"]),
                             (remaining, matched_n))
            self.assertAlmostEqual(actual["same_n_standard_error_ratio"], se)
        intervals = report["clinical_examples"]["closing_intervals"]
        self.assertEqual((intervals["outcome"], intervals["strategies"], intervals["followup_hours"],
                          intervals["confidence_level"], intervals["sides"], intervals["units"]),
                         ("mean hemoglobin", ["liberal", "restrictive"], 24, "0.95", 2, "g/dL"))
        self.assertEqual((intervals["estimate"], intervals["prespecified_rise"],
                          intervals["unadjusted"], intervals["adjusted"]), (0, 1, [-1.2, 1.2], [-0.85, 0.85]))
        self.assertTrue(intervals["rise_in_unadjusted_interval"])
        self.assertFalse(intervals["rise_in_adjusted_interval"])
        self.assertTrue(all(intervals[k] for k in ("adjusted_contains_zero", "adjusted_contains_lower_values",
                                                    "adjusted_contains_smaller_rises")))

    def test_original_film_without_retained_inputs_uses_its_seven_chapters(self):
        archived = build.archived_chapter_index("6acde80")
        fingerprint = build.read_json(build.ROOT / "evidence/6acde80/release.json")["captioned_mp4_sha256"]
        with TemporaryDirectory() as path:
            scratch = Path(path)
            out = scratch / "deliverables"
            for row in archived:
                build.write_json(scratch / "timing" / (row["chapter"] + ".json"), row)
            ranges = {row["chapter"]: (row["start"], row["end"]) for row in archived}
            with (patch.multiple(build, BUILD=scratch, OUT=out), patch.object(build, "file_sha256", return_value=fingerprint),
                  patch.object(replay_review, "delivered_ranges", return_value=ranges)):
                inputs = list(replay_review.release_chapters())
                self.assertEqual([item[0] for item in inputs], list(replay_review.SEVEN_CHAPTER_REVEALS))
                build.write_json(scratch / "timing/01.json", {**archived[0], "title": "A different film"})
                with self.assertRaisesRegex(ValueError, "Working timing"):
                    list(replay_review.release_chapters())


@unittest.skipUnless(shutil.which("ffmpeg") and shutil.which("ffprobe"), "ffmpeg tools are unavailable")
class RenderCacheTests(unittest.TestCase):
    def setUp(self):
        scratch = TemporaryDirectory(prefix="ca-render-integrity-")
        self.addCleanup(scratch.cleanup)
        self.root = Path(scratch.name)
        self.enterContext(patch.multiple(build, BUILD=self.root, SIZES={"preview": (192, 108), "final": (320, 180)}))
        self.enterContext(redirect_stdout(StringIO()))
        build.write_json(self.root / "timing" / "01.json", {"frames": 60})
        tone = build.run(["ffmpeg", "-v", "error", "-f", "lavfi", "-i",
                          f"sine=frequency=210:sample_rate={build.SAMPLE_RATE}:duration=2",
                          "-f", "s16le", "-"], capture=True)
        build.write_wave(self.root / "audio" / "01.wav", tone)
        self.real_run = build.run
        self.enterContext(patch.object(build, "run", side_effect=self.run_with_scene_fixture))
        self.renders = 0
        self.omit_marks = False

    def run_with_scene_fixture(self, args, **options):
        """Stand in for the Manim scene. ffprobe, normalization and preview muxing use real media."""
        if "manim" not in args:
            return self.real_run(args, **options)
        self.renders += 1
        work = Path(args[args.index("--media_dir") + 1])
        self.assertIn(f"CA_BUILD_DIR={work}", args)
        self.assertEqual(build.read_json(work / "timing" / "01.json"), build.timing("01"))
        size = args[args.index("-r") + 1]
        _, height = size.split(",")
        path = work / "videos" / "scenes" / "30fps" / "CA01.mp4"
        path.parent.mkdir(parents=True)
        self.real_run(["ffmpeg", "-nostdin", "-v", "error", "-f", "lavfi", "-i",
                       f"color=c=navy:s={size.replace(',', 'x')}:r=30:d=2",
                       "-c:v", "libx264", "-threads", "1", "-pix_fmt", "yuv420p", path])
        if not self.omit_marks:
            build.write_json(work / "marks" / f"01-{height}p.json", [{"name": "adjusted-estimate", "time": 0.75}])

    def test_valid_hit_and_recovery_for_each_kind_of_damage(self):
        video = build.render_video("01", "final")
        marks = build.render_marks("01", "final")
        stamp_path = video.with_suffix(".json")
        stamp = build.validated_render("01", "final")
        self.assertEqual(stamp["video_sha256"], build.file_sha256(video))
        self.assertEqual(stamp["marks_sha256"], build.file_sha256(marks))
        build.render_video("01", "final")
        self.assertEqual(self.renders, 1)
        original = video.read_bytes()
        for count, damage in enumerate(("truncated", "same length", "missing digest", "malformed stamp",
                                        "missing marks", "changed marks", "stale source"), 2):
            with self.subTest(damage=damage):
                if damage == "truncated":
                    video.write_bytes(original[:50])
                elif damage == "same length":
                    video.write_bytes(original[:-1] + bytes([original[-1] ^ 1]))
                elif damage == "missing digest":
                    build.write_json(stamp_path, {key: value for key, value in stamp.items() if key != "video_sha256"})
                elif damage == "malformed stamp":
                    stamp_path.write_text("{")
                elif damage == "missing marks":
                    marks.unlink()
                elif damage == "changed marks":
                    build.write_json(marks, [{"name": "adjusted-estimate", "time": 1.5}])
                else:
                    build.write_json(stamp_path, {**stamp, "source": "old"})
                with self.assertRaisesRegex(ValueError, "render --quality final 01"):
                    build.validated_render("01", "final")
                build.render_video("01", "final")
                self.assertEqual(self.renders, count)
                self.assertEqual(video.read_bytes(), original)
                self.assertEqual(build.validated_render("01", "final"), stamp)

    def test_missing_fresh_marks_cannot_certify_a_new_render(self):
        video = build.render_video("01", "final")
        outputs = (video, video.with_suffix(".json"), build.render_marks("01", "final"))
        before = [path.read_bytes() for path in outputs]
        build.write_json(self.root / "timing" / "01.json", {"frames": 60, "changed": True})
        self.omit_marks = True
        with self.assertRaisesRegex(ValueError, "did not produce valid final reveal marks"):
            build.render_video("01", "final")
        self.assertEqual([path.read_bytes() for path in outputs], before)
        self.assertEqual(self.renders, 2)

    def test_preview_picture_and_narrated_preview_repair_independently(self):
        picture = build.render_video("01", "preview")
        preview = self.root / "preview" / "CA01.mp4"
        expected = build.file_sha256(preview)
        self.assertEqual(build.validated_render("01", "preview")["preview_sha256"], expected)
        preview.write_bytes(b"short preview")
        build.render_video("01", "preview")
        self.assertEqual(self.renders, 1)
        self.assertEqual(build.file_sha256(preview), expected)
        picture.write_bytes(b"short picture")
        build.render_video("01", "preview")
        self.assertEqual(self.renders, 2)
        self.assertEqual(build.file_sha256(preview), expected)


if __name__ == "__main__":
    unittest.main()
