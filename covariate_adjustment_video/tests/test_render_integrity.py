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
    def receipts(self, *, raw_end=12.0, adjusted_end=20.0, total_frames=405 * build.FPS):
        opening_frames = 25 * build.FPS
        opening = {"chapter": "01", "frames": opening_frames, "beats": [
            {"id": "opening-raw", "cues": [{"speech_end": 1.0}, {"speech_end": raw_end}]},
            {"id": "opening-adjusted", "cues": [{"speech_end": adjusted_end}]},
        ]}
        middle = [{"chapter": f"{n:02d}", "frames": build.FPS} for n in range(2, 6)]
        final = {"chapter": "06", "frames": total_frames - opening_frames - len(middle) * build.FPS}
        return [opening, *middle, final]

    def marks(self, *, raw=0.0, adjusted=5.0):
        return [{"name": "opening-unadjusted", "time": raw}, {"name": "opening-adjusted", "time": adjusted}]

    def test_editorial_limits_are_inclusive_and_keep_both_estimates(self):
        receipts = self.receipts()
        report = build.check_editorial_timing(receipts, self.marks())
        self.assertEqual(report, {
            "runtime_seconds": 405.0, "opening_speech_end_seconds": 20.0, "opening_reveal_seconds": 5.0,
            "opening_estimates": {
                "unadjusted": {"speech_end_seconds": 12.0, "reveal_seconds": 0.0},
                "adjusted": {"speech_end_seconds": 20.0, "reveal_seconds": 5.0},
            },
        })
        preflight = build.check_editorial_timing(receipts)
        self.assertIsNone(preflight["opening_reveal_seconds"])
        self.assertIsNone(preflight["opening_estimates"]["unadjusted"]["reveal_seconds"])

    def test_each_deadline_rejects_the_first_late_frame_or_sample(self):
        with self.assertRaisesRegex(ValueError, "6:45"):
            build.check_editorial_timing(self.receipts(total_frames=405 * build.FPS + 1))
        for name in ("raw", "adjusted"):
            with self.subTest(name=name):
                receipts = self.receipts(**{name + "_end": 20 + 1 / build.SAMPLE_RATE})
                with self.assertRaisesRegex(ValueError, "speech finishes"):
                    build.check_editorial_timing(receipts)
                with self.assertRaisesRegex(ValueError, "reveal settles"):
                    build.check_editorial_timing(self.receipts(), self.marks(**{name: 5 + 1 / build.FPS}))

    def test_each_result_needs_its_own_unique_mark_and_spoken_beat(self):
        old, new = self.marks()
        for marks in (None, [], {}, [old], [new], [old, old, new], [old, new, new],
                      [old, {**new, "time": float("nan")}], [{**old, "time": float("inf")}, new], [None]):
            with self.subTest(marks=marks), self.assertRaises(ValueError):
                build.check_editorial_timing(self.receipts(), marks)
        for name in ("raw_end", "adjusted_end"):
            for invalid in (None, True, float("nan"), -0.1):
                with self.subTest(beat=name, end=invalid), self.assertRaises(ValueError):
                    build.check_editorial_timing(self.receipts(**{name: invalid}))
        receipts = self.receipts()
        receipts[0]["beats"].pop()
        with self.assertRaisesRegex(ValueError, "opening-adjusted"):
            build.check_editorial_timing(receipts)
        receipts = self.receipts()
        receipts[0]["beats"].append(receipts[0]["beats"][0])
        with self.assertRaisesRegex(ValueError, "opening-raw"):
            build.check_editorial_timing(receipts)

    def test_current_cut_requires_all_six_chapters(self):
        with self.assertRaisesRegex(ValueError, "requires 6 chapters"):
            build.check_editorial_timing(self.receipts()[:-1], self.marks())

    def test_previous_edition_keeps_its_own_deadlines_and_report(self):
        old = [dict(chapter=r["chapter"], title=r["title"], frames=60 * build.FPS)
               for r in build.seven_chapter_index()]
        old[0]["beats"] = [{"id": "correction", "cues": [{"speech_end": 21.0}, {"speech_end": 29.58}]}]
        marks = [{"name": "adjusted-estimate", "time": 25.033}]
        self.assertEqual(build.check_editorial_timing(old, marks), {
            "runtime_seconds": 420.0, "opening_speech_end_seconds": 29.58, "opening_reveal_seconds": 25.033,
        })
        # A seventh chapter alone does not give the current cut the old time allowance.
        old[-1]["title"] = "A different edition"
        with self.assertRaisesRegex(ValueError, "6:45"):
            build.check_editorial_timing(old, marks)


class RevealReplayTests(unittest.TestCase):
    def test_each_selected_six_chapter_reveal_has_its_authored_cue(self):
        self.assertEqual(tuple(replay_review.REVEALS), build.CHAPTERS)
        for chapter, selected in replay_review.REVEALS.items():
            beats = {b["id"]: b["cues"] for b in build.narration(chapter)["beats"]}
            self.assertTrue(selected)
            self.assertEqual(len(selected), len({name for name, _, _ in selected}))
            for name, beat, index in selected:
                with self.subTest(chapter=chapter, reveal=name):
                    self.assertTrue(beats[beat][index])

    def test_original_film_without_retained_inputs_uses_its_seven_chapters(self):
        archived = build.seven_chapter_index()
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
