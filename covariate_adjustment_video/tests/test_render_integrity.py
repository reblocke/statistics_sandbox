"""Check the film's editorial deadlines and the recovery of a damaged chapter render."""

from contextlib import redirect_stdout
from io import StringIO
from pathlib import Path
import shutil
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

from scripts import build


class EditorialTimingTests(unittest.TestCase):
    def receipts(self, *, speech_end=30.0, total_frames=525 * build.FPS):
        opening_frames = 40 * build.FPS
        return [
            {"chapter": "01", "frames": opening_frames, "beats": [
                {"id": "correction", "cues": [{"speech_end": 24.0}, {"speech_end": speech_end}]},
            ]},
            {"chapter": "02", "frames": total_frames - opening_frames},
        ]

    def test_editorial_limits_are_inclusive(self):
        receipts = self.receipts()
        marks = [{"name": "adjusted-estimate", "time": 30.0}]
        self.assertEqual(build.check_editorial_timing(receipts, marks), {
            "runtime_seconds": 525.0, "opening_speech_end_seconds": 30.0, "opening_reveal_seconds": 30.0,
        })
        self.assertIsNone(build.check_editorial_timing(receipts)["opening_reveal_seconds"])

    def test_each_deadline_rejects_the_first_late_frame_or_sample(self):
        with self.assertRaisesRegex(ValueError, "8:45"):
            build.check_editorial_timing(self.receipts(total_frames=525 * build.FPS + 1))
        with self.assertRaisesRegex(ValueError, "spoken answer"):
            build.check_editorial_timing(self.receipts(speech_end=30 + 1 / build.SAMPLE_RATE))
        with self.assertRaisesRegex(ValueError, "reveal settles"):
            build.check_editorial_timing(self.receipts(), [{"name": "adjusted-estimate", "time": 30 + 1 / build.FPS}])

    def test_only_one_finite_opening_answer_mark_is_accepted(self):
        mark = {"name": "adjusted-estimate", "time": 25.0}
        for marks in (None, [], {}, [mark, mark], [{"name": "a different mark", "time": 25.0}],
                      [{"name": "adjusted-estimate", "time": float("inf")}],
                      [{"name": "adjusted-estimate", "time": float("nan")}], [None]):
            with self.subTest(marks=marks), self.assertRaises(ValueError):
                build.check_editorial_timing(self.receipts(), marks)
        for end in (None, True, float("nan"), -0.1):
            with self.subTest(speech_end=end), self.assertRaises(ValueError):
                build.check_editorial_timing(self.receipts(speech_end=end))
        receipts = self.receipts()
        receipts[0]["beats"][0]["cues"].pop()
        with self.assertRaisesRegex(ValueError, "second cue"):
            build.check_editorial_timing(receipts)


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
