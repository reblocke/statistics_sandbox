"""Regression cases for independent renders, assembled editions and speech selection."""

from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

from scripts import build, check_intelligibility


class DeliveryTests(unittest.TestCase):
    def setUp(self):
        self.root = Path(self.enterContext(TemporaryDirectory()))
        self.output = self.root / "deliverables"
        self.enterContext(patch.multiple(build, BUILD=self.root, OUT=self.output))
        self.picture = build.raw_video("01", "final")
        self.picture.parent.mkdir(parents=True)
        self.picture.write_bytes(b"original chapter")
        self.stamp = self.picture.with_suffix(".json")
        self.source = self.enterContext(patch.object(build, "render_source", return_value="scene inputs"))
        build.write_json(self.stamp, {"source": self.source.return_value, "video_sha256": build.sha256(self.picture)})
        wav = self.root / "audio" / "01.wav"
        build.write_wave(wav, build.silence(2))
        cue = {"start": 0.2, "end": 1.5, "text": "The same effect.", "lines": ["The same effect."]}
        self.timing = {"chapter": "01", "title": "Trial comparison", "duration": 2, "frames": 60,
                       "audio_sha256": build.sha256(wav), "beats": [{"id": "a", "cues": [cue]}]}
        self.enterContext(patch.object(build, "assembly_timing", return_value=([self.timing], 60)))

    def assemble(self):
        def mux(inputs, destination, filters, **kwargs):
            destination.write_bytes(b"clean " + self.picture.read_bytes())

        def captions(clean, captioned, *args):
            captioned.write_bytes(b"captioned " + clean.read_bytes())

        with patch.object(build, "mux", side_effect=mux), patch.object(build, "burn_captions", side_effect=captions):
            build.assemble()

    def test_standalone_commands_check_current_picture_sources(self):
        self.assemble()
        self.source.return_value = "changed scene inputs"
        for stage in (build.assemble, build.verify):
            with self.subTest(stage=stage.__name__), self.assertRaisesRegex(ValueError, "TH-01.*stale"):
                stage()

    def test_tampered_picture_and_legacy_receipts_require_a_new_render(self):
        original = self.picture.read_bytes()
        stamp = self.stamp.read_bytes()
        self.enterContext(patch.object(build, "timing", return_value=self.timing))
        params = {"nb_frames": "60", "width": 1920, "height": 1080, "r_frame_rate": "30/1"}
        self.enterContext(patch.object(build, "video_parameters", return_value=params))

        def produce_picture(args, **kwargs):
            directory = Path(args[args.index("--media_dir") + 1]) / "videos" / "scene" / "1080p30"
            directory.mkdir(parents=True)
            (directory / "TH01.mp4").write_bytes(original)

        renderer = self.enterContext(patch.object(build, "run", side_effect=produce_picture))
        for case, picture, receipt in (("corrupt picture", b"other bytes", stamp),
                                       ("legacy receipt", original, b'{"source":"scene inputs"}'),
                                       ("truncated receipt", original, b"{")):
            with self.subTest(case=case):
                self.picture.write_bytes(picture)
                self.stamp.write_bytes(receipt)
                for stage in (build.assemble, build.verify):
                    with self.assertRaisesRegex(ValueError, "TH-01.*Render that chapter"):
                        stage()
                renderer.reset_mock()
                build.render_video("01", "final")
                build.render_video("01", "final")
                self.assertEqual(renderer.call_count, 1)
                self.assertEqual(self.picture.read_bytes(), original)
                self.assertEqual(build.read_json(self.stamp)["video_sha256"], build.sha256(self.picture))

    def test_failed_caption_burn_preserves_both_editions_and_the_last_receipt(self):
        self.assemble()
        stamp = self.root / "assembly" / "final.json"
        files = [*self.output.iterdir(), stamp]
        before = {path: path.read_bytes() for path in files}
        self.picture.write_bytes(b"new graphics")
        build.write_json(self.stamp, {"source": self.source.return_value, "video_sha256": build.sha256(self.picture)})
        with patch.object(build, "mux", side_effect=lambda inputs, dest, *a, **kw: dest.write_bytes(b"new movie")), \
                patch.object(build, "burn_captions", side_effect=RuntimeError("interrupted")):
            with self.assertRaisesRegex(RuntimeError, "interrupted"):
                build.assemble()
        self.assertEqual({path: path.read_bytes() for path in files}, before)
        with self.assertRaisesRegex(ValueError, "current chapter renders"):
            build.verify()

    def test_verify_rejects_a_replaced_edition_or_an_old_assembly_receipt(self):
        self.assemble()
        self.enterContext(patch.object(build, "probe", return_value={"streams": [{"codec_type": "subtitle"}]}))
        for name in (f"{build.NAME}.mp4", f"{build.NAME}.captioned.mp4"):
            with self.subTest(name=name):
                path = self.output / name
                original = path.read_bytes()
                path.write_bytes(b"movie from another assembly")
                with self.assertRaisesRegex(ValueError, "no matching hash"):
                    build.verify()
                path.write_bytes(original)
        stamp = self.root / "assembly" / "final.json"
        legacy = build.read_json(stamp)
        del legacy["editions_sha256"]
        build.write_json(stamp, legacy)
        with self.assertRaisesRegex(ValueError, "no matching hash"):
            build.verify()

    def test_verify_requires_both_authored_chapter_indexes(self):
        self.assemble()
        for name, old, new in (("chapters.json", '"end": 2.0', '"end": 20.0'),
                               ("chapters.md", "Trial comparison", "Wrong title")):
            path = self.output / name
            original = path.read_text()
            self.assertIn(old, original)
            with self.subTest(name=name):
                path.unlink()
                with self.assertRaisesRegex(ValueError, name):
                    build.verify()
                path.write_text(original.replace(old, new))
                with self.assertRaisesRegex(ValueError, name):
                    build.verify()
                path.write_text(original)


class SpeechSelectionTests(unittest.TestCase):
    def setUp(self):
        self.root = Path(self.enterContext(TemporaryDirectory()))
        self.enterContext(patch.multiple(build, BUILD=self.root, OUT=self.root / "deliverables"))
        order = build.manifest()
        self.receipt = {"chapter": "02", "title": order[1]["title"], "duration": 2.5}
        build.write_json(self.root / "timing" / "02.json", self.receipt)
        self.markers = [{"start": 1261 + 75 * (i - 1), "end": 1261 + 75 * i, "time_base": "1/30",
                         "tags": {"title": scene["title"]}} for i, scene in enumerate(order)]
        self.markers[0]["start"] = 0

    def test_partial_timing_uses_the_embedded_start_and_end_for_delivered_audio(self):
        movie = build.OUT / f"{build.NAME}.mp4"
        movie.parent.mkdir()
        movie.touch()
        with patch.object(build, "probe", return_value={"chapters": self.markers}):
            inputs = check_intelligibility.speech_inputs(["02"], wav=False)
            self.assertEqual(inputs, [(self.receipt, movie, 1261 / 30, 2.5)])
            self.markers[1]["tags"]["title"] = "Wrong chapter"
            with self.assertRaisesRegex(ValueError, "ordered manifest"):
                check_intelligibility.speech_inputs(["02"], wav=False)

    def test_missing_requested_receipt_fails_in_both_modes(self):
        for wav in (True, False):
            with self.subTest(wav=wav), self.assertRaisesRegex(ValueError, "Missing narration timing for TH-01"):
                check_intelligibility.speech_inputs(["01", "02"], wav=wav)
        with self.assertRaisesRegex(ValueError, "Missing narration timing"):
            check_intelligibility.speech_inputs([], wav=False)
        wav = self.root / "audio" / "02.wav"
        wav.parent.mkdir()
        wav.touch()
        self.assertEqual(check_intelligibility.speech_inputs([], wav=True), [(self.receipt, wav, 0, 2.5)])
