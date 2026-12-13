"""Audio clock, caption bounds, and ordered movie assembly tests."""

from array import array
from pathlib import Path
import shutil
from tempfile import TemporaryDirectory
from types import SimpleNamespace
import unittest
from unittest.mock import patch

from PIL import Image

from scripts import build


class CaptionTests(unittest.TestCase):
    def test_wrap_preserves_units_and_text(self):
        text = "The earlier difference was +6 pp and the later estimate was 2 pp."
        lines = build.wrap(text)
        self.assertTrue(all(len(line) <= 42 for line in lines))
        self.assertEqual(" ".join(lines), text)
        self.assertFalse(any(line.startswith("pp") for line in lines))

    def test_wrap_keeps_spoken_signed_decimal_and_unit_together(self):
        text = "A sample shift was minus zero point two percentage points."
        self.assertEqual(build.wrap(text), ["A sample shift was", "minus zero point two percentage points."])

    def test_keeps_natural_frequency_denominator_and_collection_name_together(self):
        for text, phrase in (
            ("Only about four in a hundred thousand reach twenty-five point six.", "a hundred thousand"),
            ("Watch the estimates in collection B move away from the middle.", "collection B"),
        ):
            with self.subTest(phrase=phrase):
                self.assertTrue(any(phrase in line for line in build.wrap(text)))

    def test_does_not_break_single_long_word(self):
        with self.assertRaises(ValueError):
            build.wrap("Z" * 60)

    def test_caption_breaks_between_two_complete_sentences_that_fit(self):
        self.assertEqual(build.wrap("Trial A reported a significant result. Trial B did not."),
                         ["Trial A reported a significant result.", "Trial B did not."])

    def test_time_rounding_carries_to_the_next_minute(self):
        self.assertEqual(build.timestamp(59.9998), "00:01:00.000")
        self.assertEqual(build.timestamp(60.017, ","), "00:01:00,017")

    def test_srt_and_vtt_align_across_scene_boundary(self):
        entry = {"id": "a", "cues": [{"start": 0.1, "end": 1.1, "text": "Same two arms.",
                                     "lines": ["Same two arms."]}]}
        receipts = [
            {"chapter": "01", "frames": 50, "beats": [entry]},
            {"chapter": "02", "frames": 60, "beats": [entry]},
        ]
        cues = list(build.cue_list(receipts))
        self.assertAlmostEqual(cues[1]["start"], 0.1 + 50 / 30)
        self.assertIn("2\n00:00:01,766 --> 00:00:02,767", build.subtitle(cues, "srt"))
        self.assertTrue(build.subtitle(cues, "vtt").startswith("WEBVTT\n\n00:00:00.100"))
        self.assertIn("00:00:01.766 --> 00:00:02.767", build.subtitle(cues, "vtt"))

    def test_manifest_has_five_ordered_scenes(self):
        self.assertEqual([scene["id"] for scene in build.manifest()], ["01", "02", "03", "04", "05"])


class AudioTests(unittest.TestCase):
    def test_measured_speech_bounds_retain_pcm_indices(self):
        voiced = array("h", [650, -650] * 480).tobytes()
        pcm = build.silence(0.07) + voiced + build.silence(0.04)
        self.assertEqual(build.speech_bounds(pcm), (3360, 4320))

    def test_audio_does_not_accept_silence(self):
        with self.assertRaisesRegex(ValueError, "silent"):
            build.speech_bounds(build.silence(0.25))

    def test_sample_clock_is_exact_at_movie_frame_boundary(self):
        with TemporaryDirectory() as directory:
            path = Path(directory) / "voice.wav"
            build.write_wave(path, build.silence(7 / build.FPS))
            self.assertEqual(build.wav_frames(path), 7 * build.FRAME_SAMPLES)


class CacheTests(unittest.TestCase):
    def test_each_scene_implementation_is_in_its_render_inputs(self):
        import inspect
        from trial_heterogeneity import scenes

        for chapter in build.manifest():
            scene = getattr(scenes, chapter["scene"])
            self.assertEqual(scene.number, chapter["id"])
            implementation = Path(inspect.getfile(scene.chapter)).name
            self.assertIn(implementation, build.CHAPTER_PICTURE_FILES[chapter["id"]])

    def test_picture_cache_tracks_relevant_sources_fixture_and_audio_clock(self):
        with TemporaryDirectory() as directory:
            root = Path(directory)
            package = root / "src" / "trial_heterogeneity"
            fixture = package / "fixtures.json"
            timing = root / "build" / "timing" / "01.json"
            sources = set(build.SHARED_PICTURE_FILES + build.CHAPTER_PICTURE_FILES["01"]
                          + build.CHAPTER_PICTURE_FILES["05"])
            for name in sources:
                build.write_text(package / name, "first version")
            for path in (timing, timing.with_name("05.json"), root / "uv.lock", root / "pyproject.toml"):
                build.write_text(path, "first version")
            with patch.multiple(build, ROOT=root, BUILD=root / "build"), patch.object(
                build, "tool_version", return_value="local ffmpeg"
            ):
                original = build.render_source("01", "preview")
                build.write_text(fixture, "changed fixture")
                new_fixture = build.render_source("01", "preview")
                build.write_text(timing, "changed clock")
                new_timing = build.render_source("01", "preview")
                closing_before = build.render_source("05", "preview")
                build.write_text(package / "closing.py", "revised world panel")
                self.assertEqual(build.render_source("01", "preview"), new_timing)
                self.assertNotEqual(build.render_source("05", "preview"), closing_before)
            self.assertEqual(len({original, new_fixture, new_timing}), 3)

    def test_shared_pair_plots_invalidate_the_three_chapters_that_display_them(self):
        self.assertEqual({chapter for chapter, files in build.CHAPTER_PICTURE_FILES.items()
                          if "pair_plots.py" in files}, {"01", "02", "05"})


@unittest.skipUnless(shutil.which("ffmpeg") and shutil.which("ffprobe"), "ffmpeg tools are unavailable")
class MediaIntegrationTests(unittest.TestCase):
    def test_imported_recording_obeys_internal_pause_and_frame_clock(self):
        with TemporaryDirectory() as directory:
            root = Path(directory)
            recordings = root / "recordings"
            build.write_json(root / "narration" / "01.json", {
                "title": "Timing test", "beats": [{"id": "1", "hold": 1.0, "pauses": {"1": 2.5},
                                                       "cues": ["Pause here.", "Continue now."]}]
            })
            tone = array("h", [650, -650] * 31_200).tobytes()
            for index in (1, 2):
                build.write_wave(recordings / "01" / f"1-{index:02d}.wav",
                                 build.silence(0.12) + tone + build.silence(0.12))
            options = SimpleNamespace(recordings=recordings, voice="unused", rate=137, tempo=0.84)
            with patch.multiple(build, ROOT=root, BUILD=root / "build"):
                receipt = build.build_audio("01", options)
                build.check_frame_timing([receipt])
            first, second = receipt["beats"][0]["cues"]
            self.assertGreaterEqual(second["speech_start"] - first["speech_end"], 2.5)
            self.assertEqual(receipt["duration"], receipt["frames"] / build.FPS)

    def test_pacing_edits_and_old_receipts_require_fresh_timing(self):
        with TemporaryDirectory() as directory:
            root = Path(directory)
            source = root / "narration" / "01.json"
            timing = root / "build" / "timing" / "01.json"
            recordings = root / "recordings"
            beat = {"id": "1", "hold": 2.8, "pauses": {"1": 1.5}, "cues": ["Pause here.", "Continue now."]}
            build.write_json(source, {"title": "Timing test", "beats": [beat]})
            build.write_json(root / "chapters.json", [{"id": "01", "scene": "TH01", "title": "Timing test"}])
            tone = array("h", [650, -650] * 31_200).tobytes()
            for index in (1, 2):
                build.write_wave(recordings / "01" / f"1-{index:02d}.wav", tone)
            options = SimpleNamespace(recordings=recordings, voice="unused", rate=137, tempo=0.84)
            with patch.multiple(build, ROOT=root, BUILD=root / "build", OUT=root / "out",
                                CHAPTERS=("01",)):
                original = build.build_audio("01", options)
                self.assertEqual(build.assembly_timing(), ([original], original["frames"]))
                for field, new in (("hold", 0.1), ("pauses", {"1": 0.25})):
                    with self.subTest(field=field):
                        edited = {**beat, field: new}
                        build.write_json(source, {"title": "Timing test", "beats": [edited]})
                        for stage in (build.assemble, build.verify):
                            with self.assertRaisesRegex(ValueError, "narration timing is stale"):
                                stage()
                refreshed = build.build_audio("01", options)
                self.assertLess(refreshed["frames"], original["frames"])
                self.assertEqual(build.assembly_timing(), ([refreshed], refreshed["frames"]))

                old_format = dict(refreshed)
                del old_format["narration_sha256"]
                build.write_json(timing, old_format)
                for stage in (build.assemble, build.verify):
                    with self.assertRaisesRegex(ValueError, "narration timing is stale"):
                        stage()
                self.assertEqual(build.build_audio("01", options), refreshed)

    def test_real_burn_keeps_caption_inside_the_timed_lower_band(self):
        with TemporaryDirectory(prefix="th-test-") as directory:
            root = Path(directory)
            raw, captioned, log = root / "raw.mp4", root / "cc.mp4", root / "test.log"
            build.run(
                ["ffmpeg", "-nostdin", "-v", "error", "-f", "lavfi", "-i",
                 "color=c=#101820:s=854x480:r=30:d=2",
                 "-f", "lavfi", "-i", "sine=frequency=440:sample_rate=48000:duration=2",
                 "-c:v", "libx264", "-c:a", "aac", raw], log=log,
            )
            cue = {"start": 0.40, "end": 1.62, "lines": ["An exact caption.", "A second line."]}
            build.burn_captions(raw, captioned, [cue], 60, build.SIZES["preview"], log)
            self.assertEqual(int(build.video_parameters(captioned)["nb_frames"]), 60)
            with patch.object(build, "BUILD", root):
                self.assertEqual(build.verify_burned_captions(raw, captioned, [cue], 60, decode=True),
                                 {"cue_midpoints": 1, "blank_gap_midpoints": 2})
                with self.assertRaisesRegex(ValueError, "no burned-in caption"):
                    build.verify_burned_captions(raw, raw, [cue], 60)
                with self.assertRaisesRegex(ValueError, "caption in a blank gap"):
                    build.verify_burned_captions(raw, captioned, [{**cue, "start": 0.95}], 60)
            for second, has_caption in ((0.2, False), (0.92, True), (1.8, False)):
                png = root / f"{second:.2f}.png"
                build.run(
                    ["ffmpeg", "-nostdin", "-v", "error", "-ss", str(second), "-i",
                     captioned, "-frames:v", "1", png], log=log,
                )
                with Image.open(png) as frame:
                    luminance = frame.convert("L")
                    self.assertLess(luminance.crop((0, 0, 854, 384)).getextrema()[1], 50)
                    self.assertEqual(luminance.crop((0, 384, 854, 480)).getextrema()[1] > 200,
                                     has_caption)

    def test_caption_schedule_can_select_more_than_eighty_cues(self):
        with TemporaryDirectory(prefix="th-test-") as directory:
            root = Path(directory)
            raw, captioned, log = root / "raw.mp4", root / "cc.mp4", root / "test.log"
            size = (320, 180)
            count, interval = 82, 36
            frames = count * interval
            cues = [
                {"start": (i * interval + 3) / build.FPS,
                 "end": (i * interval + 33) / build.FPS,
                 "lines": [f"Caption {i + 1}"]}
                for i in range(count)
            ]
            build.run(
                ["ffmpeg", "-nostdin", "-v", "error", "-f", "lavfi", "-i",
                 f"color=c=#101820:s=320x180:r={build.FPS}:d={frames / build.FPS}",
                 "-f", "lavfi", "-i", "anullsrc=r=48000:cl=mono", "-shortest",
                 "-c:v", "libx264", "-preset", "ultrafast", "-c:a", "aac", raw], log=log
            )
            build.burn_captions(raw, captioned, cues, frames, size, log)
            with patch.object(build, "BUILD", root):
                self.assertEqual(
                    build.verify_burned_captions(raw, captioned, cues, frames),
                    {"cue_midpoints": count, "blank_gap_midpoints": count + 1},
                )


if __name__ == "__main__":
    unittest.main()
