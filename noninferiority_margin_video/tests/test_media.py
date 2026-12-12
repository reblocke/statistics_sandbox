"""Audio clock, caption bounds, and ordered movie assembly tests."""

from array import array
import os
from pathlib import Path
import shutil
from tempfile import TemporaryDirectory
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

    def test_does_not_break_single_long_word(self):
        with self.assertRaises(ValueError):
            build.wrap("Z" * 60)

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

    def test_manifest_has_ten_ordered_scenes(self):
        self.assertEqual([scene["id"] for scene in build.manifest()], list(build.CHAPTERS))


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

    @unittest.skipUnless(os.name == "posix", "local say wrapper uses a POSIX lock")
    def test_say_retries_silence_and_reports_the_phrase(self):
        phrase = b"The margin remains five points."
        quiet = build.silence(0.25)
        voiced = array("h", [650, -650] * 480).tobytes()
        for outcomes, recovered in (([quiet, voiced], True), ([quiet] * 3, False)):
            with self.subTest(recovered=recovered), TemporaryDirectory() as directory:
                root = Path(directory)
                destination = root / "ni-02-test" / "phrase.wav"
                samples = iter(outcomes)

                def backend(*args, **kwargs):
                    build.write_wave(destination, next(samples))

                with (patch.object(build, "BUILD", root), patch.object(build, "sleep"),
                      patch.object(build.subprocess, "run", side_effect=backend) as calls):
                    if recovered:
                        build.run(["say", "-o", destination], input_data=phrase)
                    else:
                        with self.assertRaisesRegex(RuntimeError, "NI-02.*five points.*3 requests"):
                            build.run(["say", "-o", destination], input_data=phrase)
                self.assertEqual(calls.call_count, len(outcomes))
                log = (root / "logs" / "audio-02.log").read_text()
                self.assertIn(phrase.decode(), log)
                self.assertIn("silent audio", log)
                self.assertEqual("Recovered on retry." in log, recovered)


@unittest.skipUnless(shutil.which("ffmpeg") and shutil.which("ffprobe"), "ffmpeg tools are unavailable")
class MediaIntegrationTests(unittest.TestCase):
    def test_real_burn_keeps_caption_inside_the_timed_lower_band(self):
        with TemporaryDirectory(prefix="ni-test-") as directory:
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


if __name__ == "__main__":
    unittest.main()
