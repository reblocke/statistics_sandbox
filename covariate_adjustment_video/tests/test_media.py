"""Audio clock, caption bounds, and ordered movie assembly tests."""

from array import array
from contextlib import redirect_stdout
from io import StringIO
from math import pi, sin
from pathlib import Path
import shutil
from tempfile import TemporaryDirectory
from types import SimpleNamespace
import unittest
from unittest.mock import patch
import wave

from PIL import Image

from scripts import build


def voiced_signal(seconds):
    samples = array("h")
    for i in range(round(seconds * build.SAMPLE_RATE)):
        t = i / build.SAMPLE_RATE
        samples.append(round(6200 * sin(2 * pi * (180 * t + 207 * t * t))))
    return samples.tobytes()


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

    def test_wrap_keeps_statistical_name_and_spoken_decimal_readable(self):
        self.assertEqual(
            build.wrap("The unadjusted standard deviation is zero point six five."),
            ["The unadjusted standard deviation", "is zero point six five."],
        )
        self.assertEqual(
            build.wrap("With adjustment, it falls to zero point one eight grams per deciliter."),
            ["With adjustment, it falls to", "zero point one eight grams per deciliter."],
        )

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

    def test_manifest_has_seven_ordered_scenes(self):
        self.assertEqual(build.CHAPTERS, tuple(f"{num:02d}" for num in range(1, 8)))
        self.assertEqual([item["scene"] for item in build.manifest()], [f"CA{n}" for n in build.CHAPTERS])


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


@unittest.skipUnless(shutil.which("ffmpeg") and shutil.which("ffprobe"), "ffmpeg tools are unavailable")
class MediaIntegrationTests(unittest.TestCase):
    def test_audio_cache_regenerates_damaged_wav_and_legacy_receipts(self):
        with TemporaryDirectory(prefix="ca-cache-") as directory:
            root = Path(directory)
            recorded = root / "recordings"
            build.write_wave(recorded / "01" / "intro-01.wav", voiced_signal(1.4))
            args = SimpleNamespace(voice="test", rate=137, tempo=0.84, recordings=recorded)
            build.write_json(root / "narration" / "01.json",
                             {"title": "Forecast", "beats": [{"id": "intro", "cues": ["Start with the forecast."]}]})
            with patch.multiple(build, ROOT=root, BUILD=root / "build"):
                with redirect_stdout(StringIO()):
                    original = build.build_audio("01", args)
                wav = build.BUILD / "audio" / "01.wav"
                receipt = build.BUILD / "timing" / "01.json"
                data = wav.read_bytes()
                self.assertEqual(original["wav_sha256"], build.file_sha256(wav))
                with redirect_stdout(StringIO()) as log:
                    self.assertEqual(build.build_audio("01", args), original)
                self.assertIn("audio cache hit", log.getvalue())
                for damage in ("short file", "same length", "wrong sample rate", "missing digest"):
                    with self.subTest(damage=damage):
                        if damage == "short file":
                            wav.write_bytes(data[:len(data) // 2])
                        elif damage == "same length":
                            wav.write_bytes(data[:1000] + bytes([data[1000] ^ 1]) + data[1001:])
                        elif damage == "wrong sample rate":
                            with wave.open(str(wav), "wb") as stream:
                                stream.setparams((1, 2, 44100, 0, "NONE", ""))
                                stream.writeframes(data[44:])
                        else:
                            build.write_json(receipt, {k: v for k, v in original.items() if k != "wav_sha256"})
                        self.assertFalse(build.audio_matches_receipt(wav, build.read_json(receipt)))
                        with redirect_stdout(StringIO()) as log:
                            rebuilt = build.build_audio("01", args)
                        self.assertNotIn("audio cache hit", log.getvalue())
                        self.assertEqual(rebuilt["wav_sha256"], original["wav_sha256"])
                        self.assertEqual(wav.read_bytes(), data)

    def test_real_burn_keeps_caption_inside_the_timed_lower_band(self):
        with TemporaryDirectory(prefix="ca-test-") as directory:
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


@unittest.skipUnless(shutil.which("ffmpeg") and shutil.which("ffprobe"), "ffmpeg tools are unavailable")
class DeliveryVerificationTests(unittest.TestCase):
    def setUp(self):
        directory = TemporaryDirectory(prefix="ca-verify-")
        self.addCleanup(directory.cleanup)
        root = Path(directory.name)
        scratch = root / "build"
        size = (854, 480)
        change = patch.multiple(build, ROOT=root, BUILD=scratch, OUT=scratch / "deliverables",
                                SIZES={"preview": size, "final": size})
        change.start()
        self.addCleanup(change.stop)
        title = "A captioned experiment"
        text = "One test caption."
        frames = 60
        build.write_json(root / "chapters.json", [{"id": "01", "scene": "CA01", "title": title}])
        build.write_json(root / "narration" / "01.json",
                         {"title": title, "beats": [{"id": "test", "cues": [text]}]})
        wav = scratch / "audio" / "01.wav"
        build.write_wave(wav, build.silence(0.3) + voiced_signal(1.3) + build.silence(0.4))
        cue = {"start": 0.3, "end": 1.6, "speech_start": 0.3, "speech_end": 1.6,
               "lines": [text], "text": text}
        receipt = {"title": title, "chapter": "01", "duration": 2.0, "frames": frames,
                   "backend": "test tone", "wav_sha256": build.file_sha256(wav),
                   "beats": [{"id": "test", "start": 0, "end": 2.0, "cues": [cue]}]}
        build.write_json(scratch / "timing" / "01.json", receipt)
        metadata = build.write_sidecars([receipt], [cue])
        self.clean = build.OUT / f"{build.NAME}.mp4"
        self.captioned = build.OUT / f"{build.NAME}.captioned.mp4"
        log = scratch / "ffmpeg.log"
        build.run(["ffmpeg", "-nostdin", "-v", "error", "-f", "lavfi", "-i",
                   "color=c=#101820:s=854x480:r=30:d=2", "-i", wav, "-i", metadata,
                   "-map", "0:v", "-map", "1:a", "-map_metadata", "2", "-map_chapters", "2",
                   "-c:v", "libx264", "-c:a", "aac", self.clean], log=log)
        build.burn_captions(self.clean, self.captioned, [cue], frames, size, log)

    def test_verifies_complete_burn_and_rejects_clean_copy_in_both_modes(self):
        with redirect_stdout(StringIO()):
            build.verify(decode=True)
        report = build.read_json(build.OUT / "verification.json")
        self.assertEqual(report["burned_caption_scan"]["frames_scanned"], 60)
        self.assertEqual(report["burned_caption_scan"]["cues_checked"], 1)
        manifest = build.OUT / "SHA256SUMS"
        checksums = manifest.read_bytes()
        self.assertEqual(len(checksums.splitlines()), 8)
        shutil.copyfile(self.clean, self.captioned)
        for decode in (False, True):
            with self.subTest(decode=decode):
                with self.assertRaisesRegex(ValueError, "possible_missing_captions"):
                    build.verify(decode=decode)
                self.assertEqual(manifest.read_bytes(), checksums)

    def test_missing_and_stale_indexes_fail_before_certification(self):
        for name in ("chapters.md", "chapters.json"):
            path = build.OUT / name
            original = path.read_text()
            with self.subTest(name=name):
                path.unlink()
                with self.assertRaisesRegex(ValueError, name):
                    build.verify()
                path.write_text(original.replace("A captioned experiment", "Stale chapter title"))
                with self.assertRaisesRegex(ValueError, name):
                    build.verify(decode=True)
                self.assertFalse((build.OUT / "verification.json").exists())
                self.assertFalse((build.OUT / "SHA256SUMS").exists())
                path.write_text(original)


if __name__ == "__main__":
    unittest.main()
