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
    def test_legacy_and_paired_authorship_validate_both_forms(self):
        self.assertEqual(build.authored_texts("Baseline."), ("Baseline.", "Baseline."))
        self.assertEqual(build.authored_texts({"spoken": "Plus one.", "caption": "+1."}), ("Plus one.", "+1."))
        for invalid in (None, {"spoken": "One."}, {"caption": "1."}, {"spoken": "", "caption": "1."},
                        {"spoken": "One.", "caption": " "}, {"spoken": "One.", "caption": "1.", "other": 1}):
            with self.subTest(cue=invalid), self.assertRaises(ValueError):
                build.authored_texts(invalid)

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

    def test_manifest_has_five_ordered_scenes(self):
        self.assertEqual(build.CHAPTERS, tuple(f"{num:02d}" for num in range(1, 6)))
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
    def test_recorded_speech_uses_caption_length_and_detects_a_stale_display_receipt(self):
        spoken = "The mean concentration was seven point seven five grams per deciliter at the beginning of the trial."
        pair = {"spoken": spoken, "caption": "Baseline mean: 7.75 g/dL."}
        with TemporaryDirectory(prefix="ca-paired-cue-") as directory:
            root = Path(directory)
            args = SimpleNamespace(voice="test", rate=190, tempo=1.04, recordings=root / "recordings")
            build.write_wave(args.recordings / "01/mean-01.wav", voiced_signal(1.5))
            script = {"title": "Baseline", "beats": [{"id": "mean", "cues": [pair]}]}
            build.write_json(root / "narration/01.json", script)
            with patch.multiple(build, ROOT=root, BUILD=root / "build"), redirect_stdout(StringIO()):
                receipt = build.build_audio("01", args)
                cue = receipt["beats"][0]["cues"][0]
                self.assertAlmostEqual(cue["speech_end"] - cue["speech_start"], 1.5, delta=0.02)
                self.assertEqual((cue["text"], build.caption_text(cue), cue["lines"]), (spoken, pair["caption"], [pair["caption"]]))
                build.check_frame_timing([receipt])
                self.assertIn(spoken, build.transcript_text([receipt]))
                self.assertIn(pair["caption"], build.subtitle(list(build.cue_list([receipt])), "vtt"))
                cue["caption"] = "A different baseline."
                build.write_json(build.BUILD / "timing/01.json", receipt)
                repaired = build.build_audio("01", args)
                self.assertEqual(repaired["beats"][0]["cues"][0]["caption"], pair["caption"])
                pair["caption"] = "Mean at baseline: 7.75 g/dL."
                build.write_json(root / "narration/01.json", script)
                revised = build.build_audio("01", args)
                self.assertNotEqual(revised["source"], repaired["source"])
                self.assertEqual(build.caption_text(revised["beats"][0]["cues"][0]), pair["caption"])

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
        change = patch.multiple(build, ROOT=root, BUILD=scratch, OUT=scratch / "deliverables", REQUIRED_CHAPTERS=1, MIN_RUNTIME_SECONDS=0,
                                SIZES={"preview": size, "final": size})
        change.start()
        self.addCleanup(change.stop)
        self.clean = build.OUT / f"{build.NAME}.mp4"
        self.captioned = build.OUT / f"{build.NAME}.captioned.mp4"
        raw = build.raw_video("01", "final")
        raw.parent.mkdir(parents=True)
        build.run(["ffmpeg", "-nostdin", "-v", "error", "-f", "lavfi", "-i",
                   "color=c=#101820:s=854x480:r=30:d=10.5", "-c:v", "libx264", raw])
        # The small encoded fixture takes the place of Manim's output.
        self.source = patch.object(build, "render_source", side_effect=lambda chapter, quality:
                                   build.file_sha256(build.BUILD / "timing" / f"{chapter}.json"))
        self.source.start()
        self.addCleanup(self.source.stop)
        self.prepare_chapter("A captioned experiment")

    def prepare_chapter(self, title):
        chapter = {"id": "01", "scene": "CA01", "title": title}
        groups = [("balanced", ["Means are equal.", "See four people."]), ("observed", ["We see the means."]),
                  ("forecast", ["Fix each guess."]), ("recenter", ["Now recenter A.", "Now recenter B."]),
                  ("spread", ["They are closer.", {"spoken": "Still plus one gram per deciliter.", "caption": "Still +1 g/dL."}])]
        build.write_json(build.ROOT / "chapters.json", [chapter])
        build.write_json(build.ROOT / "narration/01.json", {"title": title, "beats": [
            {"id": key, "cues": texts, "hold": 0.15} for key, texts in groups
        ]})
        for name in build.COMPANIONS:
            build.write_text(build.ROOT / name, f"{name} for {title}.")
        wav = build.BUILD / "audio/01.wav"
        voiced = voiced_signal(1.0)
        build.write_wave(wav, build.silence(0.15) + build.silence(0.25).join([voiced] * 8) + build.silence(0.6))
        beats = []
        next_onset = 0.15
        for key, texts in groups:
            beat_start = next_onset
            cues = []
            for item in texts:
                text, caption = build.authored_texts(item)
                cues.append({"text": text, "caption": caption, "lines": [caption], "start": next_onset, "speech_start": next_onset,
                             "end": next_onset + 1.0, "speech_end": next_onset + 1.0})
                next_onset += 1.25
            beats.append({"id": key, "start": beat_start, "end": next_onset, "cues": cues})
        beats[0]["start"] = 0.0
        beats[-1]["end"] = 10.5
        receipt = {"title": title, "chapter": "01", "duration": 10.5, "frames": 315,
                   "backend": "test tone", "wav_sha256": build.file_sha256(wav), "beats": beats}
        build.write_json(build.BUILD / "timing/01.json", receipt)
        raw = build.raw_video("01", "final")
        marks = build.render_marks("01", "final")
        times = [("equal-baseline-question", 0), ("equal-baseline-means", 0),
                 ("observed-arm-means", 2.75), ("raw-plus-one", 2.8), ("prespecified-forecast", 4.05),
                 ("treated-residuals", 5.3), ("control-residuals", 6.55), ("both-arms-recentered", 6.55),
                 ("within-arm-spread-contracts", 7.8), ("unchanged-plus-one", 9.05)]
        build.write_json(marks, [{"name": name, "time": when} for name, when in times])
        build.write_json(raw.with_suffix(".json"), {"source": build.render_source("01", "final"),
                         "video_sha256": build.file_sha256(raw), "marks_sha256": build.file_sha256(marks),
                         "frames": 315, "manim_frames": 315})

    def install(self, *, decode=False):
        with redirect_stdout(StringIO()):
            build.assemble(decode=decode)

    def installed_hashes(self):
        return {p.relative_to(build.OUT): build.file_sha256(p)
                for p in build.OUT.rglob("*") if p.is_file()}

    def test_verifies_complete_burn_and_rejects_clean_copy_in_both_modes(self):
        self.install()
        with redirect_stdout(StringIO()):
            build.verify(decode=True)
        report = build.read_json(build.OUT / "verification.json")
        self.assertEqual(report["burned_caption_scan"]["frames_scanned"], 315)
        self.assertEqual(report["burned_caption_scan"]["cues_checked"], 8)
        self.assertIn("Still plus one gram per deciliter.", (build.OUT / "transcript.md").read_text())
        for suffix in ("srt", "vtt"):
            subtitle = (build.OUT / f"{build.NAME}.{suffix}").read_text()
            self.assertIn("Still +1 g/dL.", subtitle)
            self.assertNotIn("Still plus one gram per deciliter.", subtitle)
        manifest = build.OUT / "SHA256SUMS"
        checksums = manifest.read_bytes()
        self.assertEqual(len(checksums.splitlines()), 10)
        shutil.copyfile(self.clean, self.captioned)
        for decode in (False, True):
            with self.subTest(decode=decode):
                with self.assertRaisesRegex(ValueError, "possible_missing_captions"):
                    build.verify(decode=decode)
                self.assertEqual(manifest.read_bytes(), checksums)

    def test_missing_and_stale_indexes_fail_before_certification(self):
        self.install()
        hashes = (build.OUT / "SHA256SUMS").read_bytes()
        report = (build.OUT / "verification.json").read_bytes()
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
                self.assertEqual((build.OUT / "verification.json").read_bytes(), report)
                self.assertEqual((build.OUT / "SHA256SUMS").read_bytes(), hashes)
                path.write_text(original)

    def test_caption_failure_preserves_installed_bundle_and_retry_replaces_it(self):
        self.install(decode=True)
        build.write_text(build.OUT / "local-notes.txt", "Keep these notes.")
        old = self.installed_hashes()
        self.prepare_chapter("A revised experiment")
        with patch.dict("os.environ", {"CA_CAPTION_FONT": str(build.ROOT / "missing.ttf")}):
            with self.assertRaisesRegex(ValueError, "CA_CAPTION_FONT"):
                self.install(decode=True)
        self.assertEqual(self.installed_hashes(), old)
        # The working narration and timing have already changed.
        with redirect_stdout(StringIO()):
            build.verify(decode=True)
        self.assertEqual(self.installed_hashes(), old)
        self.install(decode=True)
        new = self.installed_hashes()
        for path in (self.clean, self.captioned, build.OUT / "chapters.md", build.OUT / "transcript.md"):
            self.assertNotEqual(old[path.relative_to(build.OUT)], new[path.relative_to(build.OUT)])
        self.assertEqual((build.OUT / "local-notes.txt").read_text(), "Keep these notes.")
        editorial = build.read_json(build.OUT / "verification.json")["editorial_timing"]
        self.assertEqual(editorial["runtime_seconds"], 10.5)
        sequence = editorial["opening_sequence"]
        self.assertEqual(sequence["equal-baseline-question"]["reveal_seconds"], 0)
        self.assertEqual(sequence["unchanged-plus-one"], {
            "speech_start_seconds": 8.9, "speech_end_seconds": 9.9, "reveal_seconds": 9.05,
        })

    def test_standalone_verification_detects_missing_or_edited_companions(self):
        self.install()
        manifest = (build.OUT / "SHA256SUMS").read_bytes()
        for name in build.COMPANIONS:
            with self.subTest(name=name):
                path = build.OUT / name
                original = path.read_bytes()
                self.assertEqual(original, (build.ROOT / name).read_bytes())
                path.unlink()
                with self.assertRaisesRegex(ValueError, name):
                    build.verify()
                path.write_text("Changed after assembly.")
                with self.assertRaisesRegex(ValueError, "Companion documents"):
                    build.verify(decode=True)
                self.assertEqual((build.OUT / "SHA256SUMS").read_bytes(), manifest)
                path.write_bytes(original)

    def test_late_checksum_failure_does_not_install_partial_results(self):
        self.install()
        old = self.installed_hashes()
        real_write = build.write_text

        def fail_checksums(path, text):
            if path.name == "SHA256SUMS":
                self.assertTrue((path.parent / "verification.json").exists())
                raise OSError("simulated checksum write failure")
            real_write(path, text)

        with patch.object(build, "write_text", side_effect=fail_checksums):
            for action in (build.verify, build.assemble):
                with self.subTest(action=action.__name__):
                    with self.assertRaisesRegex(OSError, "checksum write"):
                        action(decode=True)
                    self.assertEqual(self.installed_hashes(), old)

    def test_standalone_assemble_rejects_damaged_picture_before_install(self):
        self.install()
        old = self.installed_hashes()
        build.raw_video("01", "final").write_bytes(b"truncated")
        with self.assertRaisesRegex(ValueError, "render --quality final 01"):
            self.install()
        self.assertEqual(self.installed_hashes(), old)

    def test_retained_marks_cannot_be_replaced_without_detection(self):
        self.install()
        saved = (build.OUT / "SHA256SUMS").read_bytes()
        marks = build.OUT / build.INPUTS / "marks" / build.render_marks("01", "final").name
        build.write_json(marks, [{"name": "adjusted-contrast", "time": 0}])
        with self.assertRaisesRegex(ValueError, "Retained verification inputs"):
            build.verify()
        self.assertEqual((build.OUT / "SHA256SUMS").read_bytes(), saved)


if __name__ == "__main__":
    unittest.main()
