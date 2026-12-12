"""Audio clock, caption bounds, and ordered movie assembly tests."""

from array import array
from fractions import Fraction
import os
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

    def test_manifest_uses_the_six_chapters_in_viewing_order(self):
        self.assertEqual(build.CHAPTERS, ("03", "06", "04", "07", "05", "10"))
        self.assertEqual([scene["scene"] for scene in build.manifest()], [f"NI{c}" for c in build.CHAPTERS])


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
    def test_frame_adjustments_preserve_time_and_pictures_in_both_chapter_orders(self):
        import av
        import numpy as np

        with TemporaryDirectory(prefix="ni-clock-") as directory:
            root = Path(directory)
            log = root / "mux.log"
            width, height = 128, 96
            tracks, values = {}, {}
            for count in (29, 30, 31):
                source = root / f"source-{count}.mp4"
                levels = [32 + 5 * i for i in range(count)]
                if count == 30:
                    levels.reverse()
                pixels = b"".join(bytes([level]) * (width * height) for level in levels)
                build.run(["ffmpeg", "-nostdin", "-v", "error", "-f", "rawvideo", "-pixel_format", "gray",
                           "-video_size", f"{width}x{height}", "-framerate", "30", "-i", "-",
                           "-c:v", "libx264", "-bf", "3", "-x264-params", "b-adapt=0:scenecut=0",
                           "-pix_fmt", "yuv420p", "-video_track_timescale", "90000", source], input_data=pixels)
                self.assertGreater(build.video_parameters(source)["has_b_frames"], 0)
                tracks[count] = root / f"ready-{count}.mp4"
                actual = build.finish_picture(source, tracks[count], 30, (width, height), log)
                self.assertEqual(actual, count)
                self.assertEqual(build.video_parameters(tracks[count])["time_base"], "1/90000")
                values[count] = (levels + [levels[-1]])[:30]
            wav = root / "audio.wav"
            build.run(["ffmpeg", "-v", "error", "-f", "lavfi", "-i",
                       "sine=frequency=440:sample_rate=48000:duration=2", wav])
            for order in ((29, 30), (30, 29), (31, 30), (30, 31)):
                with self.subTest(chapters=order):
                    table = root / "picture.ffconcat"
                    build.write_text(table, "ffconcat version 1.0\n" + "".join(
                        build.concat_entry(tracks[n]) + "duration 1.000000000\n" for n in order))
                    out = root / "joined.mp4"
                    build.mux(["-f", "concat", "-safe", "0", "-i", table, "-i", wav], out,
                              build.audio_filters(60), logs=log)
                    streams = {s["codec_type"]: s for s in build.probe(out)["streams"]}
                    self.assertEqual(float(streams["video"]["duration"]), 2)
                    self.assertEqual(float(streams["audio"]["duration"]), 2)
                    with av.open(str(out)) as movie:
                        decoded = [(f.pts * f.time_base, f.to_ndarray(format="gray").mean())
                                   for f in movie.decode(video=0)]
                    self.assertEqual([t for t, _ in decoded], [Fraction(i, 30) for i in range(60)])
                    expected = values[order[0]] + values[order[1]]
                    np.testing.assert_allclose([level for _, level in decoded], expected, rtol=0, atol=2)

    def test_authored_timing_and_burned_captions_through_assembly_and_verification(self):
        import numpy as np

        with TemporaryDirectory(prefix="ni-delivery-") as directory:
            root = Path(directory)
            project = root / "project"
            products = root / "products"
            for name in ("pyproject.toml", "uv.lock"):
                project.mkdir(exist_ok=True)
                (project / name).symlink_to(build.ROOT / name)
            chapter = "03"
            title = "Upper limit"
            build.write_json(project / "chapters.json", [{"id": chapter, "title": title, "scene": "NI03"}])
            words = ["First estimate.", "The lower end.", "The upper end.", "Read the interval."]
            script = {"title": title, "beats": [{"id": "reading", "cues": words}]}
            source = project / "narration" / "03.json"
            build.write_json(source, script)
            rate = build.SAMPLE_RATE
            time = np.arange(round(1.2 * rate)) / rate
            for i in range(1, len(words) + 1):
                # Distinct frequency sweeps exercise alignment without a platform speech backend.
                waveform = 12000 * np.sin(2 * np.pi * ((240 + 80 * i) * time + 400 * time**2))
                recording = root / "recordings" / chapter / f"reading-{i:02d}.wav"
                build.write_wave(recording, waveform.astype("<i2").tobytes())
            args = SimpleNamespace(recordings=root / "recordings", voice="test", rate=137, tempo=0.84)
            with patch.object(build, "ROOT", project), patch.object(build, "BUILD", products):
                receipt = build.build_audio(chapter, args)
                self.assertEqual(receipt["author_script_sha256"], build.sha256(source))
                stamp = products / "timing" / "03.json"
                # Receipts from an earlier version lack the independent authored-script hash.
                receipt.pop("author_script_sha256")
                build.write_json(stamp, receipt)
                for command in (build.assemble, build.verify):
                    with self.assertRaisesRegex(ValueError, "timing is stale"):
                        command("preview")
                self.assertIn("author_script_sha256", build.build_audio(chapter, args))
                script["beats"][0]["pauses"] = {"1": 2.0}
                build.write_json(source, script)
                for command in (build.assemble, build.verify):
                    with self.assertRaisesRegex(ValueError, "timing is stale"):
                        command("preview")
                receipt = build.build_audio(chapter, args)
                cues = receipt["beats"][0]["cues"]
                self.assertGreaterEqual(cues[1]["speech_start"] - cues[0]["speech_end"], 2.0)
                picture = build.raw_video(chapter, "preview")
                picture.parent.mkdir(parents=True)
                build.run(["ffmpeg", "-nostdin", "-v", "error", "-f", "lavfi", "-i",
                           "color=c=#101820:s=854x480:r=30", "-frames:v", receipt["frames"],
                           "-c:v", "libx264", "-video_track_timescale", "90000", picture])
                build.write_json(picture.with_suffix(".json"), {"source": build.render_source(chapter, "preview"),
                                                                "picture_sha256": build.sha256(picture)})
                build.assemble("preview")
                delivery = products / "preview"
                for decode in (False, True):
                    build.verify("preview", decode=decode)
                    report = build.read_json(delivery / "verification.json")
                    self.assertEqual([c["text"] for c in report["all_cue_alignment"]], words)
                    self.assertTrue(all(c["full_correlation"] > 0.95 for c in report["all_cue_alignment"]))
                    visual = report["burned_caption_checks"]["cues"]
                    self.assertEqual(len(visual), len(words))
                    for cue, picture, audio in zip(cues, visual, report["all_cue_alignment"], strict=True):
                        self.assertEqual(picture["decoded_start_frame"], round(cue["start"] * build.FPS))
                        self.assertEqual(picture["decoded_end_frame_exclusive"], round(cue["end"] * build.FPS))
                        self.assertEqual(audio["burned_start_frame"], picture["decoded_start_frame"])
                        self.assertEqual(audio["burned_end_frame"], picture["decoded_end_frame_exclusive"])
                checksums = (delivery / "SHA256SUMS").read_bytes()
                clean = delivery / f"{build.NAME}.mp4"
                captioned = delivery / f"{build.NAME}.captioned.mp4"
                for index, offset, decode in ((1, -9, False), (0, 9, True)):
                    shifted = list(build.cue_list([receipt]))
                    for key in ("start", "end"):
                        shifted[index][key] += offset / build.FPS
                    build.burn_captions(clean, captioned, shifted, receipt["frames"], build.SIZES["preview"],
                                        products / "logs" / "shifted.log")
                    with self.assertRaisesRegex(ValueError, r"Burned caption differs for cue .*: decoded"):
                        build.verify("preview", decode=decode)
                    self.assertEqual((delivery / "SHA256SUMS").read_bytes(), checksums)
                shutil.copyfile(clean, captioned)
                for decode in (False, True):
                    with self.assertRaisesRegex(ValueError, "Burned caption differs"):
                        build.verify("preview", decode=decode)
                    self.assertEqual((delivery / "SHA256SUMS").read_bytes(), checksums)

    def test_decoded_transition_between_adjacent_captions(self):
        with TemporaryDirectory(prefix="ni-adjacent-") as directory:
            root = Path(directory)
            raw, captioned, log = root / "raw.mp4", root / "cc.mp4", root / "test.log"
            size = build.SIZES["preview"]
            build.run(["ffmpeg", "-nostdin", "-v", "error", "-f", "lavfi", "-i",
                       "color=c=#101820:s=854x480:r=30:d=4", "-f", "lavfi", "-i",
                       "sine=frequency=440:sample_rate=48000:duration=4", "-c:v", "libx264", "-c:a", "aac", raw])

            def cues_at(cut, second_text):
                return [{"start": start / 30, "end": end / 30, "text": text, "lines": [text]}
                        for start, end, text in ((16, cut, "The margin is 5 points."), (cut, 82, second_text))]

            expected = cues_at(49, "The margin is 3 points.")
            for cut in (49, 58):
                build.burn_captions(raw, captioned, cues_at(cut, expected[1]["text"]), 120, size, log)
                if cut == 49:
                    actual = build.verify_burned_captions(raw, captioned, expected, 120, size)["cues"]
                    self.assertEqual([(c["decoded_start_frame"], c["decoded_end_frame_exclusive"])
                                      for c in actual], [(16, 49), (49, 82)])
                else:
                    with self.assertRaisesRegex(ValueError, r"decoded \[16, 58\), expected \[16, 49\)"):
                        build.verify_burned_captions(raw, captioned, expected, 120, size)
            identical = cues_at(49, expected[0]["text"])
            build.burn_captions(raw, captioned, identical, 120, size, log)
            actual = build.verify_burned_captions(raw, captioned, identical, 120, size)["cues"]
            self.assertEqual([(c["decoded_start_frame"], c["decoded_end_frame_exclusive"])
                              for c in actual], [(16, None), (None, 82)])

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
