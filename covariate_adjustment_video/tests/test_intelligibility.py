"""Exercise chapter selection and decoding with local synthetic audio."""

from contextlib import redirect_stderr, redirect_stdout
from copy import deepcopy
from io import StringIO
from pathlib import Path
import shutil
from tempfile import TemporaryDirectory
from types import SimpleNamespace
import unittest
from unittest.mock import patch

import numpy as np

from scripts import build, check_intelligibility as audit


class SpeechAuditTests(unittest.TestCase):
    def setUp(self):
        temporary = TemporaryDirectory(prefix="ca-speech-audit-")
        self.addCleanup(temporary.cleanup)
        self.root = Path(temporary.name)
        self.work = self.root / "build"
        self.out = self.work / "deliverables"
        self.out.mkdir(parents=True)
        dirs = patch.multiple(build, ROOT=self.root, BUILD=self.work, OUT=self.out)
        dirs.start()
        self.addCleanup(dirs.stop)

        self.manifest = [{"id": "01", "scene": "CA01", "title": "First"},
                         {"id": "02", "scene": "CA02", "title": "Second"}]
        build.write_json(self.root / "chapters.json", self.manifest)
        self.metadata = {"streams": [{"codec_type": "audio", "duration": "46.200000"}],
                         "chapters": [{"start_time": "0", "end_time": "44.2", "tags": {"title": "First"}},
                                      {"start_time": "44.2", "end_time": "46.2", "tags": {"title": "Second"}}]}
        self.weights = self.root / "weights.bin"
        self.weights.write_bytes(b"test weights")
        self.model = self.enterContext(patch.object(audit, "load_speech_model"))

    def write_receipt(self, root, **changes):
        receipt = {"chapter": "02", "title": "Second", "duration": 2.0,
                   "beats": [{"cues": [{"text": "Higher tone."}]}]}
        build.write_json(root / "timing/02.json", {**receipt, **changes})

    def assert_preflight_error(self, args, message):
        prior_report = self.work / "review" / ("asr-wav.json" if "--wav" in args else "asr-delivered.json")
        build.write_text(prior_report, "Previous successful audit")
        errors = StringIO()
        with redirect_stderr(errors), self.assertRaises(SystemExit) as error:
            audit.main([str(self.weights), *args])
        self.assertEqual(error.exception.code, 2)
        self.assertIn(message, errors.getvalue())
        self.model.assert_not_called()
        self.assertEqual(prior_report.read_text(), "Previous successful audit")

    def test_asr_uses_the_verbatim_voice_when_a_caption_has_numeric_shorthand(self):
        spoken = "The forecast difference is minus one gram per deciliter."
        self.write_receipt(self.work, beats=[{"cues": [{"text": spoken, "caption": "Forecast difference: −1 g/dL."}]}])
        with patch.object(build, "probe", return_value=self.metadata):
            chapter, = audit.audit_inputs(["02"], wav=False)
        self.assertEqual(chapter.authored, spoken)

    @unittest.skipUnless(shutil.which("ffmpeg") and shutil.which("ffprobe"), "ffmpeg tools are unavailable")
    def test_delivered_audio_uses_second_marker_when_first_receipt_is_absent(self):
        self.write_receipt(self.work)
        meta = self.root / "chapters.ffmeta"
        meta.write_text(";FFMETADATA1\n[CHAPTER]\nTIMEBASE=1/1000\nSTART=0\nEND=44200\ntitle=First\n"
                        "[CHAPTER]\nTIMEBASE=1/1000\nSTART=44200\nEND=46200\ntitle=Second\n")
        build.run(["ffmpeg", "-nostdin", "-v", "error", "-f", "lavfi", "-i",
                   "sine=frequency=220:sample_rate=16000:duration=44.2", "-f", "lavfi", "-i",
                   "sine=frequency=880:sample_rate=16000:duration=2", "-i", meta,
                   "-filter_complex", "[0:a][1:a]concat=n=2:v=0:a=1[voice]", "-map", "[voice]",
                   "-map_metadata", "2", "-map_chapters", "2", "-c:a", "aac", self.out / f"{build.NAME}.mp4"])
        self.model.return_value.transcribe.return_value = [SimpleNamespace(t0=0, t1=200, text="Higher tone.")]
        with redirect_stdout(StringIO()):
            audit.main([str(self.weights), "02"])
        samples, = self.model.return_value.transcribe.call_args.args
        self.assertEqual(len(samples), 2 * 16000)
        middle_second = samples[8000:24000]
        peak_hz = int(np.argmax(np.abs(np.fft.rfft(middle_second))))
        self.assertEqual(peak_hz, 880)
        report = build.read_json(self.work / "review/asr-delivered.json")
        self.assertTrue(report["audio_fingerprint"].startswith("SHA256="))
        row, = report["chapters"]
        self.assertEqual((row["chapter"], row["input_start_seconds"], row["input_end_seconds"]), ("02", 44.2, 46.2))

    def test_reports_all_missing_requested_receipts_before_probing_or_loading_whisper(self):
        with patch.object(build, "probe") as probe:
            self.assert_preflight_error([], "Missing timing receipts for CA-01, CA-02")
            self.assert_preflight_error(["02"], "Missing timing receipts for CA-02")
            self.assert_preflight_error(["02", "--wav"], "Missing timing receipts for CA-02")
            probe.assert_not_called()

    def test_invalid_movie_markers_fail_before_recognition(self):
        self.write_receipt(self.work)
        for title, changes in (("wrong title", {"tags": {"title": "First"}}),
                               ("negative duration", {"end_time": "42"}),
                               ("overlap", {"start_time": "40"}),
                               ("nonfinite", {"end_time": "nan"}),
                               ("beyond audio", {"end_time": "50"})):
            metadata = deepcopy(self.metadata)
            metadata["chapters"][1].update(changes)
            with self.subTest(title=title), patch.object(build, "probe", return_value=metadata):
                self.assert_preflight_error(["02"], "chapter marker")
        metadata = {**self.metadata, "chapters": self.metadata["chapters"][:1]}
        with patch.object(build, "probe", return_value=metadata):
            self.assert_preflight_error(["02"], "expected 2 chapter markers, found 1")

    def test_stale_selected_receipt_fails_before_recognition(self):
        with patch.object(build, "probe", return_value=self.metadata):
            self.write_receipt(self.work, chapter="01")
            self.assert_preflight_error(["02"], "does not match its chapter and title")
            self.write_receipt(self.work, duration=3.0)
            self.assert_preflight_error(["02"], "duration does not match the chapter marker")

    def test_delivered_snapshot_owns_receipts_and_wav_uses_working_clock(self):
        snapshot = self.out / ".verification-inputs"
        build.write_json(snapshot / "chapters.json", self.manifest)
        working = deepcopy(self.manifest)
        working[1]["title"] = "Working edit"
        build.write_json(self.root / "chapters.json", working)
        self.write_receipt(self.work, title="Working edit", duration=1.0)
        # Published audits must not fill a hole in the snapshot with a working receipt.
        self.assert_preflight_error(["02"], "Missing timing receipts for CA-02")
        self.write_receipt(snapshot)
        with patch.object(build, "probe", return_value=self.metadata):
            chapter, = audit.audit_inputs(["02"], wav=False)
        self.assertEqual((chapter.source.parent, chapter.start, chapter.end), (self.out, 44.2, 46.2))

        wav = self.work / "audio/02.wav"
        build.write_wave(wav, build.silence(1.0))
        with patch.object(build, "probe") as probe:
            chapter, = audit.audit_inputs([], wav=True)
            probe.assert_not_called()
        self.assertEqual((chapter.source, chapter.start, chapter.end), (wav, 0.0, 1.0))


if __name__ == "__main__":
    unittest.main()
