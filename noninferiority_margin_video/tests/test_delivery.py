"""Regression tests for publishing and verifying a complete local video delivery."""

import os
from pathlib import Path
import shutil
import sys
from tempfile import TemporaryDirectory
from types import SimpleNamespace
import unittest
from unittest.mock import patch

import numpy as np

from scripts import build


@unittest.skipUnless(shutil.which("ffmpeg") and shutil.which("ffprobe"), "ffmpeg tools are unavailable")
class DeliveryTests(unittest.TestCase):
    def setUp(self):
        directory = self.enterContext(TemporaryDirectory(prefix="ni-delivery-"))
        root = Path(directory)
        project, products = root / "project", root / "build-alias"
        project.mkdir()
        (root / "products").mkdir()
        # The successful generation must survive cleanup even when its public root is an alias.
        products.symlink_to("products", target_is_directory=True)
        for name in ("pyproject.toml", "uv.lock"):
            (project / name).symlink_to(build.ROOT / name)
        self.enterContext(patch.multiple(build, ROOT=project, BUILD=products, CHAPTERS=("03",)))
        build.write_json(project / "chapters.json", [{"id": "03", "scene": "NI03", "title": "Upper limit"}])
        self.scene = project / "src" / "scene.py"
        build.write_text(self.scene, "# Original picture source\n")
        self.args = SimpleNamespace(recordings=root / "recordings", voice="test", rate=137, tempo=1.0)
        time = np.arange(round(1.5 * build.SAMPLE_RATE)) / build.SAMPLE_RATE
        sweep = 12000 * np.sin(2 * np.pi * (320 * time + 180 * time**2))
        build.write_wave(self.args.recordings / "03" / "reading-01.wav", sweep.astype("<i2").tobytes())
        self.raw = build.raw_video("03", "preview")
        self.stamp = self.raw.with_suffix(".json")
        self.out = products / "preview"
        self.store = products / "assembly" / "preview"
        self.receipt = products / "assembly" / "preview.json"
        self.metadata = products / "assembly" / "preview-chapters.ffmeta"
        self.make_audio("First estimate.")
        self.make_picture("#101820")

    def make_audio(self, words):
        build.write_json(build.ROOT / "narration" / "03.json",
                         {"title": "Upper limit", "beats": [{"id": "reading", "cues": [words]}]})
        build.build_audio("03", self.args)

    def make_picture(self, color):
        self.raw.parent.mkdir(parents=True, exist_ok=True)
        frames = build.timing("03")["frames"]
        build.run(["ffmpeg", "-nostdin", "-y", "-v", "error", "-f", "lavfi", "-i",
                   f"color=c={color}:s=854x480:r=30", "-frames:v", frames, "-c:v", "libx264",
                   "-video_track_timescale", "90000", self.raw])
        build.write_json(self.stamp, {"source": build.render_source("03", "preview"),
                                      "picture_sha256": build.sha256(self.raw), "frames": frames})

    def snapshot(self):
        files = {path.relative_to(self.out): build.sha256(path) for path in self.out.rglob("*") if path.is_file()}
        return files, build.sha256(self.receipt), build.sha256(self.metadata)

    def reject_verify(self, reason):
        before = self.snapshot()
        for decode in (False, True):
            with self.subTest(reason=reason, decode=decode), self.assertRaisesRegex(ValueError, reason):
                build.verify("preview", decode=decode)
            self.assertEqual(self.snapshot(), before)

    def test_verify_binds_source_stamp_and_picture_to_the_assembled_edition(self):
        build.assemble("preview", verify_output=True)
        receipt = self.receipt.resolve()
        original = build.read_json(receipt)
        expected = {"chapter": "03", "source": build.render_source("03", "preview"),
                    "picture_sha256": build.sha256(self.raw)}
        self.assertEqual(original["chapter_renders"], [expected])
        legacy = dict(original)
        del legacy["chapter_renders"]
        build.write_json(receipt, legacy)
        self.reject_verify("Legacy.*[Rr]eassemble")
        build.write_json(receipt, original)

        stamp = self.stamp.read_bytes()
        moved_picture = self.raw.rename(self.raw.with_suffix(".saved.mp4"))
        self.reject_verify("missing or stale")
        moved_picture.rename(self.raw)
        self.stamp.unlink()
        self.reject_verify("missing or stale")
        build.write_json(self.stamp, {"source": expected["source"]})
        self.reject_verify("missing or stale")
        with self.assertRaisesRegex(ValueError, "missing or stale"):
            build.assemble("preview")
        self.stamp.write_bytes(stamp)
        with patch.dict(os.environ, {"NI_FONT": "Changed test font"}):
            self.reject_verify("missing or stale")
        self.make_picture("#253040")
        current_stamp = self.stamp.read_bytes()
        self.stamp.write_bytes(stamp)
        self.reject_verify("missing or stale")
        with self.assertRaisesRegex(ValueError, "missing or stale"):
            build.assemble("preview")
        self.stamp.write_bytes(current_stamp)
        self.reject_verify("inputs differ.*[Rr]eassemble")
        build.write_text(self.scene, "# Revised picture source\n")
        self.reject_verify("missing or stale")
        self.make_picture("#101820")
        self.assertEqual(build.sha256(self.raw), expected["picture_sha256"])
        self.reject_verify("inputs differ.*[Rr]eassemble")
        build.assemble("preview", verify_output=True, decode=True)
        self.assertEqual(build.read_json(self.receipt)["chapter_renders"], [
            {"chapter": "03", "source": build.render_source("03", "preview"),
             "picture_sha256": build.sha256(self.raw)}])

    def test_failed_standalone_verification_keeps_earlier_report_and_checksums(self):
        build.assemble("preview", verify_output=True)
        before = self.snapshot()
        # Full decode would produce a different report even for the same two movies.
        with patch.object(build, "write_checksums", side_effect=OSError("checksum write failed")):
            with self.assertRaisesRegex(OSError, "checksum write failed"):
                build.verify("preview", decode=True)
        self.assertEqual(self.snapshot(), before)
        build.verify("preview", decode=True)
        files, receipt, metadata = self.snapshot()
        self.assertNotEqual(before[0][Path("verification.json")], files[Path("verification.json")])
        self.assertNotEqual(before[0][Path("SHA256SUMS")], files[Path("SHA256SUMS")])
        self.assertEqual((receipt, metadata), before[1:])
        for name in (f"{build.NAME}.mp4", f"{build.NAME}.captioned.mp4"):
            self.assertEqual(files[Path(name)], before[0][Path(name)])

    def test_failed_assembly_and_legacy_cutover_preserve_package_until_retry(self):
        build.assemble("preview", verify_output=True)
        # Recreate a previous-version public directory and regular metadata files.
        previous = self.out.parent / "previous"
        shutil.copytree(self.out, previous)
        self.out.unlink()
        previous.rename(self.out)
        for path in (self.receipt, self.metadata):
            contents = path.read_bytes()
            path.unlink()
            path.write_bytes(contents)
        shutil.rmtree(self.store)
        build.render_video("03", "preview")
        clip = self.out / "NI03.mp4"
        build.write_text(self.out / "evidence" / "review.txt", "Inspection of the first edition.\n")
        build.write_text(self.out.parent / "note.txt", "Independent note.\n")
        (self.out / "note.txt").symlink_to("../note.txt")
        build.write_checksums(self.out, standalone_previews=True)
        self.assertNotIn("NI03.mp4", (self.out / "SHA256SUMS").read_text())
        before = self.snapshot()

        self.make_audio("Revised estimate.")
        self.make_picture("#293544")
        wav = build.BUILD / "audio" / "03.wav"
        original_pcm = wav.read_bytes()
        wav.write_bytes(original_pcm[:-1] + bytes([original_pcm[-1] ^ 1]))
        with self.assertRaisesRegex(ValueError, "PCM changed"):
            build.assemble("preview", verify_output=True)
        self.assertEqual(self.snapshot(), before)
        wav.write_bytes(original_pcm)
        for stage in ("mux", "burn_captions", "verify_files"):
            with self.subTest(stage=stage), patch.object(build, stage, side_effect=RuntimeError(stage)):
                with self.assertRaisesRegex(RuntimeError, stage):
                    self.full_build()
                self.assertEqual(self.snapshot(), before)

        replace_link = build.replace_link

        def fail_cutover(path, target):
            if path == self.store / "current" and target.name.startswith("edition-"):
                raise OSError("active link rename failed")
            return replace_link(path, target)

        with patch.object(build, "replace_link", side_effect=fail_cutover):
            with self.assertRaisesRegex(OSError, "active link rename failed"):
                self.full_build()
        self.assertEqual(self.snapshot(), before)
        self.assertTrue(all(not path.is_symlink() for path in (self.out, self.receipt, self.metadata)))
        self.assertEqual((self.out / "note.txt").readlink(), Path("../note.txt"))
        build.assemble("preview", verify_output=True, decode=True)
        self.assertTrue(all(path.is_symlink() for path in (self.out, self.receipt, self.metadata)))
        files, receipt, chapter_metadata = self.snapshot()
        for name in (f"{build.NAME}.mp4", f"{build.NAME}.captioned.mp4", f"{build.NAME}.srt",
                     f"{build.NAME}.vtt", "transcript.md", "verification.json", "SHA256SUMS"):
            self.assertNotEqual(files[Path(name)], before[0][Path(name)], name)
        self.assertNotEqual(receipt, before[1])
        self.assertIn("Revised estimate.", (self.out / "transcript.md").read_text())
        self.assertEqual(len(list(self.store.glob("legacy-*/files/evidence/review.txt"))), 1)
        self.assertFalse((self.out / "evidence" / "review.txt").exists())
        self.assertEqual(files[Path("note.txt")], before[0][Path("note.txt")])
        self.assertEqual(build.sha256(clip), before[0][Path("NI03.mp4")])
        os.utime(clip, (1, 1))
        build.render_video("03", "preview")
        after_render = self.snapshot()
        self.assertNotEqual(build.sha256(clip), files[Path("NI03.mp4")])
        after_render[0].pop(Path("NI03.mp4"))
        files.pop(Path("NI03.mp4"))
        self.assertEqual(after_render, (files, receipt, chapter_metadata))

    def test_first_publish_restores_absent_paths_after_metadata_link_failure(self):
        replace_link = build.replace_link

        def fail_metadata(path, target):
            if path == self.metadata:
                raise OSError("chapter metadata link failed")
            return replace_link(path, target)

        with patch.object(build, "replace_link", side_effect=fail_metadata):
            with self.assertRaisesRegex(OSError, "chapter metadata link failed"):
                build.assemble("preview")
        for path in (self.out, self.receipt, self.metadata, self.store / "current"):
            self.assertFalse(os.path.lexists(path), path)
        self.assertEqual(list(self.store.iterdir()), [])
        self.full_build()
        for path in (self.receipt, self.metadata, self.out / "NI03.mp4", self.out / "verification.json"):
            self.assertTrue(path.is_file(), path)
        self.assertEqual(len(build.read_json(self.out / "verification.json")["decoded"]), 2)

    def test_retired_standalone_clip_stays_in_the_prior_preview(self):
        self.full_build()
        prior = self.out.resolve()
        shutil.copy2(prior / "NI03.mp4", prior / "NI07.mp4")
        build.write_text(prior / "review-note.txt", "Independent review note.\n")
        self.full_build()
        self.assertNotEqual(prior, self.out.resolve())
        self.assertTrue((prior / "NI07.mp4").is_file())
        self.assertFalse((self.out / "NI07.mp4").exists())
        self.assertTrue((self.out / "NI03.mp4").is_file())
        self.assertTrue((self.out / "review-note.txt").is_file())

    def full_build(self):
        argv = ["ni", "build", "--quality", "preview", "--jobs", "1", "--voice", self.args.voice,
                "--tempo", str(self.args.tempo), "--recordings", str(self.args.recordings), "--decode"]
        with patch.object(sys, "argv", argv):
            build.cli()
