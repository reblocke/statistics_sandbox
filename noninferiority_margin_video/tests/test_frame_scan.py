"""Exercise paired final-film scans and cue selection for individual chapter clips."""

from contextlib import redirect_stdout
from io import StringIO
import json
from pathlib import Path
import shutil
import sys
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

with patch.object(sys, "path", [str(Path(__file__).resolve().parents[1] / "scripts"), *sys.path]):
    import build
    import review_frames as review


class ScanInputsTests(unittest.TestCase):
    def test_chapter_templates_keep_cues_local_in_requested_order(self):
        with TemporaryDirectory() as directory, patch.object(review, "BUILD", Path(directory)):
            root = Path(directory)
            chapters = ("06", "03")
            for chapter, begin in zip(chapters, (.4, .2)):
                (root / f"clip-{chapter}.mp4").touch()
                (root / f"reference-{chapter}.mp4").touch()
                build.write_json(root / "timing" / f"{chapter}.json",
                                 {"beats": [{"cues": [{"start": begin, "end": begin + 1}]}]})
            inputs = list(review.scan_inputs(str(root / "clip-{chapter}.mp4"),
                                             str(root / "reference-{chapter}.mp4"),
                                             chapters, dict.fromkeys(chapters, 0)))
            self.assertEqual([(v.name, r.name, cues) for v, r, cues, _ in inputs], [
                ("clip-06.mp4", "reference-06.mp4", ((.4, 1.4),)),
                ("clip-03.mp4", "reference-03.mp4", ((.2, 1.2),)),
            ])
            with self.assertRaisesRegex(ValueError, "matching .*templates"):
                list(review.scan_inputs(str(root / "clip-{chapter}.mp4"), str(root / "reference-03.mp4"),
                                        chapters, dict.fromkeys(chapters, 0)))

    def test_missing_and_identical_references(self):
        with TemporaryDirectory() as directory:
            root = Path(directory)
            captioned = root / "trial.captioned.mp4"
            captioned.touch()
            with self.assertRaisesRegex(ValueError, "--clean-video"):
                review.clean_reference(captioned, None)
            alias = root / "other.mp4"
            alias.symlink_to(captioned)
            with self.assertRaisesRegex(ValueError, "same file"):
                review.clean_reference(captioned, alias)
            clean = root / "trial.mp4"
            clean.touch()
            self.assertTrue(review.clean_reference(alias, None).samefile(clean))
            with self.assertRaisesRegex(ValueError, "points to a captioned edition"):
                review.clean_reference(clean, captioned)
            self.assertIsNone(review.clean_reference(clean, None))


@unittest.skipUnless(shutil.which("ffmpeg") and shutil.which("ffprobe"), "ffmpeg tools are unavailable")
class FrameScanTests(unittest.TestCase):
    def test_default_explicit_and_renamed_pairs_scan_the_entire_film(self):
        with TemporaryDirectory() as directory:
            root = Path(directory).resolve()
            delivery = root / "deliverables"
            generation = root / "generations" / "final-1"
            generation.mkdir(parents=True)
            delivery.symlink_to(generation.relative_to(root), target_is_directory=True)
            clean = delivery / f"{review.NAME}.mp4"
            captioned = delivery / f"{review.NAME}.captioned.mp4"
            metadata = root / "chapters.ffmeta"
            chapters = ("03", "06")
            metadata.write_text(";FFMETADATA1\n" + "".join(
                f"[CHAPTER]\nTIMEBASE=1/30\nSTART={i*30}\nEND={(i+1)*30}\ntitle={ch}\n"
                for i, ch in enumerate(chapters)))
            build.run(["ffmpeg", "-v", "error", "-f", "lavfi", "-i",
                       "color=#101820:s=1920x1080:r=30:d=2,drawbox=x=80:y=80:w=300:h=100:c=white:t=fill",
                       "-f", "lavfi", "-i", "anullsrc=r=48000:cl=mono", "-i", metadata,
                       "-map", "0:v", "-map", "1:a", "-map_chapters", "2", "-t", "2",
                       "-c:v", "libx264", "-preset", "ultrafast", "-c:a", "aac", clean])
            cues = []
            for index, chapter in enumerate(chapters):
                cue = {"start": .2, "end": .7, "lines": [f"Trial result {chapter}."]}
                beat = {"id": "result", "start": 0, "cues": [cue]}
                build.write_json(root / "timing" / f"{chapter}.json",
                                 {"frames": 30, "duration": 1, "beats": [beat]})
                build.write_json(root / "marks" / f"{chapter}-1080p.json", [{"name": "result", "time": .2}])
                cues.append({**cue, "start": index + cue["start"], "end": index + cue["end"]})
            build.burn_captions(clean, captioned, cues, 60, build.SIZES["final"], root / "burn.log")
            custom = root / "renamed.mp4"
            custom_clean = root / "reference.mp4"
            shutil.copyfile(captioned, custom)
            shutil.copyfile(clean, custom_clean)

            def run(name, *args):
                out = root / name
                argv = ["review_frames.py", *map(str, args), "--scan", "--output", str(out)]
                with patch.object(sys, "argv", argv), redirect_stdout(StringIO()):
                    review.main()
                return json.loads((out / "sequence-scan.json").read_text())[0]

            with (patch.object(review, "BUILD", root), patch.object(review, "OUT", delivery),
                  patch.object(review, "CHAPTERS", chapters)):
                default = run("default", "03")
                explicit = run("explicit", "06", "--video", generation / captioned.name)
                renamed = run("custom", "06", "--video", custom, "--clean-video", custom_clean)
                self.assertEqual(default, explicit)
                self.assertEqual(default["video"], f"deliverables/{captioned.name}")
                self.assertEqual(default["clean_reference"], f"deliverables/{clean.name}")
                self.assertEqual(renamed["clean_reference"], "reference.mp4")
                self.assertEqual(renamed, {**default, "video": "renamed.mp4", "clean_reference": "reference.mp4"})
                self.assertTrue(all(default["checks_run"].values()))
                self.assertEqual((default["frames_scanned"], default["timed_cues_checked"]), (60, 2))
                self.assertFalse(any(value for key, value in default.items() if key.startswith("possible_")))

                general = run("unpaired", "06", "--video", custom)
                self.assertIsNone(general["possible_clean_content_in_caption_zone"])
                self.assertIsNone(general["possible_missing_captions"])
                self.assertEqual({key for key, ran in general["checks_run"].items() if ran}, {"blanks", "flashes"})
                clean_only = run("clean", "03", "--video", clean)
                self.assertTrue(clean_only["checks_run"]["clean_caption_zone"])
                self.assertEqual(clean_only["possible_clean_content_in_caption_zone"], [])


if __name__ == "__main__":
    unittest.main()
