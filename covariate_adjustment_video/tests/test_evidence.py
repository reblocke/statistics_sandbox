"""Regression checks for the historical review in a checkout without generated media."""

import hashlib
import json
from pathlib import Path
import re
import unittest
from urllib.parse import urlsplit


PROJECT = Path(__file__).resolve().parents[1]
EVIDENCE = PROJECT / "evidence" / "6acde80"


def read_json(name):
    return json.loads((EVIDENCE / name).read_text(encoding="utf-8"))


def checksums(name):
    rows = (EVIDENCE / name).read_text(encoding="utf-8").splitlines()
    return {path: digest for digest, path in (row.split("  ", 1) for row in rows)}


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


class ReviewedFilmEvidence(unittest.TestCase):
    def test_recorded_files_and_review_identify_the_same_mp4s_and_narration(self):
        archived = checksums("evidence.sha256")
        files = {p.relative_to(EVIDENCE).as_posix() for p in EVIDENCE.rglob("*") if p.is_file()}
        self.assertEqual(set(archived), files - {"evidence.sha256", "README.md"})
        for name, expected in archived.items():
            with self.subTest(name=name):
                self.assertEqual(digest(EVIDENCE / name), expected)
        delivery = checksums("delivery.sha256")
        release = read_json("release.json")
        self.assertEqual(delivery["covariate-adjustment.mp4"], release["clean_mp4_sha256"])
        self.assertEqual(checksums("paced-master.sha256")["covariate-adjustment.mp4"], release["clean_mp4_sha256"])
        self.assertEqual(delivery["covariate-adjustment.captioned.mp4"], release["captioned_mp4_sha256"])
        for name in ("chapters.json", "transcript.md", "covariate-adjustment.srt", "covariate-adjustment.vtt"):
            self.assertEqual(digest(EVIDENCE / name), delivery[name])
        report = read_json("verification-portable.json")
        asr = read_json("asr-delivered.json")
        track = "SHA256=" + release["aac_payload_sha256"]
        self.assertEqual(report["captioned_and_clean_audio_fingerprint"], track)
        self.assertEqual(asr["audio_fingerprint"], track)
        review = (EVIDENCE / "viewer/VIEWER-REVIEW.md").read_text(encoding="utf-8")
        self.assertIn(release["captioned_mp4_sha256"], review)
        self.assertIn(release["aac_payload_sha256"], review)
        playback = read_json("playback.json")
        self.assertEqual(playback["media_seconds"], release["duration_seconds"])
        self.assertEqual(playback["frames"], release["picture_frames"])
        self.assertEqual(playback["frames"], report["burned_caption_scan"]["frames_scanned"])
        self.assertEqual(read_json("viewer/final-all-cues.json")["cues"], release["spoken_cues"])
        self.assertEqual(report["cues"], release["spoken_cues"])

    def test_historical_report_links_resolve_without_the_build_directory(self):
        for doc in (PROJECT / "VERIFICATION.md", EVIDENCE / "README.md"):
            for link in re.findall(r"\[[^\]]*\]\(([^)]+)\)", doc.read_text(encoding="utf-8")):
                url = urlsplit(link)
                if url.scheme or not url.path:
                    continue
                target = (doc.parent / url.path).resolve()
                with self.subTest(document=doc.name, link=link):
                    self.assertFalse(target.is_relative_to(PROJECT / "build"))
                    self.assertTrue(target.is_file(), target)


if __name__ == "__main__":
    unittest.main()
