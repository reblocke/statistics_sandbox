"""Check that each archived review identifies its exact local delivery."""

import hashlib
import json
from pathlib import Path
import re
import unittest
from urllib.parse import urlsplit


PROJECT = Path(__file__).resolve().parents[1]
EVIDENCE = PROJECT / "evidence" / "6acde80"
SIX = PROJECT / "evidence" / "six-chapter"


def read_json(name):
    return json.loads((EVIDENCE / name).read_text(encoding="utf-8"))


def checksums(name, directory=EVIDENCE):
    rows = (directory / name).read_text(encoding="utf-8").splitlines()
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

    def test_six_chapter_review_covers_the_same_installed_pictures_audio_and_sidecars(self):
        delivery = checksums("delivery.sha256", SIX)
        release = json.loads((SIX / "release.json").read_text())
        report = json.loads((SIX / "verification.json").read_text())
        playback = json.loads((SIX / "playback.json").read_text())
        envelopes = json.loads((SIX / "final-all-cues.json").read_text())
        asr = json.loads((SIX / "asr-delivered.json").read_text())
        clean, captioned = "covariate-adjustment.mp4", "covariate-adjustment.captioned.mp4"
        self.assertEqual(len(delivery), 10)
        for name in set(delivery) - {clean, captioned}:
            with self.subTest(name=name):
                self.assertEqual(digest(SIX / name), delivery[name])
        self.assertEqual(delivery[clean], release["clean_mp4_sha256"])
        self.assertEqual(delivery[clean], playback["movie_sha256"])
        self.assertEqual(delivery[captioned], release["captioned_mp4_sha256"])
        self.assertEqual(delivery[captioned], envelopes["captioned_mp4_sha256"])
        self.assertEqual(report["captioned_and_clean_audio_fingerprint"], asr["audio_fingerprint"])
        self.assertEqual(asr["audio_fingerprint"], "SHA256=" + release["aac_payload_sha256"])
        editorial = (SIX / "editorial.md").read_text()
        self.assertIn(delivery[captioned], editorial)
        self.assertIn(release["aac_payload_sha256"], editorial)
        self.assertEqual(playback["frames"], report["burned_caption_scan"]["frames_scanned"])
        self.assertEqual(envelopes["cues"], report["cues"])
        self.assertEqual(report["chapters"], len(asr["chapters"]))
        self.assertEqual(report["chapters"], 6)
        self.assertLessEqual(report["duration"], 405)
        opening = report["editorial_timing"]["opening_estimates"]
        self.assertEqual(set(opening), {"unadjusted", "adjusted"})
        for row in opening.values():
            self.assertLessEqual(row["reveal_seconds"], 5)
            self.assertLessEqual(row["speech_end_seconds"], 20)
        inventory = checksums("evidence.sha256", SIX)
        files = {p.relative_to(SIX).as_posix() for p in SIX.rglob("*") if p.is_file()}
        self.assertEqual(set(inventory), files - {"evidence.sha256"})
        for name, expected in inventory.items():
            with self.subTest(evidence=name):
                self.assertEqual(digest(SIX / name), expected)

    def test_report_links_resolve_without_the_build_directory(self):
        for doc in (PROJECT / "VERIFICATION.md", PROJECT / "VERIFICATION-8m05.md", EVIDENCE / "README.md"):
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
