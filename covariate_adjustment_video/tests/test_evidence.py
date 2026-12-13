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
FIVE = PROJECT / "evidence" / "intuition-first"
SIGNPOSTED = PROJECT / "evidence" / "signposted"
BALANCED = PROJECT / "evidence" / "equal-baseline"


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

    def check_installed_release(self, directory):
        delivery = checksums("delivery.sha256", directory)
        release = json.loads((directory / "release.json").read_text())
        report = json.loads((directory / "verification.json").read_text())
        playback = json.loads((directory / "playback.json").read_text())
        envelopes = json.loads((directory / "final-all-cues.json").read_text())
        asr = json.loads((directory / "asr-delivered.json").read_text())
        clean, captioned = "covariate-adjustment.mp4", "covariate-adjustment.captioned.mp4"
        self.assertEqual(len(delivery), 10)
        for name in set(delivery) - {clean, captioned}:
            with self.subTest(name=name):
                self.assertEqual(digest(directory / name), delivery[name])
        self.assertEqual(delivery[clean], release["clean_mp4_sha256"])
        self.assertEqual(delivery[clean], playback["movie_sha256"])
        self.assertEqual(delivery[captioned], release["captioned_mp4_sha256"])
        self.assertEqual(delivery[captioned], envelopes["captioned_mp4_sha256"])
        self.assertEqual(report["captioned_and_clean_audio_fingerprint"], asr["audio_fingerprint"])
        self.assertEqual(asr["audio_fingerprint"], "SHA256=" + release["aac_payload_sha256"])
        editorial = (directory / "editorial.md").read_text()
        self.assertIn(delivery[captioned], editorial)
        self.assertIn(release["aac_payload_sha256"], editorial)
        self.assertEqual(playback["frames"], report["burned_caption_scan"]["frames_scanned"])
        self.assertEqual(envelopes["cues"], report["cues"])
        self.assertEqual(report["chapters"], len(asr["chapters"]))
        inventory = checksums("evidence.sha256", directory)
        files = {p.relative_to(directory).as_posix() for p in directory.rglob("*") if p.is_file()}
        self.assertEqual(set(inventory), files - {"evidence.sha256"})
        for name, expected in inventory.items():
            with self.subTest(evidence=name):
                self.assertEqual(digest(directory / name), expected)
        return report

    def test_six_chapter_review_covers_the_same_installed_pictures_audio_and_sidecars(self):
        report = self.check_installed_release(SIX)
        self.assertEqual(report["chapters"], 6)
        self.assertLessEqual(report["duration"], 405)
        opening = report["editorial_timing"]["opening_estimates"]
        self.assertEqual(set(opening), {"unadjusted", "adjusted"})
        for row in opening.values():
            self.assertLessEqual(row["reveal_seconds"], 5)
            self.assertLessEqual(row["speech_end_seconds"], 20)

    def check_five_sequence_opening(self, directory):
        report = self.check_installed_release(directory)
        self.assertEqual(report["chapters"], 5)
        self.assertLessEqual(report["duration"], 300)
        opening = report["editorial_timing"]["opening_sequence"]
        times = {name: mark["reveal_seconds"] for name, mark in opening.items()}
        self.assertEqual(times["observed-followup"], 0)
        self.assertLessEqual(times["baseline-and-followup"], 15)
        self.assertLess(times["treated-recentered"], times["control-recentered"])
        self.assertLess(times["both-arms-recentered"], times["residual-arm-means"])
        self.assertLess(times["residual-arm-means"], times["adjusted-contrast"])
        self.assertLessEqual(times["adjusted-contrast"], 55)
        self.assertLessEqual(opening["adjusted-contrast"]["speech_end_seconds"], 55)

    def test_archived_five_sequence_opening(self):
        self.check_five_sequence_opening(FIVE)

    def test_archived_signposted_release_and_questions(self):
        self.check_five_sequence_opening(SIGNPOSTED)
        release = json.loads((SIGNPOSTED / "release.json").read_text())
        archived = json.loads((FIVE / "release.json").read_text())
        self.assertEqual(release["preceding_duration_seconds"], archived["duration_seconds"])
        self.assertNotEqual(release["clean_mp4_sha256"], archived["clean_mp4_sha256"])
        learner_pilot = (SIGNPOSTED / "LEARNER-PILOT.md").read_text()
        for prompt in ("Why did the film start with hemoglobin?",
                       "Which effect can the final trial rule out, and which effects remain possible?"):
            self.assertIn(prompt, learner_pilot)

    def test_equal_baseline_release_tracks_the_new_opening_and_sources(self):
        report = self.check_installed_release(BALANCED)
        self.assertLessEqual(170, report["duration"])
        self.assertLessEqual(report["duration"], 180)
        self.assertEqual(report["chapters"], 5)
        opening = report["editorial_timing"]["opening_sequence"]
        for mark in ("equal-baseline-question", "equal-baseline-means"):
            self.assertEqual(opening[mark]["reveal_seconds"], 0)
        for mark, limit in (("raw-plus-one", 12), ("unchanged-plus-one", 32)):
            self.assertLessEqual(opening[mark]["speech_end_seconds"], limit)
            self.assertLessEqual(opening[mark]["reveal_seconds"], limit)
        self.assertLess(opening["both-arms-recentered"]["reveal_seconds"],
                        opening["within-arm-spread-contracts"]["reveal_seconds"])
        fixtures = json.loads((BALANCED / "statistical-oracle.json").read_text())["balanced_opening"]
        self.assertEqual(fixtures["arm_mean_forecasts"], [7.75, 7.75])
        self.assertEqual(fixtures["six_draw_exact_variances"], ["5/12", "1/30"])
        self.assertEqual(fixtures["one_draw_estimated_variances"], ["5/8", "1/20"])
        for name in ("COMPANION.md", "LEARNER-PILOT.md"):
            self.assertEqual((PROJECT / name).read_bytes(), (BALANCED / name).read_bytes())
        pilot = (BALANCED / "LEARNER-PILOT.md").read_text()
        for prompt in ("Why did the film start with hemoglobin?",
                       "If both groups have the same average baseline risk, how can adjustment leave the estimate unchanged and still improve precision?",
                       "Which effect can the final trial rule out, and which effects remain possible?"):
            self.assertIn(prompt, pilot)
        titles = [row["title"] for row in json.loads((BALANCED / "chapters.json").read_text())]
        self.assertEqual(titles, [row["title"] for row in json.loads((PROJECT / "chapters.json").read_text())])

    def test_report_links_resolve_without_the_build_directory(self):
        for doc in (PROJECT / "VERIFICATION.md", PROJECT / "VERIFICATION-4m33.md", PROJECT / "VERIFICATION-6m35.md",
                    PROJECT / "VERIFICATION-8m05.md", PROJECT / "VERIFICATION-signposted.md", EVIDENCE / "README.md"):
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
