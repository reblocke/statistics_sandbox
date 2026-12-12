"""Read words and numerical symbols from actual preview and final caption burns."""

from pathlib import Path
import shutil
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

from PIL import ImageDraw

from scripts import build


def cue(start, end, lines):
    return {"start": start, "end": end, "lines": lines, "text": " ".join(lines)}


@unittest.skipUnless(shutil.which("ffmpeg") and shutil.which("ffprobe"), "FFmpeg tools unavailable")
class CaptionContentTests(unittest.TestCase):
    cues = (
        cue(0.3, 1.5, ["The upper limit is three and a half,", "below the protocol margin of five."]),
        cue(1.9, 3.4, ["The risk difference is", "between −3.58 and 35 points per 100."]),
    )
    frames = 120

    @classmethod
    def setUpClass(cls):
        temporary = TemporaryDirectory(prefix="ni-caption-content-")
        cls.addClassCleanup(temporary.cleanup)
        cls.root = Path(temporary.name)
        cls.exports = {}
        for quality, size in build.SIZES.items():
            clean = cls.root / f"{quality}.mp4"
            captioned = cls.root / f"{quality}.captioned.mp4"
            width, height = size
            build.run(["ffmpeg", "-nostdin", "-v", "error", "-f", "lavfi", "-i",
                       f"color=c=#101820:s={width}x{height}:r=30:d=4", "-f", "lavfi", "-i",
                       "sine=frequency=440:sample_rate=48000:duration=4", "-c:v", "libx264",
                       "-pix_fmt", "yuv420p", "-c:a", "aac", clean])
            build.burn_captions(clean, captioned, cls.cues, cls.frames, size, cls.root / "encode.log")
            cls.exports[quality] = (clean, captioned)

    def test_correct_and_substituted_protocol_word(self):
        for quality, (clean, captioned) in self.exports.items():
            with self.subTest(quality=quality):
                size = build.SIZES[quality]
                report = build.verify_burned_captions(clean, captioned, self.cues, self.frames, size)
                for item in report["cues"]:
                    self.assertGreaterEqual(item["minimum_token_overlap"], .80)
                start, end = self.cues[0]["start"], self.cues[0]["end"]
                lines = [line.replace("five", "two") for line in self.cues[0]["lines"]]
                changed = [cue(start, end, lines), self.cues[1]]
                wrong_burn = self.root / f"{quality}.two.mp4"
                build.burn_captions(clean, wrong_burn, changed, self.frames, size, self.root / "two.log")
                with self.assertRaisesRegex(ValueError, r"cue 1 at frame \d+, near 'five\.'"):
                    build.verify_burned_captions(clean, wrong_burn, self.cues, self.frames, size)

    def test_each_digit_sign_and_decimal_mark(self):
        numerical = self.cues[1]
        for quality, (clean, captioned) in self.exports.items():
            for printed, intended in (("−3.58", "−3.53"), ("35", "−35"), ("35", "3.5"),
                                      ("−3.58", "3.58"), ("−3.58", "−358")):
                with self.subTest(quality=quality, printed=printed, intended=intended):
                    lines = [line.replace(printed, intended) for line in numerical["lines"]]
                    expected = [self.cues[0], cue(numerical["start"], numerical["end"], lines)]
                    with self.assertRaisesRegex(ValueError, r"cue 2 at frame \d+, near ") as error:
                        build.verify_burned_captions(clean, captioned, expected, self.frames,
                                                     build.SIZES[quality])
                    self.assertIn(repr(intended), str(error.exception))

    def test_added_ink_outside_correct_words(self):
        original_tile = build.caption_tile

        def extra_period(lines, size, font):
            image = original_tile(lines, size, font)
            if lines:
                ImageDraw.Draw(image).text((12, 10), ".", font=font, anchor="lt", fill="white")
            return image

        clean, _ = self.exports["preview"]
        size = build.SIZES["preview"]
        broken = self.root / "extra-period.mp4"
        with patch.object(build, "caption_tile", side_effect=extra_period):
            build.burn_captions(clean, broken, self.cues, self.frames, size, self.root / "extra.log")
        with self.assertRaisesRegex(ValueError, r"cue 1 at frame \d+, near ink outside"):
            build.verify_burned_captions(clean, broken, self.cues, self.frames, size)


if __name__ == "__main__":
    unittest.main()
