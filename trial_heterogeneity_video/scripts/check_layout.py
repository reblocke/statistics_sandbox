"""Check the chart safe area and text clearance at every marked reveal."""

import argparse
from itertools import combinations
import os
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

from manim import Text, tempconfig

from build import BUILD, CHAPTERS, FPS, SIZES
from trial_heterogeneity import scenes


def inspect_chapter(chapter):
    scene = getattr(scenes, f"TH{chapter}")
    overlaps = []

    class LayoutCheck(scene):
        def mark(self, name):
            super().mark(name)
            texts = {id(node): node for obj in self.mobjects for node in obj.get_family()
                     if isinstance(node, Text)}
            for first, second in combinations(texts.values(), 2):
                left = max(first.get_left()[0], second.get_left()[0])
                right = min(first.get_right()[0], second.get_right()[0])
                bottom = max(first.get_bottom()[1], second.get_bottom()[1])
                top = min(first.get_top()[1], second.get_top()[1])
                # Flag simultaneous horizontal and vertical intersections larger than two HD pixels.
                if right - left > .016 and top - bottom > .016:
                    overlaps.append((name, first.original_text, second.original_text))

    review = LayoutCheck()
    review.render()
    print(f"TH-{chapter}: {len(review.reveals)} marked reveals, {len(overlaps)} potential text overlaps.")
    for name, first, second in overlaps:
        print(f"  {name}: {first!r} / {second!r}")
    return len(overlaps)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("chapters", nargs="*", metavar="NN")
    parser.add_argument("--quality", default="final", choices=SIZES)
    args = parser.parse_args()
    chapters = args.chapters or CHAPTERS
    if set(chapters).difference(CHAPTERS):
        parser.error(f"Use chapter identifiers {CHAPTERS[0]} through {CHAPTERS[-1]}.")
    width, height = SIZES[args.quality]
    with TemporaryDirectory(prefix="th-layout-") as directory:
        scratch = Path(directory)
        (scratch / "timing").symlink_to(BUILD / "timing", target_is_directory=True)
        # Use the measured narration clock and keep the dry run's marks separate from the film.
        config = {"dry_run": True, "save_last_frame": True, "frame_rate": FPS,
                  "pixel_width": width, "pixel_height": height, "media_dir": str(scratch / "manim"),
                  "verbosity": "ERROR", "progress_bar": "none"}
        with patch.dict(os.environ, {"TH_BUILD_DIR": str(scratch)}), tempconfig(config):
            return int(bool(sum(inspect_chapter(chapter) for chapter in chapters)))


if __name__ == "__main__":
    raise SystemExit(main())
