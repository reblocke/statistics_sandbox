#!/usr/bin/env python3
"""Measure fixed evidence in decoded NI-01, NI-03 and NI-04 video frames."""

import argparse
import json
from pathlib import Path
import subprocess

import numpy as np

from build import BUILD, CHAPTERS, FPS, NAME, OUT
from review_frames import frames, load


CHECKS = ("01", "03", "04")
CI_VALUES = (0.5, 2.0, 3.5)
CI_LANDMARKS = {
    "01": ("opening-ci", "candidate-3", "candidate-5", "candidate-8", "three-decisions"),
    "03": ("prespecified-margin", "two-compatible-findings", "sensitivity-3-before-verdict",
           "sensitivity-3", "sensitivity-8", "sensitivity-3.5"),
}
# Tolerances are in 480p-equivalent pixels. Detection works at native resolution.
POSITION_TOLERANCE = 3.2
MOTION_TOLERANCE = 1.6
BAR_COLOURS = {
    "untreated": (68, 86, 99),
    "standard": (149, 164, 173),
    "new": (124, 172, 239),
}


def sample_points(chapter, marks):
    if chapter in CI_LANDMARKS:
        points = [(name, marks[name] + 2 / FPS) for name in CI_LANDMARKS[chapter]]
        moves = ("candidate-5", "candidate-8") if chapter == "01" else (
            "sensitivity-3-before-verdict", "sensitivity-8", "sensitivity-3.5",
        )
        points.extend((f"{name} motion", marks[name] - 0.47) for name in moves)
    else:
        a = marks["world-a-preservation-and-toxicity"]
        b = marks["world-b-active-bars-fixed"]
        points = [
            ("world A", a + 2 / FPS),
            *((f"untreated transition {i}", b - delay)
              for i, delay in enumerate((0.93, 0.76, 0.59, 0.42), start=1)),
            ("world B", b + 2 / FPS),
            ("world B prediction", marks["world-b-question"] + 2 / FPS),
        ]
    return sorted((round(timestamp * FPS), [name]) for name, timestamp in points)


def x_pixel(x, width, height):
    return width / 2 + x * height / 8


def y_pixel(y, height):
    return height / 2 - y * height / 8


def ci_marks(rgb):
    height, width = rgb.shape[:2]
    y = round(y_pixel(0.19, height))
    rx, ry = round(6 * height / 480), round(10 * height / 480)
    marks = []
    for effect in CI_VALUES:
        # Independent expected placement on the printed [−4, +9] linear axis.
        x = round(x_pixel(-5.9 + (effect + 4) * 11.8 / 13, width, height))
        patch = rgb[y - ry:y + ry + 1, x - rx:x + rx + 1]
        white = (patch.min(axis=2) > 165) & (np.ptp(patch, axis=2) < 45)
        rows, columns = np.nonzero(white)
        if rows.size < 18 or np.ptp(rows) < 6 * height / 480:
            raise ValueError(f"white interval mark missing near {effect:+g} pp")
        marks.append((float(columns.mean() + x - rx), float(rows.mean() + y - ry)))
    return np.array(marks)


def bar_edges(rgb):
    height, width = rgb.shape[:2]
    top, bottom = round(y_pixel(1.23, height)), round(y_pixel(-0.64, height))
    half_window = round(0.53 * height / 8)
    run = max(3, round(5 * height / 480))
    marks = []
    for fraction, colour in zip((0.18, 0.48, 0.78), BAR_COLOURS.values(), strict=True):
        x = round(x_pixel(-5.28 + fraction * 5.38, width, height))
        left = x - half_window
        patch = rgb[top:bottom, left:x + half_window + 1]
        matches = np.max(abs(patch - colour), axis=2) < 17
        # At least four of five consecutive rows at preview resolution must
        # carry bar colour. This excludes isolated border or compression pixels.
        rows = matches.mean(axis=1) > 0.42
        eligible = np.flatnonzero(np.convolve(rows, np.ones(run), mode="valid") >= run - 1)
        if len(eligible) < 9:
            raise ValueError(f"filled bar missing near x={x}px")
        start, stop = int(eligible[0]), int(eligible[-1] + run - 1)
        columns = np.flatnonzero(matches[start + run:stop - run + 1].mean(axis=0) > 0.65)
        if len(columns) < 8:
            raise ValueError(f"vertical bar edges missing near x={x}px")
        marks.append((left + columns[0], left + columns[-1], top + start, top + stop))
    return np.array(marks)


def inspect_frame(chapter, rgb, name, reference, errors):
    height, width = rgb.shape[:2]
    factor = 480 / height
    if chapter in CI_LANDMARKS:
        observed = ci_marks(rgb)
        y = y_pixel(0.19, height)
        expected = np.array([
            (x_pixel(-5.9 + (value + 4) * 11.8 / 13, width, height), y) for value in CI_VALUES
        ])
        fields = {"white_ci_centres_xy_px": observed.round(2).tolist()}
        fixed = slice(None)
    else:
        observed = bar_edges(rgb)
        centres = [x_pixel(-5.28 + fraction * 5.38, width, height)
                   for fraction in (0.18, 0.48, 0.78)]
        half_width = 5.38 * 0.14 * height / 16
        y_base = y_pixel(-0.56, height)
        risk = 20 if name == "world A" else 13
        expected = np.array([
            (x - half_width, x + half_width, y_pixel(-0.56 + 2.01 * value / 25, height), y_base)
            for x, value in zip(centres, (risk, 10, 12), strict=True)
        ])
        if name.startswith("untreated transition"):
            # The untreated top alone can depart from its settled coordinates.
            expected[0, 2] = observed[0, 2]
        fields = {
            "bar_left_right_top_bottom_px": dict(zip(BAR_COLOURS, observed.tolist(), strict=True))
        }
        fixed = slice(1, 3)
    position_error = float(np.max(np.abs(observed - expected)) * factor)
    motion = (0.0 if reference is None else
              float(np.max(np.abs(observed[fixed] - reference[fixed])) * factor))
    if chapter == "04" and reference is not None:
        stationary = [0, 1, 3]
        untreated_motion = np.max(abs(observed[0, stationary] - reference[0, stationary]))
        motion = max(motion, float(untreated_motion * factor))
    if position_error > POSITION_TOLERANCE:
        errors.append(f"{name}: incorrect geometry by {position_error:.2f} px at 480p scale")
    if motion > MOTION_TOLERANCE:
        errors.append(f"{name}: fixed evidence moved {motion:.2f} px at 480p scale")
    fields["max_position_error_480p_px"] = round(position_error, 3)
    fields["max_motion_of_fixed_evidence_480p_px"] = round(motion, 3)
    return observed, fields


def inspect_chapter(chapter, video, start, quality):
    height = 480 if quality == "preview" else 1080
    receipt = BUILD / "marks" / f"{chapter}-{height}p.json"
    marks = {item["name"]: item["time"] for item in load(receipt)}
    samples, errors, untreated_tops = [], [], []
    reference = None
    for number, timestamp, labels, picture in frames(video, start, sample_points(chapter, marks), quality):
        name = labels[0]
        record = {
            "landmark": name, "local_s": round(number / FPS, 3),
            "video_s": round(timestamp, 3),
        }
        try:
            observed, fields = inspect_frame(chapter, np.asarray(picture, dtype=np.int16),
                                             name, reference, errors)
            record.update(fields)
            if reference is None:
                reference = observed
            if chapter == "04":
                untreated_tops.append(float(observed[0, 2]) * 480 / height)
        except ValueError as error:
            errors.append(f"{name}: {error}")
        samples.append(record)
    if chapter == "04" and len(untreated_tops) == len(samples):
        before, *during, after, _ = untreated_tops
        shift = after - before
        if abs(shift - 2.01 * (20 - 13) / 25 * 60) > POSITION_TOLERANCE:
            errors.append(f"untreated bar has wrong height change ({shift:.2f} px at 480p scale)")
        if not any(before + MOTION_TOLERANCE < top < after - MOTION_TOLERANCE for top in during):
            errors.append("no decoded frame shows the untreated bar in motion")
        if np.any(np.diff(untreated_tops) < -MOTION_TOLERANCE):
            errors.append("untreated bar moved in the wrong direction")
    return {
        "chapter": chapter, "video": str(video.resolve()), "marks": str(receipt),
        "frames": samples, "errors": errors,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("chapters", nargs="*", help="Optionally select 01, 03, or 04.")
    parser.add_argument("--quality", choices=("preview", "final"), default="final")
    parser.add_argument("--video", help="Clean assembled MP4 or standalone preview path, optionally templated with {chapter}.")
    args = parser.parse_args()
    chapters = args.chapters or CHECKS
    if any(chapter not in CHECKS for chapter in chapters) or len(set(chapters)) != len(chapters):
        parser.error("choose distinct chapters among 01, 03 and 04")
    default = BUILD / "preview" / "NI{chapter}.mp4" if args.quality == "preview" else OUT / f"{NAME}.mp4"
    template = args.video or str(default)
    if "{chapter}" in template:
        starts = dict.fromkeys(chapters, 0)
    else:
        metadata = json.loads(subprocess.check_output(
            ["ffprobe", "-v", "error", "-show_chapters", "-of", "json", template],
        )).get("chapters", [])
        if not metadata and len(chapters) == 1:
            starts = dict.fromkeys(chapters, 0)
        elif len(metadata) == len(CHAPTERS):
            starts = {chapter: float(mark["start_time"])
                      for chapter, mark in zip(CHAPTERS, metadata, strict=True)}
        else:
            parser.error("the assembled movie must contain all ten chapter markers")
    results = []
    for chapter in chapters:
        video = Path(template.format(chapter=chapter))
        try:
            results.append(inspect_chapter(chapter, video, starts[chapter], args.quality))
        except (OSError, KeyError, ValueError) as error:
            results.append({"chapter": chapter, "video": str(video), "errors": [str(error)]})
    passed = all(not row["errors"] for row in results)
    print(json.dumps({"passed": passed, "quality": args.quality,
                      "position_tolerance_480p_px": POSITION_TOLERANCE,
                      "motion_tolerance_480p_px": MOTION_TOLERANCE,
                      "checks": results}, indent=2))
    return 0 if passed else 1


if __name__ == "__main__":
    raise SystemExit(main())
