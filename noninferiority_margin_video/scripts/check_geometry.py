#!/usr/bin/env python3
"""Measure the fixed mortality evidence and planning distances in the decoded film."""

import argparse
import json
from pathlib import Path
import subprocess

import numpy as np

from build import BUILD, CHAPTERS, FPS, NAME, OUT
from review_frames import frames, load, review_path


CI_VALUES = (0.5, 2.0, 3.5)
CI_LANDMARKS = {
    "03": ("fixed-trial-interval", "margin-3-settled", "margin-5-settled",
           "margin-8-settled", "margin-verdicts"),
    "10": ("original-abstract", "estimate-led-abstract", "whole-interval-claims",
           "meaningful-boundary"),
}
MARGIN_MOVES = ((3, 5), (5, 8))
MARGIN_LANDMARKS = {f"margin-{value}-settled": value for value in (3, 5, 8)}
CHECKS = tuple(chapter for chapter in CHAPTERS if chapter in CI_LANDMARKS or chapter in {"04", "05"})
# Tolerances are in 480p-equivalent pixels. Detection works at native resolution.
POSITION_TOLERANCE = 3.2
MOTION_TOLERANCE = 1.6
BAR_COLOURS = {
    "untreated": (68, 86, 99),
    "standard": (149, 164, 173),
    "new": (124, 172, 239),
}
PLANNING_MARKS = ("power_margin", "anticipated_half_width", "shared_axis")
# Numerical oracles from NI-00 and the independent calculation in tests/reference_oracles.R.
PLANNING_DISTANCES = {
    "1,000 per arm": (4.348949472067, 2.629567621730),
    "4,000 per arm": (2.174474736034, 1.314783810865),
}


def sample_points(chapter, marks):
    if chapter in CI_LANDMARKS:
        points = [(name, marks[name] + 2 / FPS) for name in CI_LANDMARKS[chapter]]
        if chapter == "03":
            for first, last in MARGIN_MOVES:
                name = f"margin-{first}-to-{last}"
                start, end = marks[f"{name}-start"], marks[f"{name}-end"]
                if end - start < 4 / FPS:
                    raise ValueError(f"{name}: too short to observe distinct motion frames")
                points.extend((f"{name}-motion-{i}", start + part * (end - start))
                              for i, part in enumerate((.25, .50, .75), 1))
            start, end = marks["prediction-hold-start"], marks["prediction-hold-end"]
            if start >= end:
                raise ValueError("Invalid prediction hold markers")
            points.append(("margin-prediction-hold", (start + end) / 2))
    elif chapter == "05":
        transition = marks["enrollment-change"]
        points = [
            ("1,000 per arm", marks["reverse-margin-thousand"] + 2 / FPS),
            *((f"enrollment transition {i}", transition - delay)
              for i, delay in enumerate((.80, .52, .24), start=1)),
            ("4,000 per arm", marks["n-4000-width-and-reverse-margin"] + 2 / FPS),
        ]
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
    by_frame = {}
    for name, timestamp in points:
        by_frame.setdefault(round(timestamp * FPS), []).append(name)
    return sorted(by_frame.items())


def x_pixel(x, width, height):
    return width / 2 + x * height / 8


def y_pixel(y, height):
    return height / 2 - y * height / 8


def mortality_x(value, width, height):
    # Independent expected placement on the printed [−4, +9] axis.
    return x_pixel(-5.9 + (value + 4) * 11.8 / 13, width, height)


def horizontal_span(ink, name, *, max_gap=0):
    columns = np.flatnonzero(ink.any(axis=0))
    if not columns.size:
        raise ValueError(f"no horizontal line detected for {name}")
    splits = np.flatnonzero(np.diff(columns) > max_gap + 1) + 1
    run = max(np.split(columns, splits), key=lambda values: values[-1] - values[0])
    return int(run[0]), int(run[-1] + 1)


def ci_marks(rgb):
    height, width = rgb.shape[:2]
    y = round(y_pixel(0.19, height))
    rx, ry = round(6 * height / 480), round(10 * height / 480)
    marks = []
    for effect in CI_VALUES:
        x = round(mortality_x(effect, width, height))
        patch = rgb[y - ry:y + ry + 1, x - rx:x + rx + 1]
        white = (patch.min(axis=2) > 165) & (np.ptp(patch, axis=2) < 45)
        rows, columns = np.nonzero(white)
        if rows.size < 18 or np.ptp(rows) < 6 * height / 480:
            raise ValueError(f"white interval mark missing near {effect:+g} pp")
        marks.append((float(columns.mean() + x - rx), float(rows.mean() + y - ry)))
    return np.array(marks)


def mortality_axis_marks(rgb):
    height, width = rgb.shape[:2]
    center = round(y_pixel(-.70, height))
    radius = max(2, round(3 * height / 480))
    top = center - radius
    patch = rgb[top:center + radius + 1]
    r, g, b = patch.transpose(2, 0, 1)
    ink = (r > 90) & (g > 105) & (b > 115) & (np.ptp(patch, axis=2) < 55)
    # The amber guide can obscure a few neutral pixels where it crosses the axis.
    left, stop = horizontal_span(ink, "mortality axis", max_gap=round(2 * height / 480))
    counts = ink[:, left:stop].sum(axis=1)
    axis_y = top + np.average(np.arange(len(counts)), weights=counts)

    # The low portion of the dashed zero guide is clear of labels.
    x = round(mortality_x(0, width, height))
    top, bottom = round(y_pixel(-.38, height)), round(y_pixel(-.58, height))
    patch = rgb[top:bottom, x - radius:x + radius + 1]
    r, g, b = patch.transpose(2, 0, 1)
    guide = (r > 80) & (g > 95) & (b > 105) & (np.ptp(patch, axis=2) < 52)
    _, columns = np.nonzero(guide)
    if len(columns) < 2:
        raise ValueError("zero guide missing from the mortality axis")
    zero_x = x - radius + columns.mean()
    return np.array([(left, axis_y), (stop - 1, axis_y), (zero_x, axis_y)])


def margin_position(rgb):
    """Read the dashed amber guide below the interval, away from the numeric labels."""
    height, width = rgb.shape[:2]
    top, bottom = round(y_pixel(-.38, height)), round(y_pixel(-.66, height))
    r, g, b = rgb[top:bottom].transpose(2, 0, 1)
    counts = ((r > 135) & (g > 95) & (r - b > 45) & (g - b > 20)).sum(axis=0)
    columns = np.flatnonzero(counts >= max(2, counts.max() * .30))
    if not len(columns):
        raise ValueError("no amber margin guide in the plot")
    if np.ptp(columns) * 480 / height > 4:
        raise ValueError("more than one amber guide appears in the plot")
    xpos = np.average(columns, weights=counts[columns])
    left = mortality_x(-4, width, height)
    pp = -4 + (xpos - left) * 13 / (mortality_x(9, width, height) - left)
    return float(xpos), float(pp)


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


def planning_spans(rgb):
    """Read the longest contiguous horizontal ink run at each planning row."""
    height, width = rgb.shape[:2]
    radius = max(2, round(3 * height / 480))
    spans = []
    for name, y in zip(PLANNING_MARKS, (.83, -.31, -1.19), strict=True):
        center = round(y_pixel(y, height))
        patch = rgb[center-radius:center+radius+1]
        r, g, b = patch.transpose(2, 0, 1)
        if name == "power_margin":
            ink = (r > 150) & (g > 105) & (r - b > 55) & (g - b > 28)
        elif name == "anticipated_half_width":
            ink = (patch.min(axis=2) > 165) & (np.ptp(patch, axis=2) < 45)
        else:
            ink = (r > 90) & (g > 105) & (b > 115) & (np.ptp(patch, axis=2) < 55)
        left, stop = horizontal_span(ink, name)
        if (stop - left) * 480 / height < 45:
            raise ValueError(f"horizontal line missing or broken for {name}")
        spans.append((left, stop - 1))
    return np.array(spans, dtype=float)


def inspect_planning(rgb, name, reference, errors):
    height, width = rgb.shape[:2]
    factor = 480 / height
    observed = planning_spans(rgb)
    zero = x_pixel(-5.85, width, height)
    six = x_pixel(5.85, width, height)
    settled = PLANNING_DISTANCES.get(name)
    coordinates = (observed[:, 0] - zero).tolist() + [observed[2, 1] - six]
    if settled is not None:
        expected_right = zero + np.array(settled) * (six-zero) / 6
        coordinates.extend(observed[:2, 1] - expected_right)
    position_error = float(np.max(np.abs(coordinates)) * factor)
    fixed = np.r_[observed[:, 0], observed[2, 1]]
    motion = (0.0 if reference is None else
              float(np.max(np.abs(fixed - np.r_[reference[:, 0], reference[2, 1]])) * factor))
    if position_error > POSITION_TOLERANCE:
        errors.append(f"{name}: incorrect planning geometry by {position_error:.2f} px at 480p scale")
    if motion > MOTION_TOLERANCE:
        errors.append(f"{name}: planning origins or shared axis moved {motion:.2f} px at 480p scale")
    lengths = (observed[:2, 1] - observed[:2, 0]) * 6 / (six-zero)
    fields = {
        "planning_line_left_right_px": dict(zip(PLANNING_MARKS, observed.tolist(), strict=True)),
        "decoded_planning_distances_pp": lengths.round(4).tolist(),
        "max_position_error_480p_px": round(position_error, 3),
        "max_motion_of_fixed_evidence_480p_px": round(motion, 3),
    }
    if settled is not None:
        fields["expected_planning_distances_pp"] = settled
    return observed, fields


def inspect_frame(chapter, rgb, name, reference, errors):
    if chapter == "05":
        return inspect_planning(rgb, name, reference, errors)
    height, width = rgb.shape[:2]
    factor = 480 / height
    if chapter in CI_LANDMARKS:
        ci = ci_marks(rgb)
        axis = mortality_axis_marks(rgb)
        observed = np.vstack((ci, axis))
        expected = np.array([
            (mortality_x(value, width, height), y_pixel(y, height))
            for values, y in ((CI_VALUES, .19), ((-4, 9, 0), -.70))
            for value in values
        ])
        fields = {"white_ci_centres_xy_px": ci.round(2).tolist(),
                  "mortality_axis_left_right_zero_xy_px": axis.round(2).tolist()}
        if chapter == "03" and (name in MARGIN_LANDMARKS or "-motion-" in name
                                or name == "margin-prediction-hold"):
            xpos, pp = margin_position(rgb)
            target = MARGIN_LANDMARKS.get(name, 8 if name == "margin-prediction-hold" else None)
            fields.update({"amber_guide_x_px": round(xpos, 3), "decoded_margin_pp": round(pp, 4),
                           "expected_margin_pp": target})
            if target is not None:
                deviation = abs(xpos - mortality_x(target, width, height)) * factor
                fields["margin_position_error_480p_px"] = round(deviation, 3)
                if deviation > POSITION_TOLERANCE:
                    errors.append(f"{name}: margin at {pp:+.3f} pp, expected {target:+g} pp")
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


def check_margin_motion(samples, errors):
    at = {sample["landmark"]: sample["decoded_margin_pp"]
          for sample in samples if "decoded_margin_pp" in sample}
    tolerance_pp = MOTION_TOLERANCE / (60 * 11.8 / 13)
    for start, end in MARGIN_MOVES:
        motion = f"margin-{start}-to-{end}-motion"
        names = [f"margin-{start}-settled", *(f"{motion}-{i}" for i in (1, 2, 3)),
                 f"margin-{end}-settled"]
        if any(name not in at for name in names):
            errors.append(f"Could not check margin in motion from +{start} to +{end} pp")
            continue
        sequence = np.array([at[name] for name in names])
        if not np.any((sequence[1:-1] > start + tolerance_pp) & (sequence[1:-1] < end - tolerance_pp)):
            errors.append(f"No decoded intermediate margin from +{start} to +{end} pp")
        if (np.any(np.diff(sequence) < -tolerance_pp) or
                (sequence[1:-1] < start - tolerance_pp).any() or (sequence[1:-1] > end + tolerance_pp).any()):
            errors.append(f"Margin reversed direction or overshot from +{start} to +{end} pp")


def inspect_chapter(chapter, video, start, quality):
    height = 480 if quality == "preview" else 1080
    receipt = BUILD / "marks" / f"{chapter}-{height}p.json"
    marks = {item["name"]: item["time"] for item in load(receipt)}
    samples, errors, untreated_tops, planning_ends = [], [], [], []
    reference = None
    for number, timestamp, labels, picture in frames(video, start, sample_points(chapter, marks), quality):
        rgb = np.asarray(picture, dtype=np.int16)
        for name in labels:
            record = {
                "landmark": name, "local_s": round(number / FPS, 3),
                "video_s": round(timestamp, 3),
            }
            try:
                observed, fields = inspect_frame(chapter, rgb, name, reference, errors)
                record.update(fields)
                if reference is None:
                    reference = observed
                if chapter == "04":
                    untreated_tops.append(float(observed[0, 2]) * 480 / height)
                elif chapter == "05":
                    planning_ends.append(observed[:2, 1] * 480 / height)
            except ValueError as error:
                errors.append(f"{name}: {error}")
            samples.append(record)
    if chapter == "03":
        check_margin_motion(samples, errors)
    if chapter == "04" and len(untreated_tops) == len(samples):
        before, *during, after, _ = untreated_tops
        shift = after - before
        if abs(shift - 2.01 * (20 - 13) / 25 * 60) > POSITION_TOLERANCE:
            errors.append(f"untreated bar has wrong height change ({shift:.2f} px at 480p scale)")
        if not any(before + MOTION_TOLERANCE < top < after - MOTION_TOLERANCE for top in during):
            errors.append("no decoded frame shows the untreated bar in motion")
        if np.any(np.diff(untreated_tops) < -MOTION_TOLERANCE):
            errors.append("untreated bar moved in the wrong direction")
    if chapter == "05" and len(planning_ends) == len(samples):
        ends = np.array(planning_ends)
        before, after = ends[0], ends[-1]
        interior = (ends[1:-1] < before - MOTION_TOLERANCE) & (ends[1:-1] > after + MOTION_TOLERANCE)
        if not np.any(interior.all(axis=1)):
            errors.append("no decoded frame shows both planning lines between their endpoints")
        if np.any(np.diff(ends, axis=0) > MOTION_TOLERANCE):
            errors.append("a planning line lengthened as enrollment increased")
    return {
        "chapter": chapter, "video": review_path(video), "marks": review_path(receipt),
        "frames": samples, "errors": errors,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("chapters", nargs="*", help=f"Optionally select chapter IDs from {', '.join(CHECKS)}.")
    parser.add_argument("--quality", choices=("preview", "final"), default="final")
    parser.add_argument("--video", help="Clean assembled MP4 or standalone preview path, optionally templated with {chapter}.")
    args = parser.parse_args()
    chapters = args.chapters or CHECKS
    if any(chapter not in CHECKS for chapter in chapters) or len(set(chapters)) != len(chapters):
        parser.error(f"Choose distinct chapters from {', '.join(CHECKS)}.")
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
            parser.error(f"Expected {len(CHAPTERS)} chapter markers from the manifest.")
    results = []
    for chapter in chapters:
        video = Path(template.format(chapter=chapter))
        try:
            results.append(inspect_chapter(chapter, video, starts[chapter], args.quality))
        except (OSError, KeyError, ValueError) as error:
            results.append({"chapter": chapter, "video": review_path(video), "errors": [str(error)]})
    passed = all(not row["errors"] for row in results)
    print(json.dumps({"passed": passed, "quality": args.quality,
                      "position_tolerance_480p_px": POSITION_TOLERANCE,
                      "motion_tolerance_480p_px": MOTION_TOLERANCE,
                      "checks": results}, indent=2))
    return 0 if passed else 1


if __name__ == "__main__":
    raise SystemExit(main())
