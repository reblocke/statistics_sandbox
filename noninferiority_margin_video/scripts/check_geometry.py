#!/usr/bin/env python3
"""Measure visit counts, paired trial intervals, margins, risk bars and planning distances in decoded frames."""

import argparse
import json
from pathlib import Path
import subprocess

import numpy as np

from build import BUILD, CHAPTERS, FPS, NAME, OUT, manifest
from review_frames import frames, load, review_path


CI_VALUES = (0.5, 2.0, 3.5)
CI_Y = .19
MARGIN_MOVES = ((3, 5), (5, 8))
MARGIN_LANDMARKS = {f"margin-{value}-settled": value for value in (3, 5, 8)}
TRIAL_LANDMARKS = {
    "06": ("visit-schedules", "panel-preference", "pain-estimate", "pain-tradeoff", "equal-visits"),
    "03": ("mortality-protocol", "compatible-increase", "mortality-question",
           *MARGIN_LANDMARKS, "margin-verdicts"),
}
VISITS_ONLY = {"opening-visits", "visit-schedules", "panel-preference"}
RING_LANDMARKS = {"compatible-increase", "mortality-question", "margin-prediction-hold"}
FIXED_CUTOFF_LANDMARKS = {"opening-mortality", "mortality-protocol", "pain-tradeoff", "equal-visits",
                          *RING_LANDMARKS}
COMPATIBLE_INCREASE = 3
COMPATIBILITY_RING_RADIUS = .13
PROTOCOL_MARGIN = 5
# NI10 closes with two decision panels. Their text and layout are reviewed visually.
CHECKS = tuple(chapter for chapter in CHAPTERS if chapter in TRIAL_LANDMARKS or chapter in {"04", "05"})
# Tolerances are in 480p-equivalent pixels. Detection works at native resolution.
POSITION_TOLERANCE = 3.2
MOTION_TOLERANCE = 1.6
BAR_COLOURS = {
    "untreated": (68, 86, 99),
    "standard": (149, 164, 173),
    "new": (124, 172, 239),
}
# Numerical oracles from NI-00 and the independent calculation in tests/reference_oracles.R.
PLANNING_MARGINS = {"reverse-margin-thousand": 4.348949472067,
                    "reverse-margin-four-thousand": 2.174474736034}
PRECISION_ROWS = {"1,000 per arm": (.83, 2.629567621730),
                  "4,000 per arm": (-.31, 1.314783810865)}
PRECISION_LANDMARKS = {
    "precision-thousand": ("1,000 per arm",),
    "precision-four-thousand": tuple(PRECISION_ROWS),
    "report-feasible-precision": tuple(PRECISION_ROWS),
}


def marked_window(marks, name, minimum=0):
    start, end = marks[f"{name}-start"], marks[f"{name}-end"]
    if end <= start or end - start < minimum:
        raise ValueError(f"{name}: window too short to inspect")
    return start, end


def sample_points(chapter, marks):
    if chapter in TRIAL_LANDMARKS:
        names = TRIAL_LANDMARKS[chapter]
        if any(marks[left] >= marks[right] for left, right in zip(names, names[1:])):
            raise ValueError("trial landmarks are out of teaching order")
        points = [(name, marks[name] + 2 / FPS) for name in names]
        points.append(("opening-visits" if chapter == "06" else "opening-mortality", 0))
        if chapter == "03":
            for first, last in MARGIN_MOVES:
                name = f"margin-{first}-to-{last}"
                start, end = marked_window(marks, name, 4 / FPS)
                points.extend((f"{name}-motion-{i}", start + part * (end - start))
                              for i, part in enumerate((.25, .50, .75), 1))
            start, end = marked_window(marks, "prediction-hold")
            if not marks["mortality-question"] <= start < end <= marks["margin-3-settled"]:
                raise ValueError("the prediction hold must follow the mortality question and precede sensitivity testing")
            points.append(("margin-prediction-hold", (start + end) / 2))
    elif chapter == "05":
        start, end = marked_window(marks, "enrollment-change", 4 / FPS)
        points = [(name, marks[name] + 2 / FPS)
                  for name in (*PLANNING_MARGINS, *PRECISION_LANDMARKS)]
        points.extend((f"enrollment transition {i}", start + part * (end - start))
                      for i, part in enumerate((.25, .50, .75), 1))
    else:
        start, end = marked_window(marks, "untreated-change", 5 / FPS)
        hold_start, hold_end = marked_window(marks, "world-b-prediction-hold")
        points = [
            ("world A", marks["world-a-preservation"] + 2 / FPS),
            *((f"untreated transition {i}", start + part * (end - start))
              for i, part in enumerate((.2, .4, .6, .8), 1)),
            ("world B", marks["world-b-active-bars-fixed"] + 2 / FPS),
            ("world B prediction hold", (hold_start + hold_end) / 2),
            ("world B verdict", marks["opposite-rule-verdicts"] + 2 / FPS),
        ]
    by_frame = {}
    for name, timestamp in points:
        by_frame.setdefault(round(timestamp * FPS), []).append(name)
    return sorted(by_frame.items())


def x_pixel(x, width, height):
    return width / 2 + x * height / 8


def y_pixel(y, height):
    return height / 2 - y * height / 8


def risk_difference_x(value, width, height):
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
    y = round(y_pixel(CI_Y, height))
    rx, ry = round(6 * height / 480), round(10 * height / 480)
    marks = []
    for effect in CI_VALUES:
        x = round(risk_difference_x(effect, width, height))
        patch = rgb[y - ry:y + ry + 1, x - rx:x + rx + 1]
        white = (patch.min(axis=2) > 165) & (np.ptp(patch, axis=2) < 45)
        # Above the horizontal stroke, the cap or dot is clear of the line and the value label below.
        _, columns = np.nonzero(white[:ry - round(2 * height / 480)])
        if not columns.size:
            raise ValueError(f"white interval mark missing near {effect:+g} pp")
        center = round(float(columns.mean()))
        pad = max(1, round(height / 480))
        rows = np.flatnonzero(white[:, max(0, center - pad):center + pad + 1].any(axis=1))
        runs = np.split(rows, np.flatnonzero(np.diff(rows) > 1) + 1)
        stroke = next((run for run in runs if ry in run), ())
        if len(stroke) < 6 * height / 480:
            raise ValueError(f"white interval mark missing near {effect:+g} pp")
        marks.append((float(columns.mean() + x - rx), float((stroke[0] + stroke[-1]) / 2 + y - ry)))
    left, right = [round(risk_difference_x(value, width, height)) for value in CI_VALUES[::2]]
    band = rgb[y - max(1, ry // 4):y + max(1, ry // 4) + 1, left:right + 1]
    white = (band.min(axis=2) > 165) & (np.ptp(band, axis=2) < 45)
    # The open ring may cover a few columns where its sides cross the interval.
    if white.any(axis=0).mean() < .90:
        raise ValueError("white interval stroke does not connect its endpoints")
    return np.array(marks)


def teal_ink(r, g, b):
    return (g > 140) & (b > 130) & (g - r > 42) & (b - r > 34)


def visit_schedules(rgb, name, errors):
    """Count runs of filled calendar interiors along each printed row, clear of their bindings."""
    height, width = rgb.shape[:2]
    if name in VISITS_ONLY:
        first, spacing, tile_width, tile_height, rows = .15, .81, .56, .38, (1.28, .56)
    else:
        first, spacing, tile_width, tile_height, rows = -2.34, .46, .30, .23, (1.73, 1.22)
    expected_counts = (2 if name == "equal-visits" else 6, 2)
    expected_size = np.array([tile_width, tile_height]) * height / 8
    results = {}
    for group, row, count in zip(("standard", "new"), rows, expected_counts, strict=True):
        top = round(y_pixel(row + tile_height, height))
        bottom = round(y_pixel(row - tile_height, height))
        patch = rgb[top:bottom + 1]
        ink = teal_ink(*patch.transpose(2, 0, 1))
        first_row = round(y_pixel(row - .10 * tile_height, height)) - top
        last_row = round(y_pixel(row - .33 * tile_height, height)) - top
        columns = np.flatnonzero(ink[first_row:last_row + 1].mean(axis=0) > .60)
        runs = np.split(columns, np.flatnonzero(np.diff(columns) > 1) + 1)
        # Outlined empty cells can contribute slim vertical strokes in this band.
        min_width = .55 * expected_size[0]
        centers, sizes = [], []
        for run in runs:
            if len(run) < min_width:
                continue
            filled_rows = np.flatnonzero(ink[:, run[0]:run[-1] + 1].mean(axis=1) > .25)
            centers.append([(run[0] + run[-1]) / 2, top + (filled_rows[0] + filled_rows[-1]) / 2])
            sizes.append([len(run), int(filled_rows[-1] - filled_rows[0] + 1)])
        expected = [(x_pixel(first + i * spacing, width, height), y_pixel(row, height)) for i in range(count)]
        if len(centers) != count:
            errors.append(f"{name}: {group} has {len(centers)} filled visit tiles, expected {count}")
        elif np.max(np.abs(np.asarray(centers) - expected)) * 480 / height > POSITION_TOLERANCE:
            errors.append(f"{name}: {group} visit tiles are displaced from their scheduled slots")
        if sizes and np.max(np.abs(sizes - expected_size)) * 480 / height > POSITION_TOLERANCE:
            errors.append(f"{name}: {group} visit tile dimensions do not match the calendar blocks")
        results[group] = {"filled": len(centers), "expected": count,
                          "tile_centers_xy_px": centers, "tile_widths_heights_px": sizes}
    return results


def neutral_axis_ink(patch):
    r, g, b = patch.transpose(2, 0, 1)
    return (r > 90) & (g > 105) & (b > 115) & (np.ptp(patch, axis=2) < 55)


def axis_coverage(rgb):
    """Fraction of expected baseline columns containing neutral ink at the axis height."""
    height, width = rgb.shape[:2]
    y = round(y_pixel(-.70, height))
    radius = max(2, round(3 * height / 480))
    left, right = [round(risk_difference_x(value, width, height)) for value in (-4, 9)]
    return float(neutral_axis_ink(rgb[y - radius:y + radius + 1, left:right + 1]).any(axis=0).mean())


def risk_difference_axis_marks(rgb):
    height, width = rgb.shape[:2]
    center = round(y_pixel(-.70, height))
    radius = max(2, round(3 * height / 480))
    top = center - radius
    patch = rgb[top:center + radius + 1]
    ink = neutral_axis_ink(patch)
    # The dashed amber guide can obscure a few neutral pixels at the axis.
    left, stop = horizontal_span(ink, "risk-difference axis", max_gap=round(2 * height / 480))
    counts = ink[:, left:stop].sum(axis=1)
    axis_y = top + np.average(np.arange(len(counts)), weights=counts)

    # The low portion of the dashed zero guide is clear of labels.
    x = round(risk_difference_x(0, width, height))
    top, bottom = round(y_pixel(-.38, height)), round(y_pixel(-.58, height))
    patch = rgb[top:bottom, x - radius:x + radius + 1]
    r, g, b = patch.transpose(2, 0, 1)
    guide = (r > 80) & (g > 95) & (b > 105) & (np.ptp(patch, axis=2) < 52)
    _, columns = np.nonzero(guide)
    if len(columns) < 2:
        raise ValueError("zero guide missing from the risk-difference axis")
    zero_x = x - radius + columns.mean()
    return np.array([(left, axis_y), (stop - 1, axis_y), (zero_x, axis_y)])


def vertical_guide(rgb, colour):
    """Read one vertical guide below the interval, clear of its numeric labels."""
    height, width = rgb.shape[:2]
    top, bottom = round(y_pixel(-.38, height)), round(y_pixel(-.66, height))
    r, g, b = rgb[top:bottom].transpose(2, 0, 1)
    if colour == "teal":
        ink = teal_ink(r, g, b)
    else:
        ink = (r > 135) & (g > 95) & (r - b > 45) & (g - b > 20)
    counts = ink.sum(axis=0)
    columns = np.flatnonzero(counts >= max(2, counts.max() * .30))
    if not len(columns):
        return None
    if np.ptp(columns) * 480 / height > 4:
        raise ValueError(f"more than one {colour} guide appears in the plot")
    xpos = np.average(columns, weights=counts[columns])
    left = risk_difference_x(-4, width, height)
    pp = -4 + (xpos - left) * 13 / (risk_difference_x(9, width, height) - left)
    coverage = ink[:, columns].any(axis=1).mean()
    return float(xpos), float(pp), float(coverage)


def compatibility_ring(rgb, name, errors):
    height, width = rgb.shape[:2]
    scale = height / 480
    expected_y = y_pixel(CI_Y, height)
    pad = round(20 * scale)
    top = round(expected_y) - pad
    band = rgb[top:round(expected_y) + pad + 1]
    teal = teal_ink(*band.transpose(2, 0, 1))
    rows, columns = np.nonzero(teal)
    expected = name in RING_LANDMARKS
    if not rows.size:
        if expected:
            errors.append(f"{name}: compatible increase ring missing")
        return None
    if not expected:
        errors.append(f"{name}: unexpected compatible increase ring")
        return None

    x = (columns.min() + columns.max()) / 2
    y = (rows.min() + rows.max()) / 2
    left, right = [risk_difference_x(value, width, height) for value in (-4, 9)]
    decoded_pp = -4 + 13 * (x - left) / (right - left)
    position_error = max(abs(x - risk_difference_x(COMPATIBLE_INCREASE, width, height)),
                         abs(top + y - expected_y)) / scale
    if position_error > POSITION_TOLERANCE:
        errors.append(f"{name}: ring is displaced from +{COMPATIBLE_INCREASE} pp on the interval")

    expected_radius = COMPATIBILITY_RING_RADIUS * height / 8
    radii = np.hypot(columns - x, rows - y)
    radius = np.median(radii)
    radial_error = np.quantile(abs(radii - expected_radius), .8) / scale
    angles = np.arctan2(rows - y, columns - x)
    octants = np.floor((angles + np.pi) * 4 / np.pi) % 8
    if radial_error > 2.3 or np.unique(octants).size != 8:
        errors.append(f"{name}: ring does not have the expected circular stroke")

    # The center must remain open, with the white interval stroke visible through it.
    ys, xs = np.ogrid[:band.shape[0], :width]
    center = (xs - x)**2 + (ys - y)**2 <= (.55 * expected_radius)**2
    center_pixels = band[center]
    visible_white = (center_pixels.min(axis=1) > 165) & (np.ptp(center_pixels, axis=1) < 45)
    if teal[center].any() or not visible_white.any():
        errors.append(f"{name}: ring does not have an open center on the white interval")

    return {
        "centre_xy_px": [round(float(x), 3), round(float(top + y), 3)],
        "decoded_pp": round(float(decoded_pp), 4),
        "expected_pp": COMPATIBLE_INCREASE,
        "stroke_radius_px": round(float(radius), 3),
        "expected_radius_px": round(expected_radius, 3),
        "position_error_480p_px": round(float(position_error), 3),
        "stroke_radius_error_80th_percentile_480p_px": round(float(radial_error), 3),
    }


def trial_markers(rgb, name, errors):
    height, width = rgb.shape[:2]
    legacy_guide = vertical_guide(rgb, "teal") is not None
    if legacy_guide:
        errors.append(f"{name}: an obsolete teal vertical guide crosses the lower plot")
    fields = {
        "compatible_effect_ring": compatibility_ring(rgb, name, errors),
        "legacy_teal_vertical_guide_present": legacy_guide,
    }
    guide = vertical_guide(rgb, "amber")
    guide_expected = name not in {"pain-estimate", "margin-verdicts"}
    if guide is None:
        if guide_expected:
            errors.append(f"{name}: amber margin guide missing")
        return fields
    if not guide_expected:
        errors.append(f"{name}: an unexpected amber margin guide is visible")
    x, pp, coverage = guide
    target = MARGIN_LANDMARKS.get(name, None if "-motion-" in name else PROTOCOL_MARGIN)
    fields.update({"amber_guide_x_px": round(x, 3), "decoded_margin_pp": round(pp, 4),
                   "expected_margin_pp": target, "amber_stroke_coverage": round(coverage, 3)})
    if target is not None:
        deviation = abs(x - risk_difference_x(target, width, height)) * 480 / height
        fields["margin_position_error_480p_px"] = round(deviation, 3)
        if deviation > POSITION_TOLERANCE:
            errors.append(f"{name}: margin at {pp:+.3f} pp, expected +{target} pp")
    if not .20 <= coverage <= .88:
        errors.append(f"{name}: the amber margin has no identifiable dashed stroke")
    return fields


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


def planning_span(rgb, y, colour, name, *, required=True):
    """Read a horizontal planning mark, clear of its labels."""
    height = rgb.shape[0]
    radius = max(2, round(3 * height / 480))
    center = round(y_pixel(y, height))
    patch = rgb[center - radius:center + radius + 1]
    r, g, b = patch.transpose(2, 0, 1)
    if colour == "amber":
        ink = (r > 150) & (g > 105) & (r - b > 55) & (g - b > 28)
    elif colour == "white":
        ink = (patch.min(axis=2) > 165) & (np.ptp(patch, axis=2) < 45)
    else:
        ink = (r > 90) & (g > 105) & (b > 115) & (np.ptp(patch, axis=2) < 55)
    if ink.any():
        left, stop = horizontal_span(ink, name)
        if (stop - left) * 480 / height >= 45:
            return np.array((left, stop - 1), dtype=float)
    if required:
        raise ValueError(f"horizontal line missing or broken for {name}")
    return None


def precision_dot_x(rgb, y, name):
    height, width = rgb.shape[:2]
    x, y = round(width / 2), round(y_pixel(y, height))
    radius = round(8 * height / 480)
    patch = rgb[y - radius:y + radius + 1, x - radius:x + radius + 1]
    white = (patch.min(axis=2) > 165) & (np.ptp(patch, axis=2) < 45)
    rows, columns = np.nonzero(white)
    if not len(rows) or np.ptp(rows) < 6 * height / 480:
        raise ValueError(f"center dot missing from interval for {name}")
    return float(x - radius + columns.mean())


def inspect_planning(rgb, name, reference, errors):
    height, width = rgb.shape[:2]
    factor = 480 / height
    axis = planning_span(rgb, -1.19, "neutral", "shared planning axis")
    expected_axis = np.array([x_pixel(x, width, height) for x in (-5.85, 5.85)])
    pixels_per_pp = np.ptp(expected_axis) / 6
    coordinates = list(axis - expected_axis)
    spans = {"shared_axis": axis.tolist()}
    fields = {"planning_line_left_right_px": spans}
    if name in PRECISION_LANDMARKS:
        if planning_span(rgb, .83, "amber", "power margin", required=False) is not None:
            errors.append(f"{name}: power margin remains visible during the precision comparison")
        fixed = axis
        fields.update({"decoded_half_widths_pp": {}, "expected_half_widths_pp": {},
                       "precision_center_dots_x_px": {}})
        for enrollment, (row, half_width) in PRECISION_ROWS.items():
            if enrollment not in PRECISION_LANDMARKS[name]:
                if planning_span(rgb, row, "white", enrollment, required=False) is not None:
                    errors.append(f"{name}: precision interval for {enrollment} appeared before its reveal")
                continue
            observed = planning_span(rgb, row, "white", enrollment)
            expected = width / 2 + half_width * pixels_per_pp * np.array([-1, 1])
            dot_x = precision_dot_x(rgb, row, enrollment)
            coordinates.extend(observed - expected)
            coordinates.append(dot_x - width / 2)
            spans[enrollment] = observed.tolist()
            fields["precision_center_dots_x_px"][enrollment] = round(dot_x, 3)
            fields["decoded_half_widths_pp"][enrollment] = round(np.ptp(observed) / (2 * pixels_per_pp), 4)
            fields["expected_half_widths_pp"][enrollment] = half_width
    else:
        observed = planning_span(rgb, .83, "amber", "power margin")
        for row in (.83, -.31):
            if planning_span(rgb, row, "white", "precision interval", required=False) is not None:
                errors.append(f"{name}: precision interval appears during the margin demonstration")
        fixed = np.r_[axis, observed[0]]
        spans["power_margin"] = observed.tolist()
        zero = expected_axis[0]
        coordinates.append(observed[0] - zero)
        fields["decoded_power_margin_pp"] = round(np.ptp(observed) / pixels_per_pp, 4)
        if name in PLANNING_MARGINS:
            target = PLANNING_MARGINS[name]
            coordinates.append(observed[1] - (zero + target * pixels_per_pp))
            fields["expected_power_margin_pp"] = target
    position_error = float(np.max(np.abs(coordinates)) * factor)
    motion = 0.0 if reference is None else float(np.max(np.abs(fixed - reference)) * factor)
    if position_error > POSITION_TOLERANCE:
        errors.append(f"{name}: incorrect planning geometry by {position_error:.2f} px at 480p scale")
    if motion > MOTION_TOLERANCE:
        errors.append(f"{name}: planning origins or shared axis moved {motion:.2f} px at 480p scale")
    fields.update({"max_position_error_480p_px": round(position_error, 3),
                   "max_motion_of_fixed_evidence_480p_px": round(motion, 3)})
    return fixed, fields


def inspect_frame(chapter, rgb, name, reference, errors):
    if chapter == "05":
        return inspect_planning(rgb, name, reference, errors)
    height, width = rgb.shape[:2]
    factor = 480 / height
    if chapter in TRIAL_LANDMARKS:
        fields = {}
        if chapter == "06":
            fields["visit_schedules"] = visit_schedules(rgb, name, errors)
            if name in VISITS_ONLY:
                coverage = axis_coverage(rgb)
                fields["trial_axis_column_coverage"] = round(coverage, 3)
                if coverage > .75:
                    errors.append(f"{name}: full-width trial axis appears during the opening schedules")
                return None, fields
        ci = ci_marks(rgb)
        axis = risk_difference_axis_marks(rgb)
        observed = np.vstack((ci, axis))
        expected = np.array([
            (risk_difference_x(value, width, height), y_pixel(y, height))
            for values, y in ((CI_VALUES, CI_Y), ((-4, 9, 0), -.70))
            for value in values
        ])
        decoded = -4 + 13 * (ci[:, 0] - axis[0, 0]) / (axis[1, 0] - axis[0, 0])
        fields.update({"white_ci_centres_xy_px": ci.round(2).tolist(), "decoded_ci_pp": decoded.round(4).tolist(),
                       "risk_difference_axis_left_right_zero_xy_px": axis.round(2).tolist()})
        fields.update(trial_markers(rgb, name, errors))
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


def compare_trial_plots(checks, height):
    """Measure the actual displacement between the pain and mortality displays."""
    landmarks = {"06": "pain-tradeoff", "03": "mortality-protocol"}
    if not set(landmarks).issubset(row["chapter"] for row in checks):
        return None
    positions = {}
    for row in checks:
        name = landmarks.get(row["chapter"])
        for frame in row.get("frames", ()):
            if frame["landmark"] == name and "amber_guide_x_px" in frame:
                positions[name] = np.r_[np.ravel(frame["white_ci_centres_xy_px"]),
                                        np.ravel(frame["risk_difference_axis_left_right_zero_xy_px"]),
                                        frame["amber_guide_x_px"]]
    if len(positions) != 2:
        return {"passed": False, "errors": ["Could not measure both trial displays"]}
    delta = np.max(abs(positions["pain-tradeoff"] - positions["mortality-protocol"])) * 480 / height
    return {"passed": bool(delta <= MOTION_TOLERANCE),
            "landmarks": landmarks, "max_difference_480p_px": round(float(delta), 3),
            "errors": (["The interval, axis or protocol cutoff changed between the examples"]
                       if delta > MOTION_TOLERANCE else [])}


def check_held_trial_markers(samples, height, errors):
    references = {}
    for frame in samples:
        name = frame["landmark"]
        if name not in FIXED_CUTOFF_LANDMARKS or "amber_guide_x_px" not in frame:
            continue
        positions = {"cutoff": frame["amber_guide_x_px"]}
        if frame.get("compatible_effect_ring"):
            positions["ring"] = frame["compatible_effect_ring"]["centre_xy_px"]
        for marker, position in positions.items():
            fixed = references.setdefault(marker, position)
            motion = float(np.max(abs(np.asarray(position) - fixed))) * 480 / height
            frame[f"held_{marker}_motion_480p_px"] = round(motion, 3)
            if motion > MOTION_TOLERANCE:
                errors.append(f"{name}: {marker} moved {motion:.2f} px at 480p scale during the treatment comparison")


def check_untreated_motion(samples, height, errors):
    tops = {sample["landmark"]: sample["bar_left_right_top_bottom_px"]["untreated"][2] * 480 / height
            for sample in samples if "bar_left_right_top_bottom_px" in sample}
    names = ["world A", *(f"untreated transition {i}" for i in range(1, 5)), "world B"]
    if any(name not in tops for name in names):
        errors.append("Could not check the untreated bar in motion")
        return
    sequence = np.array([tops[name] for name in names])
    before, *during, after = sequence
    shift = after - before
    if abs(shift - 2.01 * (20 - 13) / 25 * 60) > POSITION_TOLERANCE:
        errors.append(f"untreated bar has wrong height change ({shift:.2f} px at 480p scale)")
    if not any(before + MOTION_TOLERANCE < top < after - MOTION_TOLERANCE for top in during):
        errors.append("no decoded frame shows the untreated bar between its endpoints")
    if np.any(np.diff(sequence) < -MOTION_TOLERANCE):
        errors.append("untreated bar moved in the wrong direction")


def check_planning_motion(samples, errors):
    distances = {sample["landmark"]: sample["decoded_power_margin_pp"]
                 for sample in samples if "decoded_power_margin_pp" in sample}
    names = ["reverse-margin-thousand", *(f"enrollment transition {i}" for i in range(1, 4)),
             "reverse-margin-four-thousand"]
    if any(name not in distances for name in names):
        errors.append("Could not check the planning margin in motion")
        return
    sequence = np.array([distances[name] for name in names])
    tolerance_pp = MOTION_TOLERANCE / (60 * 11.7 / 6)
    before, *during, after = sequence
    if not any(after + tolerance_pp < value < before - tolerance_pp for value in during):
        errors.append("no decoded frame shows the planning margin between its endpoints")
    if np.any(np.diff(sequence) > tolerance_pp):
        errors.append("planning margin lengthened as enrollment increased")


def inspect_chapter(chapter, video, start, quality):
    height = 480 if quality == "preview" else 1080
    receipt = BUILD / "marks" / f"{chapter}-{height}p.json"
    marks = {item["name"]: item["time"] for item in load(receipt)}
    samples, errors, references = [], [], {}
    for number, timestamp, labels, picture in frames(video, start, sample_points(chapter, marks), quality):
        rgb = np.asarray(picture, dtype=np.int16)
        for name in labels:
            record = {
                "landmark": name, "local_s": round(number / FPS, 3),
                "video_s": round(timestamp, 3),
            }
            try:
                phase = "precision" if chapter == "05" and name in PRECISION_LANDMARKS else "scene"
                observed, fields = inspect_frame(chapter, rgb, name, references.get(phase), errors)
                record.update(fields)
                if observed is not None:
                    references.setdefault(phase, observed)
            except ValueError as error:
                errors.append(f"{name}: {error}")
            samples.append(record)
    if chapter in TRIAL_LANDMARKS:
        check_held_trial_markers(samples, height, errors)
    if chapter == "03":
        check_margin_motion(samples, errors)
    elif chapter == "04":
        check_untreated_motion(samples, height, errors)
    elif chapter == "05":
        check_planning_motion(samples, errors)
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
            if [mark.get("tags", {}).get("title") for mark in metadata] != [item["title"] for item in manifest()]:
                parser.error("The video's chapter titles/order differ from the current manifest.")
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
    paired = compare_trial_plots(results, 480 if args.quality == "preview" else 1080)
    passed = all(not row["errors"] for row in results) and (paired is None or paired["passed"])
    print(json.dumps({"passed": passed, "quality": args.quality,
                      "position_tolerance_480p_px": POSITION_TOLERANCE,
                      "motion_tolerance_480p_px": MOTION_TOLERANCE,
                      "paired_trial_geometry": paired,
                      "checks": results}, indent=2))
    return 0 if passed else 1


if __name__ == "__main__":
    raise SystemExit(main())
