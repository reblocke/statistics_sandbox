"""Measure the enrollment and transfusion displays in the decoded signposted film.

From covariate_adjustment_video, using its locked environment and local Tesseract:
uv run --locked --offline python PATH/check_clinical_geometry.py build/signposted

The default reads the installed clean 1080p master and its sealed chapter receipts.
--preview reads rendered 480p chapter pictures for development. Intermediate moving enrollment
counters are transcribed at 1080p. Use --output for the report path.
"""

import argparse
import hashlib
from io import BytesIO
import json
import math
from pathlib import Path
import re
import subprocess

import av
import numpy as np
from PIL import Image, ImageOps


def read(path):
    return json.loads(path.read_text(encoding="utf-8"))


def sha(path):
    with path.open("rb") as file:
        return hashlib.file_digest(file, "sha256").hexdigest()


def require(ok, message):
    if not ok:
        raise ValueError(message)


def close(value, target, tolerance, what):
    require(
        abs(value - target) <= tolerance,
        f"{what}: measured {value:.5f}, expected {target:.5f} ± {tolerance:g}",
    )


def rgb_mask(rgb, kind):
    r, g, b = np.moveaxis(rgb.astype(np.int16), -1, 0)
    if kind == "neutral":
        return (r > 126) & (g > 136) & (b > 136) & (np.abs(b - r) < 31) & (np.abs(b - g) < 18)
    if kind == "adjusted":
        return (g > 136) & (b > 126) & (g - r > 48) & (b - r > 43)
    if kind == "rise":
        return (b > 115) & (b - g > 25) & (b - r > 24) & (r >= g - 7)
    raise ValueError(kind)


def pixels(image, x, y):
    height, width = image.shape[:2]
    return round(width / 2 + x * height / 8), round(height / 2 - y * height / 8)


def unit_box(image, cx, cy, width, height):
    x0, y0 = pixels(image, cx - width / 2, cy + height / 2)
    x1, y1 = pixels(image, cx + width / 2, cy - height / 2)
    return image[y0 : y1 + 1, x0 : x1 + 1]


def runs(values):
    return np.split(values, np.flatnonzero(np.diff(values) > 1) + 1) if len(values) else []


def calibrate(image, axis_height, values):
    """Read tick centers below the horizontal ruler, independently of the data marks."""
    height, w = image.shape[:2]
    unit = height / 8
    _, y = pixels(image, 0, axis_height)
    x0, x1 = int(0.18 * w), int(0.95 * w)
    ticks = rgb_mask(
        image[y + max(2, round(0.032 * unit)) : y + max(4, round(0.071 * unit)), x0:x1], "neutral"
    )
    cols = np.flatnonzero(ticks.sum(axis=0) >= max(1, ticks.shape[0] * 0.60))
    centers = [x0 + (float(xs[0]) + xs[-1]) / 2 for xs in runs(cols)]
    require(len(centers) == len(values), f"Expected {len(values)} tick marks, found {centers}.")
    scale, zero = np.polyfit(values, centers, 1)
    error = max(abs(x - (zero + scale * v)) for v, x in zip(values, centers, strict=True))
    require(
        error <= 1.5 * height / 1080 + 0.45, f"Nonlinear ruler or misidentified ticks: {error:.2f} pixels."
    )
    return {
        "labels": list(values),
        "tick_centers_px": centers,
        "zero_x_px": float(zero),
        "pixels_per_unit": float(scale),
        "max_tick_fit_error_px": round(error, 3),
    }


def value_at(x, axis):
    return float(x - axis["zero_x_px"]) / axis["pixels_per_unit"]


def columns(image, kind, y, x0, x1, half_height):
    _, center = pixels(image, 0, y)
    half = max(2, round(half_height * image.shape[0] / 8))
    mask = rgb_mask(image[center - half : center + half + 1, x0 : x1 + 1], kind)
    return mask.sum(axis=0)


def thick_center(profile, left, required, feature):
    """Center of the solid marker or cap, beyond the thinner horizontal stroke."""
    peak = int(profile.max())
    require(peak >= required, f"Missing {feature}: peak {peak}, required {required}.")
    blobs = runs(np.flatnonzero(profile >= max(required, 0.68 * peak)))
    widest = max(blobs, key=len)
    return left + (float(widest[0]) + widest[-1]) / 2


def point(image, kind, y, axis, limits):
    x0, x1 = (round(axis["zero_x_px"] + v * axis["pixels_per_unit"]) for v in limits)
    profile = columns(image, kind, y, x0, x1, 0.14)
    center = thick_center(profile, x0, max(5, round(image.shape[0] * 0.0085)), kind + " point")
    thick = runs(np.flatnonzero(profile >= 0.68 * max(profile)))
    require(
        max(map(len, thick)) >= max(3, image.shape[0] * 0.004),
        f"Expected a filled {kind} marker, not just a guide.",
    )
    return value_at(center, axis)


def interval_ends(image, kind, y, axis):
    measured = []
    for lo, hi in ((-1.48, -0.18), (0.18, 1.48)):
        x0, x1 = (round(axis["zero_x_px"] + v * axis["pixels_per_unit"]) for v in (lo, hi))
        profile = columns(image, kind, y, x0, x1, 0.145)
        x = thick_center(profile, x0, max(6, round(image.shape[0] * 0.015)), kind + " interval cap")
        measured.append(value_at(x, axis))
    return measured


def rise_position(image, axis):
    # The purple reference passes between the chart rows. Text and endcaps lie outside this band.
    x0, x1 = (round(axis["zero_x_px"] + axis["pixels_per_unit"] * v) for v in (0.3, 1.45))
    _, top = pixels(image, 0, 0.48)
    _, bottom = pixels(image, 0, 0.06)
    counts = rgb_mask(image[top:bottom, x0:x1], "rise").sum(axis=0)
    center = thick_center(counts, x0, max(4, round(image.shape[0] * 0.009)), "prespecified rise")
    return value_at(center, axis)


def ocr_label(image, cx, cy, width, height, *, kind, expected, numeric=True):
    """Read a printed label independently of its position on the scale."""
    crop = unit_box(image, cx, cy, width, height)
    ink = rgb_mask(crop, kind)
    require(ink.any(), f"No label pixels for {expected}.")
    # The green channel has high contrast for both white and teal digits and preserves thin antialiased strokes.
    counter = numeric and expected is None
    printed = Image.fromarray(np.where(crop[:, :, 1] > 100, 0, 255).astype(np.uint8) if counter else
                              255 - crop[:, :, 1])
    printed = printed.resize((printed.width * 4, printed.height * 4), Image.Resampling.LANCZOS)
    printed = ImageOps.expand(printed, border=20, fill=255)
    png = BytesIO()
    printed.save(png, format="PNG")
    options = ["-c", "tessedit_char_whitelist=0123456789+-,."] if numeric else []
    result = subprocess.run(
        ["tesseract", "stdin", "stdout", "--psm", "8" if counter else "7", "-l", "eng", *options],
        input=png.getvalue(),
        capture_output=True,
        check=True,
    )
    text = result.stdout.decode().strip()
    normalized = (
        re.sub(r"\s+", "", text).replace("−", "-").replace(",", "") if numeric else " ".join(text.split())
    )
    if expected is not None:
        require(
            normalized == expected,
            f"Rendered label near ({cx:g}, {cy:g}): OCR {text!r}, expected {expected!r}.",
        )
    return text


def chapter_source(build, chapter, preview):
    out = build / "deliverables"
    if preview:
        root, height = build, 480
        path = build / f"video/preview/CA{chapter}.mp4"
        stamp = read(path.with_suffix(".json"))
        require(sha(path) == stamp["video_sha256"], "Preview picture digest mismatch.")
        start = 0
    else:
        root, height = out / ".verification-inputs", 1080
        sealed = read(root / "hashes.json")
        path = out / "covariate-adjustment.mp4"
        require(sha(path) == sealed["movies"][path.name], "Delivered movie digest mismatch.")
        stamp = read(root / f"renders/{chapter}.json")
        start = sum(read(root / f"timing/{int(i):02d}.json")["frames"] for i in range(1, int(chapter)))
        for item in (f"timing/{chapter}.json", f"marks/{chapter}-1080p.json", f"renders/{chapter}.json"):
            require(sha(root / item) == sealed["references"][item], f"Sealed input changed: {item}")
    timing = read(root / f"timing/{chapter}.json")
    marks_file = root / f"marks/{chapter}-{height}p.json"
    require(sha(marks_file) == stamp["marks_sha256"], "Chapter mark digest mismatch.")
    require(timing["frames"] == stamp["frames"], "Chapter duration differs from the render receipt.")
    return path, height, start, timing, {m["name"]: m["time"] for m in read(marks_file)}, sha(marks_file)


def frames_at(path, height, start, local_frames):
    targets = sorted(set(local_frames))
    with av.open(str(path)) as movie:
        stream = movie.streams.video[0]
        require(
            stream.average_rate == 30 and stream.height == height,
            "Expected the edition's native 30 fps video.",
        )
        index = 0
        movie.seek(max(0, int(((start + targets[0]) / 30 - 0.04) / stream.time_base)), stream=stream)
        for frame in movie.decode(stream):
            target = start + targets[index]
            if frame.time < target / 30 - 0.002:
                continue
            require(abs(frame.time - target / 30) < 0.02, f"Frame {target} missing at {target / 30:.3f} s.")
            yield targets[index], frame.to_ndarray(format="rgb24")
            index += 1
            if index == len(targets):
                return
        raise ValueError("The movie ended before the clinical measurement window.")


def frame_at(seconds):
    return math.ceil(seconds * 30 - 0.002)


def audit_enrollment(source):
    path, height, start, timing, marks, mark_digest = source
    beats = {b["id"]: b for b in timing["beats"]}
    reference = frame_at(marks["both-trials-at-reference"]) + 2
    adjusted = frame_at(marks["adjusted-standard-error-shrinks"]) + 2
    finish = frame_at(marks["equal-precision-sample-sizes"]) + 2
    begin = round(beats["enroll"]["start"] * 30)
    end = frame_at(marks["unadjusted-enrollment-grows"])
    moving_range = range(begin, end + 1)
    sampled_counts = {round(begin + fraction * (end - begin)) for fraction in (0.36, 0.58, 0.78)}
    observed_counts = []
    states = {
        reference: ("starting", 1, 1, "1000", "1.00", "1.00"),
        adjusted: ("only_adjusted_changes", 1, math.sqrt(0.5), "1000", "1.00", "0.71"),
        finish: ("same_precision", math.sqrt(0.5), math.sqrt(0.5), "2000", "0.71", "0.71"),
    }
    measures, motion = {}, []
    expected = math.sqrt(0.5)
    axis = None
    for n, image in frames_at(path, height, start, [*states, *moving_range]):
        if axis is None:
            axis = calibrate(image, -1.28, (0, 0.5, 1))
        raw = point(image, "neutral", 0.09, axis, (-0.02, 1.04))
        adj = point(image, "adjusted", -0.63, axis, (-0.02, 1.04))
        if n in states:
            name, r, a, total, se_r, se_a = states[n]
            close(raw, r, 0.009, "Unadjusted SE")
            close(adj, a, 0.009, "Adjusted SE")
            ocr = {}
            for field, x, y, k, w, e in (
                ("unadjusted_n", -2.46, 0.09, "neutral", 1.7, total),
                ("adjusted_n", -2.46, -0.63, "adjusted", 1.7, "1000"),
                ("unadjusted_se", 5.83, 0.09, "neutral", 1.3, se_r),
                ("adjusted_se", 5.83, -0.63, "adjusted", 1.3, se_a),
            ):
                ocr[field] = ocr_label(image, x, y, w, 0.52, kind=k, expected=e)
            measures[name] = {
                "film_frame": start + n,
                "local_frame": n,
                "unadjusted_se": round(raw, 5),
                "adjusted_se": round(adj, 5),
                "printed_labels": ocr,
            }
        if n in moving_range:
            close(adj, expected, 0.009, "Adjusted SE during unadjusted enrollment")
            motion.append((n, raw, adj))
        if height == 1080 and n in sampled_counts:
            printed = ocr_label(image, -2.46, 0.09, 2.30, 0.60, kind="neutral", expected=None)
            counted = int(printed.replace(",", "").replace(" ", ""))
            require(1000 < counted < 2000, "An intermediate counter is outside the recruitment interval.")
            implied = math.sqrt(1000 / counted)
            close(raw, implied, 0.009, "Intermediate bar relative to displayed enrollment")
            printed_se = ocr_label(image, 5.83, 0.09, 1.3, 0.52, kind="neutral", expected=f"{implied:.2f}")
            observed_counts.append(
                {
                    "film_frame": start + n,
                    "displayed_unadjusted_n": counted,
                    "displayed_relative_se": printed_se,
                    "measured_relative_se": round(raw, 5),
                }
            )
    raw_values = np.array([r for n, r, a in motion])
    require(len(motion) >= 30, "Missing continuous enrollment frames.")
    close(raw_values[0], 1, 0.009, "Unadjusted SE before recruitment")
    close(raw_values[-1], expected, 0.009, "Unadjusted SE after recruitment")
    diffs = np.diff(raw_values)
    require(
        max(diffs) <= 0.006 and max(-diffs) < 0.035 and len(set(np.round(raw_values, 2))) >= 15,
        "The unadjusted SE failed to shrink continuously while the adjusted SE held.",
    )
    return {
        "movie_sha256": sha(path),
        "marks_sha256": mark_digest,
        "calibrated_axis": axis,
        "settled": measures,
        "enrollment_motion": {
            "first_film_frame": start + motion[0][0],
            "last_film_frame": start + motion[-1][0],
            "frames_checked": len(motion),
            "distinct_unadjusted_values_to_2dp": len(set(np.round(raw_values, 2))),
            "maximum_frame_change": round(float(max(abs(diffs))), 5),
            "max_adjusted_deviation_from_sqrt_half": round(max(abs(a - expected) for n, r, a in motion), 5),
            "intermediate_enrollment_labels": observed_counts,
        },
    }


def audit_intervals(source):
    path, height, start, timing, marks, mark_digest = source
    mark_names = (
        "both-hemoglobin-estimates-zero",
        "wide-interval-includes-rise",
        "adjusted-interval-contracts",
        "smaller-rises-zero-and-falls",
    )
    samples = {frame_at(marks[n]) + 2: n for n in mark_names}
    narrow_beat = next(beat for beat in timing["beats"] if beat["id"] == "narrow")
    # After the teal copy reaches its own row, follow the entire horizontal contraction.
    first = frame_at(narrow_beat["start"] + 0.59)
    last = frame_at(marks["adjusted-interval-contracts"])
    motion = []
    axis = None
    measured = {}
    for n, image in frames_at(path, height, start, [*samples, *range(first, last + 1)]):
        if axis is None:
            axis = calibrate(image, -1.15, (-1.5, -1, -0.5, 0, 0.5, 1, 1.5))
        raw = point(image, "neutral", 0.83, axis, (-0.18, 0.18))
        adj = point(image, "adjusted", -0.32, axis, (-0.18, 0.18))
        rise = rise_position(image, axis)
        close(raw, 0, 0.012, "Unadjusted point estimate")
        close(adj, 0, 0.012, "Adjusted point estimate")
        close(rise, 1, 0.012, "Prespecified positive rise")
        if first <= n <= last:
            wide = interval_ends(image, "neutral", 0.83, axis)
            moving = interval_ends(image, "adjusted", -0.32, axis)
            for got, expected in zip(wide, (-1.20, 1.20), strict=True):
                close(got, expected, 0.012, "Fixed unadjusted CI during contraction")
            close(sum(moving) / 2, 0, 0.012, "Midpoint of the narrowing interval")
            motion.append((n, *moving))
        if n not in samples:
            continue
        label = samples[n]
        row = {
            "film_frame": start + n,
            "local_frame": n,
            "unadjusted_estimate": round(raw, 5),
            "adjusted_estimate": round(adj, 5),
            "prespecified_rise": round(rise, 5),
        }
        if label != mark_names[0]:
            wide = interval_ends(image, "neutral", 0.83, axis)
            for got, expected in zip(wide, (-1.2, 1.2), strict=True):
                close(got, expected, 0.012, "Wide interval endpoint")
            require(
                wide[0] < 0 < rise < wide[1], "The wider display does not include the prespecified rise."
            )
            row["unadjusted_interval"] = [round(v, 5) for v in wide]
        if label in mark_names[2:]:
            narrow = interval_ends(image, "adjusted", -0.32, axis)
            for got, expected in zip(narrow, (-0.85, 0.85), strict=True):
                close(got, expected, 0.012, "Adjusted interval endpoint")
            require(
                narrow[0] < 0 < narrow[1] < rise,
                "The adjusted display does not separate the rise from zero.",
            )
            row["adjusted_interval"] = [round(v, 5) for v in narrow]
        if label == mark_names[-1]:
            # Crop only the printed numbers. Adjacent guides use different ink.
            for key, num, xc, y, k, width in (
                ("wide_left", "-1.20", -2.694, 1.15, "neutral", 1.46),
                ("wide_right", "+1.20", 5.36, 1.15, "neutral", 1.68),
                ("narrow_left", "-0.85", -1.58, 0, "adjusted", 1.40),
                ("narrow_right", "+0.85", 3.40, 0, "adjusted", 1.57),
            ):
                row.setdefault("printed_endpoints", {})[key] = ocr_label(
                    image, xc, y, width, 0.42, kind=k, expected=num
                )
            for name, expected, x, y, w, h, kind in (
                ("zero", "Both at 0.00", 1.12, 1.72, 2.4, 0.40, "neutral"),
                ("reference", "+1.00 g/dL", 4.31, 1.76, 2.1, 0.40, "rise"),
                (
                    "contrast",
                    "Liberal minus restrictive transfusion (g/dL)",
                    1.12,
                    -1.99,
                    8.35,
                    0.51,
                    "neutral",
                ),
                ("outcome", "Mean hemoglobin at 24 hours", -3.15, 2.72, 6.57, 0.54, "neutral"),
                (
                    "confidence_level",
                    "Two-sided 95% confidence intervals",
                    3.38,
                    2.72,
                    6.30,
                    0.52,
                    "neutral",
                ),
            ):
                row.setdefault("printed_labels", {})[name] = ocr_label(
                    image, x, y, w, h, kind=kind, expected=expected, numeric=False
                )
        measured[label] = row
    upper = np.array([hi for n, lo, hi in motion])
    close(upper[0], 1.20, 0.02, "Start of contraction")
    close(upper[-1], 0.85, 0.012, "End of contraction")
    require(
        len(motion) >= 30 and len(set(np.round(upper, 2))) >= 15 and max(np.diff(upper)) <= 0.007,
        "Missing continuous contraction of the adjusted interval.",
    )
    return {
        "movie_sha256": sha(path),
        "marks_sha256": mark_digest,
        "calibrated_axis": axis,
        "settled": measured,
        "contraction_motion": {
            "first_film_frame": start + first,
            "last_film_frame": start + last,
            "frames_checked": len(motion),
            "max_midpoint_drift_g_per_dL": round(max(abs((hi + lo) / 2) for n, lo, hi in motion), 5),
        },
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("build_directory", type=Path)
    parser.add_argument("--preview", action="store_true")
    parser.add_argument("--output", type=Path, default=Path(__file__).with_name("clinical-geometry.json"))
    args = parser.parse_args()
    build = args.build_directory.resolve()
    enrollment = audit_enrollment(chapter_source(build, "04", args.preview))
    intervals = audit_intervals(chapter_source(build, "05", args.preview))
    report = {
        "picture": "chapter previews" if args.preview else "installed clean master",
        "resolution_height": 480 if args.preview else 1080,
        "fps": 30,
        "method": "Fit each ruler to its decoded tick centers. Measure solid marker centers, CI caps and the prespecified vertical line from their RGB pixels. OCR reads the displayed N, SE and CI endpoint labels.",
        "tolerances": {"relative_se": 0.009, "hemoglobin_g_per_dL": 0.012},
        "CA04": enrollment,
        "CA05": intervals,
    }
    if not args.preview:
        report["sealed_inputs_sha256"] = sha(build / "deliverables/.verification-inputs/hashes.json")
    args.output.write_text(json.dumps(report, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(f"Verified CA04 and CA05 geometry at {report['resolution_height']}p: {args.output}")


if __name__ == "__main__":
    main()
