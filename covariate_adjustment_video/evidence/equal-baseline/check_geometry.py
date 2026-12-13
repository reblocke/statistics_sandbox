"""Measure plotted quantities from the decoded equal-baseline movie or its previews."""

import argparse
import json
from pathlib import Path
import runpy
from types import SimpleNamespace

import numpy as np

# The clinical ruler, endpoint and interval measurements are common to both editions.
geometry = SimpleNamespace(**runpy.run_path(str(Path(__file__).resolve().parents[1] /
                                                "signposted" / "check_clinical_geometry.py")))


def tick_spacing(image, left, right, y):
    """Calibrate one of the two labeled 1 g/dL rulers, independently of the patient marks."""
    unit = image.shape[0] / 8
    x0, row = geometry.pixels(image, left, y)
    x1, _ = geometry.pixels(image, right, y)
    crop = image[row + round(0.032 * unit):row + round(0.071 * unit), x0:x1]
    mask = geometry.rgb_mask(crop, "neutral")
    runs = geometry.runs(np.flatnonzero(mask.sum(axis=0) >= 0.65 * len(mask)))
    centers = [x0 + float(col[0] + col[-1]) / 2 for col in runs]
    geometry.require(len(centers) == 3, f"Expected three ticks on one hemoglobin ruler, found {centers}.")
    step = float(np.mean(np.diff(centers)))
    geometry.close(centers[1] - centers[0], step, 1.0, "Uniform tick spacing")
    return step


def ranges(image, left, right, scale, kind):
    values = []
    unit = image.shape[0] / 8
    for row in (1.31, -0.48):
        x0, y = geometry.pixels(image, left, row)
        x1, _ = geometry.pixels(image, right, row)
        band = image[y-round(.025*unit):y+round(.025*unit)+1, x0:x1]
        runs = geometry.runs(np.flatnonzero(geometry.rgb_mask(band, kind).any(axis=0)))
        geometry.require(bool(runs), f"Missing {kind} range bar at {row}.")
        # At the zero line the forecast guide can interrupt the colored span.
        spans = [r for r in runs if len(r) >= 2]
        left_edge, right_edge = spans[0][0], spans[-1][-1]
        values.append(round(float(right_edge - left_edge) / scale, 4))
    return values


def audit_opening(source):
    path, height, start, _, marks, _ = source
    frame = geometry.frame_at(marks["within-arm-spread-contracts"]) + 2
    _, picture = next(geometry.frames_at(path, height, start, [frame]))
    raw_scale = tick_spacing(picture, -5.6, -.18, -1.32)
    residual_scale = tick_spacing(picture, .95, 6.08, -1.32)
    geometry.close(raw_scale, residual_scale, 1.2, "Matched g/dL scale")
    raw = ranges(picture, -5.15, -.14, raw_scale, "neutral")
    residual = ranges(picture, 1.13, 5.92, residual_scale, "adjusted")
    for value, expected in zip(raw + residual, [1.3, .9, .2, .4], strict=True):
        geometry.close(value, expected, .034, "Patient range in g/dL")
    return {"film_frame": start + frame, "raw_pixels_per_g_dL": raw_scale,
            "residual_pixels_per_g_dL": residual_scale, "raw_ranges_g_dL": raw,
            "residual_ranges_g_dL": residual}


def audit_randomization(source):
    path, height, start, _, marks, _ = source
    samples = {geometry.frame_at(marks[k]) + 2: k for k in ("raw-randomization-se", "adjusted-randomization-se")}
    rows = (("AD", 1.83, 1, 1), ("BC", 1.45, 1, 1), ("AB", .96, -.1, .9),
            ("CD", .58, 2.1, 1.1), ("AC", .09, .8, 1.3), ("BD", -.29, 1.2, .7))
    measured = {}
    for n, picture in geometry.frames_at(path, height, start, samples):
        # Use all five tick strokes, including the antialiased leftmost zero.
        u = height / 8
        _, base_y = geometry.pixels(picture, 0, -1.46)
        left, _ = geometry.pixels(picture, -4.5, -1.46)
        right, _ = geometry.pixels(picture, 5.9, -1.46)
        strip = picture[base_y + round(.026*u):base_y + round(.070*u), left:right]
        cols = np.flatnonzero(strip[:, :, 1].mean(axis=0) > 63)
        runs = geometry.runs(cols)
        centers = [left + float(group[0]+group[-1])/2 for group in runs]
        geometry.require(len(centers) == 5, f"Expected five tick strokes on the effect scale, found {centers}.")
        ticks = (0, .5, 1, 1.5, 2)
        scale, zero = np.polyfit(ticks, centers, 1)
        geometry.require(max(abs(v*scale+zero-x) for v,x in zip(ticks, centers, strict=True)) < 1.4,
                         "Inconsistent tick increments on the effect scale.")
        axis = {"zero_x_px": zero, "pixels_per_unit": scale}
        raw = samples[n] == "raw-randomization-se"
        kind = "neutral" if raw else "adjusted"
        values = {}
        for group, row, before, after in rows:
            expected = before if raw else after
            center = axis["zero_x_px"] + expected * axis["pixels_per_unit"]
            x0 = round(center - .075 * axis["pixels_per_unit"])
            x1 = round(center + .075 * axis["pixels_per_unit"])
            # A hollow circle or solid diamond has ink above and below the horizontal
            # connector. The sum of those two strips identifies the marker center.
            _, y = geometry.pixels(picture, 0, row)
            unit = height / 8
            top, bottom = max(2, round(.035*unit)), round(.14*unit)
            band = np.concatenate((picture[y-bottom:y-top, x0:x1], picture[y+top:y+bottom, x0:x1]))
            col = np.flatnonzero(geometry.rgb_mask(band, kind).any(axis=0))
            geometry.require(len(col) > 2, f"Missing {group} marker.")
            value = geometry.value_at(x0 + (col[0]+col[-1])/2, axis)
            geometry.close(value, expected, .012, f"Estimate for {group}")
            values[group] = round(value, 5)
        observed_se = float(np.std(list(values.values())))
        geometry.close(observed_se, (5/12 if raw else 1/30)**.5, .008, "SD from six plotted values")
        measured[samples[n]] = {"film_frame": start+n, "g_dL": values, "se_from_positions": observed_se}
    return measured


def audit_partition(source):
    path, height, start, _, marks, _ = source
    samples = {geometry.frame_at(marks[key]) + 2: key for key in
               ("within-arm-outcome-variance", "half-within-arm-variance", "residual-to-estimate-variance")}

    def width(picture, row, ink):
        left, y = geometry.pixels(picture, -.92, row)
        right, _ = geometry.pixels(picture, 6.31, row)
        scan = picture[y:y+1, left:right]
        if ink == "predicted":
            red, green, blue = np.moveaxis(scan.astype(np.int16), -1, 0)
            mask = (red > 180) & (green > 130) & (red - blue > 65)
        else:
            mask = geometry.rgb_mask(scan, ink)
        bars = geometry.runs(np.flatnonzero(mask[0]))
        geometry.require(bool(bars), f"Could not find the {ink} variance band.")
        return len(max(bars, key=len))

    spans = {}
    for n, picture in geometry.frames_at(path, height, start, samples):
        # Sample near the top of each filled band, above its printed label.
        key = samples[n]
        if key == "within-arm-outcome-variance":
            spans["whole"] = width(picture, 2.063, "neutral")
        elif key == "half-within-arm-variance":
            spans["predicted"] = width(picture, 2.063, "predicted")
            spans["residual"] = width(picture, 2.063, "adjusted")
        else:
            spans["remaining_estimate_variance"] = width(picture, 1.531, "adjusted")
    for key in ("predicted", "residual", "remaining_estimate_variance"):
        geometry.close(spans[key] / spans["whole"], .5, .012, key)
    return {"widths_pixels": spans, "film_frames": {name: start+n for n, name in samples.items()}}


def audit_enrollment(source):
    path, height, start, timing, marks, digest = source
    beat = next(b for b in timing["beats"] if b["id"] == "enroll")
    question, answer = beat["cues"]
    first = geometry.frame_at(question["start"])
    last = int(question["end"] * 30)
    largest_departure = 0
    for _, image in geometry.frames_at(path, height, start, range(first, last + 1)):
        axis = geometry.calibrate(image, -1.28, (0, .5, 1))
        raw = geometry.point(image, "neutral", .09, axis, (-.02, 1.04))
        largest_departure = max(largest_departure, abs(raw - 1))
    geometry.close(largest_departure, 0, .009, "Unadjusted SE while the enrollment question is asked")
    # The reusable motion check starts at the first frame of recruitment. In this
    # edition recruitment begins with the answer, after the question has been read.
    motion_timing = dict(timing, beats=[dict(b, start=answer["start"]) if b["id"] == "enroll" else b
                                       for b in timing["beats"]])
    result = geometry.audit_enrollment((path, height, start, motion_timing, marks, digest))
    result["question_hold"] = {"frames_checked": last - first + 1,
                               "max_departure_from_reference_se": round(largest_departure, 5)}
    return result


def audit_sepsis(source):
    path, height, start, _, marks, _ = source
    stages = ("usual-care-forecasts-fixed", "observed-risk-difference", "estimator-specific-interval")
    selected = {geometry.frame_at(marks[name]) + 2: name for name in stages}
    results = {}
    for n, image in geometry.frames_at(path, height, start, selected):
        name = selected[n]
        # The old “Unadjusted” SE row label occupies a blank region in all three new states.
        crop = geometry.unit_box(image, -5.48, .09, 1.55, .22)
        bright = int(np.count_nonzero(crop[:, :, 1] > 100))
        geometry.require(bright == 0, f"The previous trial's SE row remains behind the sepsis case at {name}.")
        row = {"film_frame": start+n, "previous_se_row_pixels": bright}
        if name == "observed-risk-difference":
            row["printed_percentages"] = {}
            monochrome = np.broadcast_to(image[:, :, 1:2], image.shape)
            for treatment, usual, y, label in ((35, 30, 1.35, "forecast"), (29, 30, .62, "observed")):
                for expected, x, arm in ((treatment, -.72, "treated"), (usual, 2.18, "control")):
                    row["printed_percentages"][f"{label}_{arm}"] = geometry.ocr_label(
                        monochrome, x, y, 1.48, .58, kind="neutral", expected=f"{expected}%", numeric=False)
        results[name] = row
    return results


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("build_directory", type=Path)
    parser.add_argument("--preview", action="store_true")
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    def source(chapter):
        return geometry.chapter_source(args.build_directory.resolve(), chapter, args.preview)

    clinical = source("04")
    result = {"picture": str(clinical[0].name), "movie_sha256": geometry.sha(clinical[0]),
              "opening": audit_opening(source("01")), "six_draws": audit_randomization(source("03")),
              "partition": audit_partition(clinical),
              "enrollment": audit_enrollment(clinical), "sepsis": audit_sepsis(clinical),
              "closing": geometry.audit_intervals(source("05"))}
    args.output.write_text(json.dumps(result, indent=2) + "\n")
    print(f"Decoded picture measurements verified in {args.output}")


if __name__ == "__main__":
    main()
