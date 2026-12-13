"""Recover the CA03 preview pixel check and measure a supplied chapter at native size.

Run with the project venv: python check_transitions.py path/to/video/final/CA03.mp4.
The default output is decoded-transition-{height}p.json beside this script.
"""

import argparse
from datetime import datetime, timezone
from fractions import Fraction
import hashlib
import json
from math import ceil, floor
from pathlib import Path
import subprocess

import numpy as np

from covariate_adjustment.statistics import DATA, enumerate_assignments, pair_allocations, trial


# These names, windows, color masks, six row positions and acceptance limits
# come from the recorded 480p check. The areas scale with the native picture.
CLOCK = (
    ("potential-outcomes-both-values", "world", 0),
    ("potential-outcomes-true-effect", "world", 1),
    ("one-outcome-observed-per-patient", "world", 2),
    ("six-equally-weighted-assignments", "pairs", 0),
    ("common-mean-reference", "pairs", 1),
    ("fixed-remaining-error", "parts", 0),
    ("signed-forecast-arrows", "parts", 1),
    ("onefold-standard-deviation", "once", 0),
    ("ac-absolute-error-grows", "once", 1),
    ("six-draws-contract", "once", 2),
    ("triple-direction-reversal", "triple", 0),
    ("triple-standard-deviation", "triple", 1),
    ("onefold-restored", "again", 0),
)
WINDOWS = (
    ("once", 0.52, "onefold-standard-deviation"),
    ("triple", 0.47, "triple-direction-reversal"),
    ("again", 0.22, "onefold-restored"),
)
LIMITS_480P = {"dot_center": 3.5, "sd_endpoint": 4.5, "sd_midpoint": 1.5}


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def measure(video):
    build = video.parents[2]
    stream = json.loads(subprocess.check_output([
        "ffprobe", "-v", "error", "-select_streams", "v:0", "-show_entries",
        "stream=width,height,r_frame_rate,nb_frames", "-of", "json", str(video),
    ]))["streams"][0]
    width, height = stream["width"], stream["height"]
    fps = Fraction(stream["r_frame_rate"])
    if fps != 30 or (width, height) not in {(854, 480), (1920, 1080)}:
        raise ValueError(f"Expected the 30 fps CA03 preview or final chapter, found {stream}")

    timing_path = build / "timing/03.json"
    marks_path = build / f"marks/03-{height}p.json"
    render_path = video.with_suffix(".json")
    timing = json.loads(timing_path.read_text())
    marks = {m["name"]: m["time"] for m in json.loads(marks_path.read_text())}
    render = json.loads(render_path.read_text())
    video_hash, marks_hash = digest(video), digest(marks_path)
    if render["video_sha256"] != video_hash or render["marks_sha256"] != marks_hash:
        raise ValueError("Supplied movie or reveal marks differ from the chapter render receipt")
    if int(stream["nb_frames"]) != render["frames"] or render["frames"] != timing["frames"]:
        raise ValueError("Movie, narration timing and chapter render frame counts differ")
    beats = {b["id"]: b for b in timing["beats"]}
    cue_checks = []
    for name, beat, i in CLOCK:
        cue = beats[beat]["cues"][i]
        inside = cue["start"] <= marks[name] <= cue["end"]
        cue_checks.append({"mark": name, "beat": beat, "cue_index": i, "inside_cue": inside})

    rows = [row for pair in pair_allocations(enumerate_assignments(trial())) for row in pair]
    raw = np.array([float(row.u) for row in rows])
    gaps = np.array([float(row.d) for row in rows])
    scale = height / 480
    unit = height / 8
    center = width / 2 - 0.5

    def pixel(value):
        return center + unit * (-4.76 + (value + 1) * 10.83 / 4)

    def yp(level):
        return round(height / 2 - 0.5 - unit * level)

    def xp_480(x):
        return round(width / 2 + (x - 427) * scale)

    ys = [yp(y) for y in (1.52, 1.12, 0.55, 0.15, -0.38, -0.77)]
    knob_x, knob_right = xp_480(655), xp_480(815)
    dot_x, dot_right = xp_480(135), xp_480(798)
    sd_x, sd_right = xp_480(180), xp_480(713)
    half = round(2 * scale)
    transitions = []

    for beat, offset, mark in WINDOWS:
        first = ceil((beats[beat]["start"] + offset) * fps)
        last = floor(marks[mark] * fps)
        count = last - first + 1
        errors = dict.fromkeys(LIMITS_480P, 0.0)
        pipe = subprocess.Popen([
            "ffmpeg", "-nostdin", "-v", "error", "-threads", "1",
            "-ss", str(float(first / fps)), "-i", str(video), "-frames:v", str(count),
            "-f", "rawvideo", "-pix_fmt", "rgb24", "-",
        ], stdout=subprocess.PIPE)
        try:
            for frame_index in range(first, last + 1):
                data = pipe.stdout.read(width * height * 3)
                if len(data) != width * height * 3:
                    raise ValueError(f"Incomplete decoded frame {frame_index}")
                image = np.frombuffer(data, np.uint8).reshape(height, width, 3)
                area = image[round(22*scale):round(35*scale), knob_x:knob_right].astype("int16")
                r, g, b = np.moveaxis(area, -1, 0)
                _, xs = np.where((r > 222) & (g > 162) & (b < 170) & (r-g > 27))
                if not len(xs):
                    raise ValueError(f"Missing weight marker in frame {frame_index}")
                knob = xs.mean() + knob_x
                weight = (knob - (center + 4.03 * unit)) / (0.75 * unit)
                estimates = raw - weight * gaps

                for y, expected, row in zip(ys, estimates, rows):
                    area = image[y-half:y+half+1, dot_x:dot_right].astype("int16")
                    r, g, b = np.moveaxis(area, -1, 0)
                    _, xs = np.where((r > 200) & (g > 204) & (b > 209) & (b-r < 31) & (b > r))
                    if len(xs) < 15 * scale**2:
                        raise ValueError(f"Missing estimate for {row.treated} in frame {frame_index}")
                    error = abs(xs.mean() + dot_x - pixel(expected))
                    errors["dot_center"] = max(errors["dot_center"], float(error))

                y = yp(-1.15)
                area = image[y-half:y+half+1, sd_x:sd_right].astype("int16")
                r, g, b = np.moveaxis(area, -1, 0)
                _, xs = np.where((r < 150) & (g > 170) & (b > 155) & (g-r > 45))
                if not len(xs):
                    raise ValueError(f"Missing SD bracket in frame {frame_index}")
                lo, hi = xs.min() + sd_x, xs.max() + sd_x
                sd = float(np.std(estimates))
                ends = max(abs(lo - pixel(1 - sd)), abs(hi - pixel(1 + sd)))
                mid = abs((lo + hi) / 2 - pixel(1))
                errors["sd_endpoint"] = max(errors["sd_endpoint"], float(ends))
                errors["sd_midpoint"] = max(errors["sd_midpoint"], float(mid))
        finally:
            pipe.stdout.close()
            returncode = pipe.wait()
        if returncode:
            raise RuntimeError(f"FFmpeg exited with {returncode} while decoding {beat}")
        transitions.append({"beat": beat, "first_frame": first, "last_frame": last,
                            "frames": count, "max_error_px": errors})

    maxima = {name: max(t["max_error_px"][name] for t in transitions) for name in LIMITS_480P}
    limits = {name: bound * scale for name, bound in LIMITS_480P.items()}
    n = sum(t["frames"] for t in transitions)
    passed = (all(c["inside_cue"] for c in cue_checks)
              and all(maxima[name] < bound for name, bound in limits.items()))
    return {
        "observation": "Fresh native-resolution decode of the supplied CA03 chapter",
        "measured_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "picture": {"path_relative_to_build": str(video.relative_to(build)),
                    "sha256": video_hash, "width": width, "height": height,
                    "fps": str(fps), "total_frames": int(stream["nb_frames"])},
        "inputs_sha256": {"chapter_render_receipt": digest(render_path), "timing": digest(timing_path),
                          "marks": marks_hash, "trial_fixture": digest(DATA / "trial.json"),
                          "check_transitions.py": digest(Path(__file__))},
        "method": ("Read the weight marker from native RGB frames. Compare all six dot centers to "
                   "U minus weight times the forecast gap. Compare both bracket ends and its midpoint "
                   "to the six-assignment population SD about +1 g/dL on the shared axis."),
        "frame_index_base": 0, "assignment_order": ["".join(r.treated) for r in rows],
        "transition_frames": n, "decoded_dot_positions": n * len(rows),
        "transitions": transitions, "max_error_px": maxima, "strict_upper_limits_px": limits,
        "marks_inside_cue": sum(c["inside_cue"] for c in cue_checks), "cue_checks": cue_checks,
        "passed": passed,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("video", type=Path, help="Chapter-only native preview or final CA03.mp4")
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    receipt = measure(args.video.resolve())
    height = receipt["picture"]["height"]
    output = args.output or Path(__file__).with_name(f"decoded-transition-{height}p.json")
    output.write_text(json.dumps(receipt, indent=2, allow_nan=False) + "\n")
    print(output, receipt["passed"], receipt["max_error_px"])
    raise SystemExit(0 if receipt["passed"] else 1)
