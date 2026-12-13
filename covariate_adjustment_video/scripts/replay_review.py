#!/usr/bin/env python3
"""Replay the quantitative, picture and sound checks for the installed edition."""

import argparse
from fractions import Fraction
from itertools import combinations
import math
from pathlib import Path
from statistics import mean, pvariance
from tempfile import TemporaryDirectory
import time
import wave

import numpy as np

from covariate_adjustment.statistics import enumerate_assignments, trial

if __package__:
    from . import build
    from .check_intelligibility import delivered_ranges
    from .review_frames import frames, write_strip
else:
    import build
    from check_intelligibility import delivered_ranges
    from review_frames import frames, write_strip


REVIEW = build.BUILD / "review" / "replay"
CLEAN = build.OUT / f"{build.NAME}.mp4"
CAPTIONED = build.OUT / f"{build.NAME}.captioned.mp4"

# Each completed picture state corresponds to this authored beat and zero-based cue.
SEVEN_CHAPTER_REVEALS = {
    "01": [
        ("observed-arm-means", "observed", 1), ("observed-difference", "observed", 2),
        ("baseline-gap", "starting", 0), ("prespecified-forecast", "forecast", 0),
        ("adjusted-estimate", "correction", 1),
    ],
    "02": [
        ("negative-forecast-gap", "swap", 0), ("positive-forecast-gap", "reverse", 1),
        ("all-pairs-cancel", "pairs", 1), ("fixed-multiplier", "fixed", 1),
        ("observed-difference-target", "target", 1), ("same-mean-effect", "subtract", 0),
    ],
    "03": [
        ("potential-outcomes-true-effect", "world", 2), ("known-effect-reference-line", "axis", 2),
        ("ab-unadjusted", "ab", 1), ("ab-adjusted-closer", "ab", 2), ("ac-unadjusted", "ac", 0),
        ("ac-adjusted-farther", "ac_move", 0), ("six-equally-weighted-assignments", "others", 0),
        ("forecast-imbalance-explains-extremes", "extremes", 1), ("both-means-at-truth", "spread", 0),
        ("standard-deviations-on-common-scale", "spread", 2),
    ],
    "04": [
        ("triple-correction", "move", 0), ("triple-standard-deviation", "spread", 0),
        ("triple-mean-at-truth", "spread", 2),
    ],
    "05": [
        ("forecast-risk-difference", "forecast", 2), ("observed-risk-difference", "observe", 2),
        ("adjusted-risk-difference", "correct", 1), ("observed-trial-risks-retained", "interpret", 1),
    ],
    "06": [
        ("same-correction-rule-across-assignments", "fixed", 3),
        ("refitting-can-change-coefficients", "refit", 3),
        ("finite-sample-proof-boundary", "boundary", 1), ("prespecified-trial-analysis", "plan", 3),
    ],
    "07": [
        ("same-mortality-point-estimate", "trial", 0), ("benefit-threshold", "threshold", 0),
        ("harm-threshold", "threshold", 1), ("wide-confidence-limits", "wide", 1),
        ("narrow-confidence-limits", "narrow", 2), ("wide-interval-reaches-both-important-effects", "read", 1),
        ("narrow-interval-ends-inside-both-thresholds", "read", 2),
    ],
}

SIX_CHAPTER_REVEALS = {
    "01": [
        ("opening-unadjusted", "opening-raw", -1), ("opening-adjusted", "opening-adjusted", -1),
        ("same-four-observed-outcomes", "same-patients", 0),
    ],
    "02": [
        ("observed-arm-means", "observed", 0), ("baseline-gap", "baseline", 0),
        ("prespecified-forecast", "forecast", 0), ("forecast-to-observed-distance", "correct", 1),
        ("fixed-forecasts-for-reversal", "objection", 0),
    ],
    "03": [
        ("negative-forecast-gap", "swap", 0), ("positive-forecast-gap", "reverse", 1),
        ("pair-midpoint-zero", "reverse", 2), ("all-pairs-cancel", "pairs", 1),
        ("arbitrary-negative-gap", "arbitrary", 1), ("arbitrary-positive-gap", "reswap", 0),
        ("arbitrary-cancellation", "reswap", 1), ("observed-difference-target", "target", 1),
        ("design-assumptions", "conditions", 1), ("mean-adjusted-question", "subtract", 2),
        ("same-mean-effect", "answer", 1), ("six-possible-treated-pairs", "answer", 2),
    ],
    "04": [
        ("potential-outcomes-both-values", "world", 0), ("potential-outcomes-true-effect", "world", 1),
        ("one-outcome-observed-per-patient", "assigned", 1), ("known-effect-reference-line", "assigned", 2),
        ("ab-unadjusted", "ab", 0), ("ab-adjusted-closer", "ab", 2),
        ("ac-unadjusted", "ac", 0), ("ac-adjusted-farther", "ac", 2),
        ("ac-absolute-error-grows", "ac", 3), ("six-equally-weighted-assignments", "six", 1),
        ("stacked-tied-assignments", "six", 2), ("forecast-imbalance-explains-extremes", "spread", 1),
        ("both-means-at-truth", "spread", 2), ("unadjusted-standard-deviation", "spread", 3),
        ("standard-deviations-on-common-scale", "spread", 4),
        ("triple-correction", "triple", 0), ("triple-standard-deviation", "triple", 1),
    ],
    "05": [
        ("risk-rule-fixed-before-randomization", "trial", 2), ("forecast-risk-difference", "forecast", 2),
        ("observed-risk-difference", "observe", 2), ("forecast-to-observed-arrow", "correct", 0),
        ("adjusted-risk-difference", "correct", 1),
        ("observed-trial-risks-retained", "interpret", 1),
    ],
    "06": [
        ("baseline-predictors", "plan", 0), ("marginal-risk-target", "plan", 2),
        ("fixed-score-boundary", "fit", 0), ("coefficients-can-change", "fit", 2),
        ("design-based-interval", "fit", 3), ("same-mortality-point-estimate", "trial", 0),
        ("benefit-threshold", "threshold", 0), ("harm-threshold", "threshold", 1),
        ("wide-confidence-limits", "wide", 1), ("narrow-confidence-limits", "narrow", 2),
        ("wide-interval-reaches-both-important-effects", "read", 0),
        ("narrow-interval-ends-inside-both-thresholds", "read", 1),
    ],
}

REVEALS = {
    "01": [
        ("observed-followup", "followup", 0), ("baseline-and-followup", "baseline", 0),
        ("forecast-fixed-before-draw", "forecast", 1), ("first-patient-recentered", "distance", 1),
        ("treated-recentered", "treated", 0), ("control-recentered", "control", 0),
        ("both-arms-recentered", "control", 0), ("residual-arm-means", "control", 1),
        ("adjusted-contrast", "adjusted", 0),
    ],
    "02": [
        ("fixed-forecasts", "fixed", 0), ("forecast-gap-minus-one", "first", 0),
        ("forecast-gap-plus-one", "reverse", 0), ("paired-midpoint-zero", "pairs", 0),
        ("other-pairs-cancel", "pairs", 0), ("fixed-scores-zero-average", "arbitrary", 0),
        ("raw-difference-target", "mean", 1), ("same-mean-after-subtraction", "subtract", 0),
    ],
    "03": [
        ("potential-outcomes-both-values", "world", 0), ("potential-outcomes-true-effect", "world", 1),
        ("one-outcome-observed-per-patient", "world", 2), ("six-equally-weighted-assignments", "pairs", 0),
        ("common-mean-reference", "pairs", 1), ("fixed-remaining-error", "parts", 0),
        ("signed-forecast-arrows", "parts", 1), ("onefold-standard-deviation", "once", 0),
        ("ac-absolute-error-grows", "once", 1), ("six-draws-contract", "once", 2),
        ("triple-direction-reversal", "triple", 0), ("triple-standard-deviation", "triple", 1),
        ("onefold-restored", "again", 0),
    ],
    "04": [
        ("half-within-arm-variance", "size", 1), ("equal-precision-sample-sizes", "size", 3),
        ("usual-care-forecasts-fixed", "prognosis", 1), ("low-illustrative-risk", "prognosis", 2),
        ("high-illustrative-risk", "prognosis", 3), ("forecast-risk-difference", "arms", 0),
        ("observed-risk-difference", "arms", 1), ("forecast-to-observed-arrow", "correct", 0),
        ("adjusted-risk-difference", "correct", 1),
    ],
    "05": [
        ("prespecified-marginal-risk", "plan", 1), ("estimator-specific-interval", "plan", 2),
        ("both-mortality-estimates-zero", "trial", 0), ("clinical-thresholds", "threshold", 0),
        ("wide-interval-crosses-thresholds", "wide", 0),
        ("interval-contracts-inside-thresholds", "narrow", 0), ("small-effects-and-zero-remain", "read", 1),
    ],
}


def residual_and_error_oracle(patients, rows):
    """Compute the residuals and signed components directly from individual potential outcomes."""
    values = {p["id"]: tuple(Fraction(p[key]) for key in ("baseline", "y0", "y1")) for p in patients}
    truth = mean(y1 - y0 for _, y0, y1 in values.values())

    def residuals(group, weight):
        return {key: (y1 if key in group else y0) - weight * baseline
                for key, (baseline, y0, y1) in values.items()}

    def arm_means(group, per_patient):
        return (mean(v for key, v in per_patient.items() if key in group),
                mean(v for key, v in per_patient.items() if key not in group))

    opening = residuals("AB", 1)
    treated_mean, control_mean = arm_means("AB", opening)
    if (tuple(opening[key] for key in "ABCD"), treated_mean, control_mean) != (
        (Fraction("1.1"), Fraction(".8"), Fraction(".2"), Fraction("-.1")), Fraction(".95"), Fraction(".05")
    ):
        raise ValueError("The opening patient residuals or their group means differ from the fixture.")

    weights = {}
    variances = {0: Fraction(5, 12), Fraction(1, 2): Fraction(29, 240), 1: Fraction(1, 30), 3: Fraction(53, 30)}
    for weight, expected_variance in variances.items():
        production = {"".join(a.treated): a.v for a in enumerate_assignments(trial(), b=weight)}
        components, estimates = {}, []
        for group, row in rows.items():
            treated, control = arm_means(group, residuals(group, weight))
            estimate = treated - control
            once_treated, once_control = arm_means(group, residuals(group, 1))
            remaining = once_treated - once_control - truth
            predictable = (1 - weight) * row["forecast"]
            if (estimate != truth + remaining + predictable or estimate != row["raw"] - weight * row["forecast"]
                    or estimate != production[group]):
                raise ValueError(f"Signed error components disagree for allocation {group} at weight {weight}.")
            components[group] = {"remaining_error": str(remaining), "forecast_component": str(predictable),
                                 "error_from_truth": str(estimate - truth), "estimate": str(estimate)}
            estimates.append(estimate)
        variance = pvariance(estimates)
        if mean(estimates) != truth or variance != expected_variance:
            raise ValueError(f"The randomization mean or variance differs at weight {weight}.")
        weights[str(weight)] = {"rows": components, "mean": str(truth), "variance": str(variance),
                                "standard_deviation": math.sqrt(variance)}
    return {"opening_residuals": {"g_per_dL": {key: str(v) for key, v in opening.items()},
                                  "treated_mean": str(treated_mean), "control_mean": str(control_mean),
                                  "difference": str(treated_mean - control_mean)},
            "weights": weights}


def clinical_arithmetic():
    illustrations = build.read_json(build.ROOT / "data/illustrations.json")
    example = illustrations["mortality_example"]
    individual = {p["presentation"]: 100 * Fraction(p["usual_care_risk"])
                  for p in example["illustrative_forecasts"]}
    arms = [example[name] for name in ("treatment", "control")]
    forecast = [100 * Fraction(arm["mean_prediction"]) for arm in arms]
    observed = [100 * Fraction(arm["deaths"], arm["patients"]) for arm in arms]
    forecast_gap, observed_gap = forecast[0] - forecast[1], observed[0] - observed[1]
    adjusted = observed_gap - forecast_gap
    if (individual != {"Single-organ failure": 10, "Frailty and multiorgan failure": 70}
            or (forecast_gap, observed_gap, adjusted) != (5, -1, -6)):
        raise ValueError("The illustrative patients or trial risk differences differ from the clinical example.")
    design = illustrations["efficiency_examples"]
    adjusted_n = design["adjusted_n"]
    r_squared = Fraction(1, 2)
    if r_squared not in map(Fraction, design["r_squared"]):
        raise ValueError("The equal-precision example requires an explained variance fraction of one half.")
    # Equal allocation and common within-arm variance: sampling variance is proportional to residual variance / N.
    residual_fraction = 1 - r_squared
    unadjusted_n = adjusted_n / residual_fraction
    if (adjusted_n, unadjusted_n) != (1000, 2000):
        raise ValueError("The sample sizes for equal precision differ from the illustrative design.")
    interval = illustrations["mortality_intervals"]
    zero = Fraction(interval["estimate"])
    thresholds = tuple(map(Fraction, interval["thresholds"]))
    wide = tuple(map(Fraction, interval["unadjusted"]))
    narrow = tuple(map(Fraction, interval["adjusted"]))
    if (Fraction(interval["confidence_level"]) != Fraction("0.95") or zero != 0
            or thresholds != (-5, 5) or wide != (-6, 6)
            or narrow != (Fraction("-4.2"), Fraction("4.2"))
            or not wide[0] < thresholds[0] < narrow[0] < zero < narrow[1] < thresholds[1] < wide[1]):
        raise ValueError("The closing intervals must straddle zero and cross the thresholds as illustrated.")
    return {"individual_usual_care_risk_percent": {label: int(p) for label, p in individual.items()},
            "risk_difference_pp": {"forecast": int(forecast_gap), "observed": int(observed_gap),
                                   "adjusted": int(adjusted)},
            "closing_intervals": {"central_estimate": int(zero), "important_thresholds": list(map(int, thresholds)),
                                  "unadjusted": list(map(int, wide)), "adjusted": list(map(float, narrow)),
                                  "confidence_level": interval["confidence_level"]},
            "equal_precision_example": {"within_arm_variance_explained": str(r_squared),
                                        "remaining_variance_fraction": str(residual_fraction),
                                        "adjusted_n": adjusted_n, "unadjusted_n": int(unadjusted_n)}}


def arithmetic():
    """Enumerate the six contrasts independently of the production estimator."""
    source = Path("data/trial.json")
    patients = build.read_json(build.ROOT / source)["patients"]
    rows = {}
    for treated in combinations(range(len(patients)), 2):
        control = [i for i in range(len(patients)) if i not in treated]

        def difference(treatment_column, control_column):
            return mean(Fraction(patients[i][treatment_column]) for i in treated) - mean(
                Fraction(patients[i][control_column]) for i in control
            )

        raw = difference("y1", "y0")
        forecast = difference("baseline", "baseline")
        group = "".join(patients[i]["id"] for i in treated)
        rows[group] = {"forecast": forecast, "raw": raw, "adjusted": raw - forecast,
                       "triple": raw - 3 * forecast}

    columns = ("raw", "adjusted", "triple")
    for multiplier, column in zip((0, 1, 3), columns):
        actual = {"".join(a.treated): a.v for a in enumerate_assignments(trial(), b=multiplier)}
        if actual != {group: row[column] for group, row in rows.items()}:
            raise ValueError(f"The production estimates differ from enumeration at b={multiplier}.")
    means = [mean(row[key] for row in rows.values()) for key in columns]
    variances = [pvariance(row[key] for row in rows.values()) for key in columns]
    worse = [group for group, row in rows.items() if abs(row["adjusted"] - 1) > abs(row["raw"] - 1)]
    expected_variances = [Fraction(5, 12), Fraction(1, 30), Fraction(53, 30)]
    if means != [1, 1, 1] or variances != expected_variances or worse != ["AC", "BD"]:
        raise ValueError("The exact means, variances or worsening draws differ from the teaching fixture.")
    report = {
        "source": str(source), "rows": {group: {k: str(v) for k, v in row.items()} for group, row in rows.items()},
        "means": [int(v) for v in means], "variances": [str(v) for v in variances],
        "standard_deviations": [math.sqrt(v) for v in variances], "worse": worse,
    }
    index = build.OUT / "chapters.json"
    edition_rows = (build.read_json(index) if index.is_file() else
                    [{"chapter": item["id"], "title": item["title"]} for item in build.manifest()])
    if build.archived_edition(edition_rows) is None:
        report.update(residual_and_error_oracle(patients, rows))
        report["clinical_examples"] = clinical_arithmetic()
    build.write_json(REVIEW / "statistical-oracle.json", report)


def release_chapters():
    """Use the installed edition's own markers, timings and reference WAVs."""
    snapshot = build.OUT / build.INPUTS
    if snapshot.is_dir():
        inputs = snapshot
        receipts = build.measured_chapters(snapshot)
    else:
        historical = build.read_json(build.ROOT / "evidence" / "6acde80" / "release.json")
        if build.file_sha256(CAPTIONED) != historical["captioned_mp4_sha256"]:
            raise ValueError("Missing release timing and WAVs. Rebuild with scripts/build.py build --decode.")
        inputs = build.BUILD
        receipts = [build.timing(item["chapter"]) for item in build.archived_chapter_index(7)]
        if build.archived_edition(receipts) != 7:
            raise ValueError("Working timing receipts do not belong to the reviewed seven-chapter film.")
    ranges = delivered_ranges(CAPTIONED, {row["chapter"]: row["title"] for row in receipts})
    for timing in receipts:
        chapter = timing["chapter"]
        start, end = ranges[chapter]
        if abs(end - start - timing["duration"]) > 0.0011:
            raise ValueError(f"Chapter {chapter} differs between the delivered movie and its timing receipt.")
        yield chapter, start, timing, inputs


def reveals():
    rows = []
    chapters = list(release_chapters())
    previous = build.archived_edition([timing for _, _, timing, _ in chapters])
    reveal_map = {6: SIX_CHAPTER_REVEALS, 7: SEVEN_CHAPTER_REVEALS}.get(previous, REVEALS)
    for chapter, start, timing, inputs in chapters:
        marks = build.read_json(inputs / "marks" / f"{chapter}-1080p.json")
        mark_times = {entry["name"]: entry["time"] for entry in marks}
        if len(mark_times) != len(marks):
            raise ValueError(f"Chapter {chapter} repeated a reveal mark.")
        cues = {beat["id"]: beat["cues"] for beat in timing["beats"]}
        by_frame = {}
        for name, beat, i in reveal_map[chapter]:
            when, cue = mark_times[name], cues[beat][i]
            if chapter == "01" and name == "observed-followup":
                if when != 0:
                    raise ValueError("The observed follow-up must be present on frame zero.")
                desired = 0
            elif chapter == "01" and name in ("opening-unadjusted", "opening-adjusted"):
                # Both figures are deliberately visible together before their separate spoken cues.
                if not 0 <= when <= min(5, cue["end"]):
                    raise ValueError(f"The opening {name} missed its five-second visual deadline.")
                desired = when
            else:
                if not cue["start"] - 1 / build.FPS <= when <= cue["end"] + 1 / build.FPS:
                    raise ValueError(f"Chapter {chapter} reveal {name} falls outside its narration cue.")
                desired = min(when + 0.10, cue["end"] - 0.04)
            frame_number = math.ceil((desired - 0.002) * build.FPS)
            by_frame.setdefault(frame_number, []).append({
                "chapter": chapter, "reveal": name, "cue": cue["text"],
                "cue_seconds": [round(start + cue["start"], 3), round(start + cue["end"], 3)],
                "settled_seconds": round(start + when, 3),
            })
        points = [(n, [r["reveal"] for r in group]) for n, group in sorted(by_frame.items())]
        pictures = []
        for number, second, names, image in frames(CAPTIONED, start, points, "final"):
            pictures.append((number, second, names, image))
            for record in by_frame[number]:
                rows.append({**record, "decoded_frame_seconds": round(second, 3)})
        write_strip(REVIEW / f"reveals-{chapter}.jpg", pictures, chapter, 1)
    build.write_json(REVIEW / "reveal-timing.json", rows)


def rms_envelope(pcm):
    width = build.SAMPLE_RATE // 200  # 5 ms
    complete = len(pcm) // width
    blocks = pcm[:complete * width].reshape(complete, width).astype("float64")
    return np.sqrt(np.mean(np.square(blocks), axis=1))


def audio():
    actual = np.frombuffer(build.run([
        "ffmpeg", "-v", "error", "-i", CAPTIONED, "-map", "0:a:0", "-f", "s16le",
        "-ac", "1", "-ar", build.SAMPLE_RATE, "-",
    ], capture=True), dtype="<i2")
    rows = []
    for chapter, start, timing, inputs in release_chapters():
        wav = inputs / "audio" / f"{chapter}.wav"
        if not build.audio_matches_receipt(wav, timing):
            raise ValueError(f"Chapter {chapter} has a different reference WAV from its timing receipt.")
        with wave.open(str(wav), "rb") as source:
            pcm = np.frombuffer(source.readframes(source.getnframes()), dtype="<i2")
        offset = round(start * build.SAMPLE_RATE)
        for beat in timing["beats"]:
            for cue in beat["cues"]:
                left, right = cue["speech_start"], cue["speech_end"]
                first, last = round(left * build.SAMPLE_RATE), round(right * build.SAMPLE_RATE)
                expected = rms_envelope(pcm[first:last])
                delivered = rms_envelope(actual[offset + first:offset + last])
                if len(delivered) != len(expected) or len(expected) < 18:
                    raise ValueError(f"Chapter {chapter} has an incomplete speech window at {left}s.")
                corr = np.corrcoef(expected, delivered)[0, 1]
                lags = range(-8, 9)
                similarities = [np.corrcoef(expected[8:-8], delivered[8 + k:len(delivered) - 8 + k])[0, 1]
                                for k in lags]
                if not np.isfinite(corr) or not np.all(np.isfinite(similarities)):
                    raise ValueError(f"Chapter {chapter} has an unmeasurable speech window at {left}s.")
                best_lag = lags[int(np.argmax(similarities))] * 5
                rows.append({"chapter": chapter, "beat": beat["id"], "text": cue["text"],
                             "start": round(start + left, 3), "end": round(start + right, 3),
                             "rms_envelope_correlation": round(float(corr), 5), "best_lag_ms": best_lag})
    summary = {"scope": "final", "method": "5 ms RMS envelopes over each speech window, lag search ±40 ms.",
               "captioned_mp4_sha256": build.file_sha256(CAPTIONED), "cues": len(rows),
               "duration": len(actual) / build.SAMPLE_RATE,
               "min_corr": min(row["rms_envelope_correlation"] for row in rows),
               "max_abs_lag_ms": max(abs(row["best_lag_ms"]) for row in rows), "rows": rows}
    build.write_json(REVIEW / "final-all-cues.json", summary)


def playback():
    streams = build.probe(CLEAN)["streams"]
    video = next(stream for stream in streams if stream["codec_type"] == "video")
    sound = next(stream for stream in streams if stream["codec_type"] == "audio")
    if Fraction(video["avg_frame_rate"]) != build.FPS or sound["codec_name"] != "aac":
        raise ValueError("Native playback requires the final 30 fps picture and AAC narration.")
    digest = build.file_sha256(CLEAN)
    samples = REVIEW / f"playback-{digest[:12]}"
    samples.mkdir(exist_ok=True)
    frame_count = int(video["nb_frames"])
    step = 3 * build.FPS
    started = time.monotonic()
    with TemporaryDirectory(dir=samples) as scratch:
        build.run(["ffmpeg", "-nostdin", "-v", "error", "-xerror", "-re", "-i", CLEAN,
                   "-map", "0:v:0", "-vf", f"select=not(mod(n\\,{step})),scale=498:280:flags=area",
                   "-fps_mode", "passthrough", "-q:v", "3", Path(scratch) / "%04d.jpg",
                   "-map", "0:a:0", "-f", "null", "-"])
        elapsed = time.monotonic() - started
        pictures = sorted(Path(scratch).glob("*.jpg"))
        if len(pictures) != math.ceil(frame_count / step):
            raise ValueError("Incomplete native-rate playback.")
        for picture in pictures:
            picture.replace(samples / picture.name)
    build.write_json(REVIEW / "playback.json", {
        "movie": CLEAN.name, "movie_sha256": digest, "frames": frame_count,
        "media_seconds": float(video["duration"]), "playback_rate": 1,
        "decode_elapsed_seconds": round(elapsed, 2), "audio_codec": sound["codec_name"],
        "ordered_samples": len(pictures), "sample_interval_seconds": step / build.FPS,
        "samples_directory": samples.name,
    })


def prototype():
    source = [{"chapter": item["id"], "title": item["title"]} for item in build.manifest()]
    previous = build.archived_edition(source)
    count, stem = (4, "first-four") if previous else (3, "first-three")
    chapters = build.CHAPTERS[:count]
    receipts = [build.timing(chapter) for chapter in chapters]
    frame_count = sum(row["frames"] for row in receipts)
    clean = REVIEW / f"{stem}.mp4"
    log = REVIEW / f"{stem}.log"
    with TemporaryDirectory(dir=REVIEW) as scratch:
        directory = Path(scratch)
        pictures = directory / "picture.ffconcat"
        voice = directory / "voice.ffconcat"
        metadata = directory / "chapters.ffmeta"
        picture_entries, voice_entries = [], []
        for chapter, receipt in zip(chapters, receipts):
            build.validated_render(chapter, "preview")
            wav = build.BUILD / "audio" / f"{chapter}.wav"
            if not build.audio_matches_receipt(wav, receipt):
                raise ValueError(f"Chapter {chapter} has stale preview narration.")
            picture_entries.extend([build.concat_entry(build.raw_video(chapter, "preview")),
                                    f"duration {receipt['frames'] / build.FPS:.9f}\n"])
            voice_entries.append(build.concat_entry(wav))
        build.write_text(pictures, "ffconcat version 1.0\n" + "".join(picture_entries))
        build.write_text(voice, "ffconcat version 1.0\n" + "".join(voice_entries))
        build.write_text(metadata, build.chapter_indexes(receipts)[2])
        build.mux(["-f", "concat", "-safe", "0", "-i", pictures, "-f", "concat", "-safe", "0", "-i", voice],
                  clean, build.audio_filters(frame_count), logs=log, chapter_meta=metadata)
    captioned = REVIEW / f"{stem}.captioned.mp4"
    build.burn_captions(clean, captioned, list(build.cue_list(receipts)), frame_count, build.SIZES["preview"], log)
    for movie in (clean, captioned):
        info = build.probe(movie)
        video = next(x for x in info["streams"] if x["codec_type"] == "video")
        sound = next(x for x in info["streams"] if x["codec_type"] == "audio")
        if (int(video["nb_frames"]) != frame_count or len(info["chapters"]) != len(chapters)
                or abs(float(sound["duration"]) - frame_count / build.FPS) > 1 / build.FPS):
            raise ValueError(f"Incomplete joined preview: {movie.name}")


if __name__ == "__main__":
    commands = {f.__name__: f for f in (arithmetic, reveals, audio, playback, prototype)}
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("check", choices=commands)
    args = parser.parse_args()
    with build.build_lock(build.BUILD):
        REVIEW.mkdir(parents=True, exist_ok=True)
        commands[args.check]()
    print(f"{args.check} outputs: {REVIEW}")
