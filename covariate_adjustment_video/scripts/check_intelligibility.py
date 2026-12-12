#!/usr/bin/env python3
"""Optional independent speech check using a local, unprompted Whisper model."""

import argparse
from dataclasses import dataclass
from difflib import SequenceMatcher
import math
from pathlib import Path
import re
from subprocess import CalledProcessError
import wave

import numpy as np

if __package__:
    from . import build
else:
    import build


def words(text):
    return re.findall(r"[a-z0-9]+", text.lower().replace("’", "'"))


@dataclass(frozen=True)
class ChapterAudio:
    chapter: str
    source: Path
    start: float
    end: float
    authored: str


def delivered_ranges(movie, titles):
    """Map the manifest's ordered identifiers to the movie's own chapter clock."""
    metadata = build.probe(movie)
    markers = metadata.get("chapters", [])
    if len(markers) != len(titles):
        raise ValueError(f"{movie.name}: expected {len(titles)} chapter markers, found {len(markers)}.")
    ranges = {}
    previous_end = 0.0
    for (chapter, title), marker in zip(titles.items(), markers):
        try:
            start = float(marker["start_time"])
            end = float(marker["end_time"])
            embedded_title = marker["tags"]["title"]
        except (KeyError, TypeError, ValueError) as error:
            raise ValueError(f"CA-{chapter}: incomplete chapter marker in {movie.name}.") from error
        if embedded_title != title:
            raise ValueError(f"CA-{chapter}: chapter marker title {embedded_title!r} differs from {title!r}.")
        if (not math.isclose(start, previous_end, rel_tol=0, abs_tol=0.0011)
                or not math.isfinite(end) or not 0 <= start < end):
            raise ValueError(f"CA-{chapter}: invalid chapter marker range {start} to {end} in {movie.name}.")
        ranges[chapter] = (start, end)
        previous_end = end
    audio = [stream for stream in metadata["streams"] if stream["codec_type"] == "audio"]
    if len(audio) != 1 or not math.isclose(float(audio[0]["duration"]), previous_end,
                                           rel_tol=0, abs_tol=1 / build.FPS + 0.0002):
        raise ValueError(f"The chapter markers in {movie.name} do not cover the narration track.")
    return ranges


def audit_inputs(requested, wav):
    snapshot = build.OUT / ".verification-inputs"
    use_snapshot = not wav and snapshot.exists()
    root = snapshot if use_snapshot else build.BUILD
    titles = {item["id"]: item["title"] for item in build.manifest(snapshot if use_snapshot else None)}
    unknown = set(requested) - titles.keys()
    if unknown:
        raise ValueError("Unknown chapter identifiers: " + ", ".join(sorted(unknown)))

    available = {chapter for chapter in titles if (root / "timing" / f"{chapter}.json").is_file()}
    selected = set(requested) if requested else (available if wav else set(titles))
    missing = selected - available
    if missing:
        raise ValueError("Missing timing receipts for " + ", ".join(f"CA-{n}" for n in sorted(missing)))
    if not selected:
        raise ValueError("Generate the narration timings before checking speech.")

    movie = build.OUT / f"{build.NAME}.mp4"
    ranges = {} if wav else delivered_ranges(movie, titles)
    inputs = []
    for chapter, title in titles.items():
        if chapter not in selected:
            continue
        receipt = build.timing(chapter, root)
        if (receipt["chapter"], receipt["title"]) != (chapter, title):
            raise ValueError(f"CA-{chapter}: timing receipt does not match its chapter and title.")
        duration = float(receipt["duration"])
        if not math.isfinite(duration) or duration <= 0:
            raise ValueError(f"CA-{chapter}: invalid timing receipt duration {duration}.")
        if wav:
            source = build.BUILD / "audio" / f"{chapter}.wav"
            if not source.is_file():
                raise ValueError(f"CA-{chapter}: missing chapter WAV {source}.")
            start, end = 0.0, build.wav_frames(source) / build.SAMPLE_RATE
        else:
            source = movie
            start, end = ranges[chapter]
        if not math.isclose(end - start, duration, rel_tol=0, abs_tol=1 / build.FPS + 0.0002):
            clock = "WAV" if wav else "chapter marker"
            raise ValueError(f"CA-{chapter}: timing receipt duration does not match the {clock}.")
        authored = " ".join(cue["text"] for beat in receipt["beats"] for cue in beat["cues"])
        inputs.append(ChapterAudio(chapter, source, start, end, authored))
    return inputs


def recognize(model, inputs):
    report = []
    for item in inputs:
        # Trim after opening the input so AAC packet seeking cannot drop the start of the chapter.
        samples = build.run(["ffmpeg", "-v", "error", "-i", item.source, "-map", "0:a:0",
                             "-ss", f"{item.start:.6f}", "-t", f"{item.end - item.start:.6f}",
                             "-ac", "1", "-ar", "16000", "-f", "f32le", "-"], capture=True)
        segments = [
            {"start": segment.t0 / 100, "end": segment.t1 / 100, "text": segment.text.strip()}
            for segment in model.transcribe(np.frombuffer(samples, dtype="<f4").copy())
        ]
        transcribed = " ".join(segment["text"] for segment in segments)
        score = SequenceMatcher(None, words(item.authored), words(transcribed), autojunk=False).ratio()
        report.append({"chapter": item.chapter, "input": str(item.source.relative_to(build.BUILD)),
                       "input_start_seconds": item.start, "input_end_seconds": item.end,
                       "segments": segments, "recognized": transcribed, "authored": item.authored,
                       "token_match_ratio": round(score, 4)})
        print(f"CA-{item.chapter} unprompted token match {score:.1%}", flush=True)
    return report


def load_speech_model(path, threads):
    from pywhispercpp.model import Model
    return Model(
        str(path.resolve()), n_threads=threads, language="en", print_progress=False,
        print_realtime=False, print_timestamps=False, redirect_whispercpp_logs_to=None,
        context_params={"use_gpu": False},
    )


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("model", type=Path, help="Path to local Whisper GGML weights")
    parser.add_argument("chapters", nargs="*", help="Chapter numbers, or the full movie (available chapters for --wav)")
    parser.add_argument("--wav", action="store_true", help="Check chapter WAVs before video assembly")
    parser.add_argument("--threads", type=int, default=2)
    args = parser.parse_args(argv)
    with build.build_lock(build.BUILD):
        try:
            inputs = audit_inputs(args.chapters, args.wav)
        except (OSError, CalledProcessError, EOFError, KeyError, TypeError, ValueError, wave.Error) as error:
            parser.error(str(error))
        if not args.model.is_file():
            parser.error("Supply a local model file. This script does not download assets.")
        try:
            model = load_speech_model(args.model, args.threads)
        except ModuleNotFoundError:
            parser.error("Use a local environment with pywhispercpp installed for this optional audit.")
        report = recognize(model, inputs)
        fingerprint = None
        if not args.wav:
            fingerprint = build.run(["ffmpeg", "-v", "error", "-i", inputs[0].source,
                                     "-map", "0:a:0", "-c:a", "copy", "-f", "hash", "-"],
                                    capture=True).decode().strip()
        name = "asr-wav.json" if args.wav else "asr-delivered.json"
        output = build.BUILD / "review" / name
        build.write_json(output, {"model": args.model.name, "model_sha256": build.file_sha256(args.model),
                                  "audio_fingerprint": fingerprint, "chapters": report})
        print(output)


if __name__ == "__main__":
    main()
