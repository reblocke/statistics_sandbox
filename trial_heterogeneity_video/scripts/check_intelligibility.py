#!/usr/bin/env python3
"""Optional independent speech check using a local, unprompted Whisper model."""

import argparse
from difflib import SequenceMatcher
from fractions import Fraction
from pathlib import Path
import re

import numpy as np

if __package__:
    from . import build
else:
    import build


def words(text):
    return re.findall(r"[a-z0-9]+", text.lower().replace("’", "'"))


def speech_inputs(chapters, wav):
    order = build.manifest()
    available = {chapter for chapter in build.CHAPTERS
                 if (build.BUILD / "timing" / f"{chapter}.json").is_file()}
    requested = set(chapters) if chapters else (available if wav else set(build.CHAPTERS))
    if requested.difference(build.CHAPTERS) or len(set(chapters)) != len(chapters):
        raise ValueError(f"Use distinct chapter identifiers from {build.CHAPTERS[0]} to {build.CHAPTERS[-1]}.")
    missing = sorted(requested - available)
    if missing:
        raise ValueError("Missing narration timing for " + ", ".join(f"TH-{chapter}" for chapter in missing))
    if not requested:
        raise ValueError("Generate the narration timings before checking speech.")

    movie = build.OUT / f"{build.NAME}.mp4"
    if not wav:
        if not movie.is_file():
            raise ValueError(f"Missing delivered movie: {movie}")
        markers = build.probe(movie)["chapters"]
        if [item.get("tags", {}).get("title") for item in markers] != [scene["title"] for scene in order]:
            raise ValueError(f"Chapter markers in {movie.name} do not match the ordered manifest.")

    inputs = []
    for index, scene in enumerate(order):
        chapter = scene["id"]
        if chapter not in requested:
            continue
        receipt = build.timing(chapter)
        if (receipt["chapter"], receipt["title"]) != (chapter, scene["title"]):
            raise ValueError(f"TH-{chapter}: narration timing has the wrong chapter ID or title.")
        if wav:
            start, duration = 0.0, receipt["duration"]
            source = build.BUILD / "audio" / f"{chapter}.wav"
            if not source.is_file():
                raise ValueError(f"Missing chapter WAV: {source}")
        else:
            source = movie
            marker = markers[index]
            time_base = Fraction(marker["time_base"])
            start = float(int(marker["start"]) * time_base)
            duration = float((int(marker["end"]) - int(marker["start"])) * time_base)
            if start < 0 or duration <= 0 or abs(duration - receipt["duration"]) > 0.0011:
                raise ValueError(f"TH-{chapter}: delivered chapter bounds disagree with narration timing.")
        inputs.append((receipt, source, start, duration))
    return inputs


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("model", type=Path, help="Path to local Whisper GGML weights")
    parser.add_argument("chapters", nargs="*", help="Chapter IDs (default: all five, or available WAV timings)")
    parser.add_argument("--wav", action="store_true", help="Check chapter WAVs before video assembly")
    parser.add_argument("--threads", type=int, default=2)
    args = parser.parse_args()
    if not args.model.is_file():
        parser.error("Supply a local model file. This script does not download assets.")
    try:
        inputs = speech_inputs(args.chapters, args.wav)
    except (ValueError, OSError) as error:
        parser.error(str(error))
    from pywhispercpp.model import Model

    model = Model(
        str(args.model.resolve()), n_threads=args.threads, language="en", print_progress=False,
        print_realtime=False, print_timestamps=False, redirect_whispercpp_logs_to=None,
        context_params={"use_gpu": False},
    )
    report = []
    for receipt, source, start, duration in inputs:
        chapter = receipt["chapter"]
        seek = [] if args.wav else ["-ss", f"{start:.6f}", "-t", f"{duration:.6f}"]
        samples = build.run(["ffmpeg", "-v", "error", *seek, "-i", source,
                             "-vn", "-ac", "1", "-ar", "16000", "-f", "f32le", "-"], capture=True)
        segments = [
            {"start": segment.t0 / 100, "end": segment.t1 / 100, "text": segment.text.strip()}
            for segment in model.transcribe(np.frombuffer(samples, dtype="<f4").copy())
        ]
        transcribed = " ".join(segment["text"] for segment in segments)
        authored = " ".join(cue["text"] for beat in receipt["beats"] for cue in beat["cues"])
        score = SequenceMatcher(None, words(authored), words(transcribed), autojunk=False).ratio()
        report.append({"chapter": chapter, "input": str(source.relative_to(build.BUILD)),
                       "source_start_seconds": start, "duration_seconds": duration,
                       "segments": segments, "recognized": transcribed, "authored": authored,
                       "token_match_ratio": round(score, 4)})
        print(f"TH-{chapter} unprompted token match {score:.1%}", flush=True)
    name = "asr-wav.json" if args.wav else "asr-delivered.json"
    output = build.BUILD / "review" / name
    build.write_json(output, {"model": args.model.name, "model_sha256": build.sha256(args.model), "chapters": report})
    print(output)


if __name__ == "__main__":
    main()
